"""§4 基本コミットメントの binding（§3.1 Definition 3, Appendix D）を小規模で調べるコード。

用語と判定基準
--------------
- binding 成功（binding_broken）: Setup が出した同じ A（pp）と同じ t に対し、f ≠ f′（Z_q^L で異なる）
  の有効な全層 opening (f, (s_j)), (f′, (s′_j)) を出し、次の 3 つがすべて成り立つこと。
    1. scheme.open_check が両方を受理する。
    2. independent.independent_open_check（密行列による別実装）が両方を受理する。
    3. independent.sis_collision_check（Appendix D の帰着の具体計算）が A の SIS 解を得る。
  同じ f で s だけが異なる opening、A の短い非零 kernel だけ、opening として無効なものは成功にしない。
- Setup の種類を厳密に分ける。
    random_setup       : scheme.setup（一様乱数の A）。seed を必ず記録する。
    adversarial_weak_A : 攻撃者が意図的に選んだ弱い A。Setup の出力ではないので、
                         random Setup に対する成功率の計算には一切数えない。
- ゲーム A: 攻撃者は公開パラメータ（params, A）だけを受け取り、衝突する opening の組を探す。
- ゲーム B: honest prover が固定 witness で、検証者が毎回新しく選ぶチャレンジとの対話を行う。
  攻撃者は公開 statement と transcript だけ（PublicView）を受け取り、既存の recover の戻り値だけを
  使って、観測した t の別 opening を探す。真の witness との比較は runner が攻撃の後で行う。
- 探索は「正規（canonical）opening」= Commit が作る G^{-1} の桁表現だけに限る。
  非正規の有効 opening や SIS 一般を網羅したとは主張しない（search_scope に明記する）。
- 評価 binding は、同じ評価点で異なる値 u ≠ u′ を、検証者が自分の乱数で新しいチャレンジを選ぶ
  対話で両方とも受理させた場合に限り、その回の「観測」として報告する。攻撃者がチャレンジを
  指定した transcript は受け付けない（run_interactive はチャレンジを外から受け取らない）。

乱数は再現用の random.Random（暗号用ではない）。実用パラメータでの安全性について何も主張しない。
"""

from __future__ import annotations

import copy
import dataclasses
import itertools
import json
import math
import random
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable, Iterator

from . import independent as IND
from . import recovery as _recovery  # テストで recover を差し替えられるようモジュール経由で呼ぶ
from .kron import apply_CT_kron_I
from .params import Params
from .scheme import (
    Statement,
    Transcript,
    Witness,
    commit,
    evaluate,
    open_check,
    partial_eval,
    random_challenge,
    setup as scheme_setup,
    univariate_points,
    verify,
)

# 候補数の安全上限。これを超える探索は allow_large=True を明示しない限り拒否する。
HARD_MAX_CANDIDATES = 10_000_000
# ゲーム B で生成するセッション数の上限（recover は途中で時間切れにできないため事前に抑える）。
MAX_SESSIONS = 100_000
# 評価点を列挙する既定の上限（q がこれより大きいと全点は調べない）。
DEFAULT_EVAL_POINT_CAP = 4096
# 評価点として走査してよい点数の上限（巨大な q でも有限件しか見ない）。
MAX_EVAL_POINTS = 1_000_000
# ゲーム B で保持する transcript 類（収集・PublicView・recover 用のコピー）の推定メモリ上限。
MAX_COLLECTION_BYTES = 2 * 2**30
MAX_RESOURCE_BYTES = MAX_COLLECTION_BYTES  # 後方互換の名前
RESOURCE_NOTE = "メモリ見積もりは Python オブジェクトの概算であり、上限を保証しない"
# 浮動小数点で値そのものを出す上限（2^1000 を超える量は log2 だけを出し、桁あふれを避ける）。
FLOAT_LOG2_CAP = 1000.0
TIME_LIMIT_NOTE = (
    "時間制限はソフト: 判定は候補ごと・セッションごと・recover の前後でだけ行い、recover・Commit・"
    "独立検査の密行列の構築など単発の処理の途中では中断しない。実際の所要時間は制限を超えうる。"
)
# q^L などを厳密な整数で出す上限ビット数（超えたら log2 だけを出す）。
EXACT_BITS_CAP = 4096

SEARCH_SCOPE = "canonical_openings_only"
SCOPE_NOTE = (
    "探索は Commit が作る正規 opening（G^{-1} の桁表現）だけ。非正規の有効 opening や "
    "SIS 一般は網羅していない。小規模パラメータでの観測であり、実用パラメータの安全性については何も主張しない。"
)
EVAL_STATUSES = {
    "observed_distinct_values_both_accepted",
    "rejected",
    "same_function_all_points",
    "no_distinguishing_point_within_cap",
    "invalid_opening",
    "not_applicable_tau_gt_1",
    "not_applicable_block_vector",
    "unverified_too_large",
}


# ---- データ型 ----
@dataclass(frozen=True)
class Opening:
    """全層 opening (f, (s_j)_{j=0..ℓ})。不変にして、渡した先で書き換えられないようにする。"""

    f: tuple[int, ...]
    s: tuple[tuple[int, ...], ...]

    @classmethod
    def of(cls, f, s) -> "Opening":
        return cls(tuple(f), tuple(tuple(x) for x in s))

    def witness(self) -> Witness:
        return Witness(s=[list(x) for x in self.s], f=list(self.f))

    def to_json(self) -> dict:
        return {"f": list(self.f), "s": [list(x) for x in self.s]}


@dataclass(frozen=True)
class SetupRecord:
    """どこから来た A かをラベル付きで保持する。"""

    kind: str  # "random_setup" | "adversarial_weak_A"
    A: tuple[tuple[int, ...], ...]
    seed: int | None
    note: str = ""

    def A_list(self) -> list[list[int]]:
        return [list(row) for row in self.A]

    def to_json(self) -> dict:
        return {"kind": self.kind, "seed": self.seed, "note": self.note, "A": self.A_list()}


def random_setup(p: Params, seed: int) -> SetupRecord:
    """論文 §4 Setup（A ← Z_q^{n×rnα} 一様）を random.Random(seed) で実行する。"""
    A = scheme_setup(p, random.Random(seed))
    return SetupRecord("random_setup", tuple(tuple(r) for r in A), seed, "scheme.setup with random.Random(seed)")


def adversarial_setup(p: Params, A, note: str) -> SetupRecord:
    """攻撃者が選んだ A。Setup の出力ではないことをラベルで明示する。"""
    rows, cols = p.dims()["A"]
    if not IND.is_int_matrix(A, rows, cols):
        raise ValueError(f"A の形が {rows}×{cols} でない")
    return SetupRecord("adversarial_weak_A", tuple(tuple(x % p.q for x in r) for r in A), None, note)


@dataclass
class SearchConfig:
    """探索の上限・時間制限・中間報告の設定。"""

    max_candidates: int
    time_limit: float  # 秒。必須かつ有限の正の値
    order: str = "lex"  # "lex"（辞書順）か "random"（search_seed による乱択、重複なし）
    search_seed: int | None = None
    progress_every: int = 0  # 何候補ごとに中間結果を progress に渡すか（0 で無効）
    progress: Callable[[dict], None] | None = None
    clock: Callable[[], float] = time.perf_counter  # テストで差し替えるための時計
    allow_large: bool = False

    def __post_init__(self):
        if not isinstance(self.max_candidates, int) or self.max_candidates < 1:
            raise ValueError("max_candidates は 1 以上の整数")
        if self.max_candidates > HARD_MAX_CANDIDATES and not self.allow_large:
            raise ValueError(f"max_candidates > {HARD_MAX_CANDIDATES}（allow_large を明示すること）")
        if not (isinstance(self.time_limit, (int, float)) and math.isfinite(self.time_limit) and self.time_limit > 0):
            raise ValueError("time_limit は有限の正の秒数")
        if not isinstance(self.progress_every, int) or self.progress_every < 0:
            raise ValueError("progress_every は 0 以上の整数")
        if self.order not in ("lex", "random"):
            raise ValueError("order は lex か random")
        if self.order == "random" and not isinstance(self.search_seed, int):
            raise ValueError("order=random には search_seed（整数）が必要")

    def describe(self) -> dict:
        return {
            "max_candidates": self.max_candidates,
            "time_limit": self.time_limit,
            "order": self.order,
            "search_seed": self.search_seed,
            "progress_every": self.progress_every,
            "allow_large": self.allow_large,
        }


# ---- 事前見積もり ----
def _exact_pow(q: int, e: int) -> int | None:
    """q^e が EXACT_BITS_CAP ビット以内なら整数で返し、超えるなら None（巨大整数を作らない）。"""
    if e > EXACT_BITS_CAP or e * math.log2(q) > EXACT_BITS_CAP:
        return None
    return q**e


def estimate_search(p: Params, max_candidates: int) -> dict:
    """探索を始める前の見積もり。候補空間 q^L、t の空間 q^{κnτ}、鳩の巣・誕生日の目安など。"""
    if p.ell > 10_000 or p.kappa * p.n * p.tau > 10**7:
        return {"q": p.q, "L": None, "kappa_n_tau": None, "q_pow_L": None,
                "log2_q_pow_L": math.inf, "t_space": None, "log2_t_space": math.inf,
                "pigeonhole_bound": None, "birthday_estimate": None,
                "log2_birthday_estimate": math.inf, "second_opening_expected_candidates": None,
                "max_candidates": max_candidates, "candidates_planned": max_candidates,
                "full_enumeration_within_cap": False, "collision_guaranteed_within_cap": False,
                "commit_mults_per_candidate": None, "commit_mults_planned": None,
                "memory_bytes_rough": None, "independent_check_feasible": False,
                "search_scope": SEARCH_SCOPE, "too_large": True, "log2_L": (p.ell + 1) * math.log2(p.r)}
    L, k = p.L, p.kappa * p.n * p.tau
    log2q = math.log2(p.q)
    space = _exact_pow(p.q, L)
    t_space = _exact_pow(p.q, k)
    # √(π/2·q^{κnτ}) を log2 で持つ。2 ** 大きな浮動小数点 は OverflowError になるので値は上限内だけ出す
    log2_birthday = 0.5 * math.log2(math.pi / 2) + k * log2q / 2
    planned = min(max_candidates, space) if space is not None else max_candidates
    pigeon = t_space + 1 if t_space is not None else None
    # 1 候補あたりの Commit の乗算回数の目安: 各層の (I⊗A) 適用 = len(s_j)·n
    commit_ops = sum(p.s_len(j) * p.n for j in range(p.ell + 1))
    try:
        IND.check_feasible(p)
        indep_ok = True
    except IND.TooLarge:
        indep_ok = False
    return {
        "q": p.q,
        "L": L,
        "kappa_n_tau": k,
        "q_pow_L": space,
        "log2_q_pow_L": (float(L) * log2q if L.bit_length() < 1024 else math.inf),
        "t_space": t_space,
        "log2_t_space": k * log2q,
        # 正規 Commit は q^L 個の f を q^{κnτ} 個の t に写す。L > κnτ なので
        # q^{κnτ}+1 個の異なる f を調べれば、どんな A でも必ず衝突する（鳩の巣原理）。
        "pigeonhole_bound": pigeon,
        # t が一様に近いと仮定した場合の衝突までの候補数の目安 √(π/2·q^{κnτ})（仮定つき）
        "birthday_estimate": 2.0**log2_birthday if log2_birthday <= FLOAT_LOG2_CAP else None,
        "log2_birthday_estimate": log2_birthday,
        # 特定の t の別 opening（ゲーム B）は 1 候補あたり約 q^{-κnτ} の確率（同じ仮定）
        "second_opening_expected_candidates": t_space,
        "max_candidates": max_candidates,
        "candidates_planned": planned,
        "full_enumeration_within_cap": space is not None and space <= max_candidates,
        "collision_guaranteed_within_cap": pigeon is not None and L > k and pigeon <= planned,
        "commit_mults_per_candidate": commit_ops,
        "commit_mults_planned": commit_ops * planned,
        # 衝突探索で保持する辞書の大まかなメモリ（1 エントリ ≈ 200 + 36·(L+κnτ) バイトとした粗い値）
        "memory_bytes_rough": planned * (200 + 36 * (L + k)),
        "independent_check_feasible": indep_ok,
        "search_scope": SEARCH_SCOPE,
        "too_large": False,
        "log2_L": math.log2(L),
    }


def resource_preflight(p: Params, game: str, max_candidates: int, sessions=None, extra_sessions=0) -> dict:
    """実 allocation 前の保守的な成分数概算。実メモリ上限の保証ではない。"""
    try:
        IND.validate_params(p)
        if p.ell > 128 or p.kappa * p.n * p.tau > 10**7:
            raise OverflowError
        d = p.dims()
        m = sessions if sessions is not None else (p.r ** p.ell + extra_sessions if game == "B" else 0)
        planned = min(max_candidates, _exact_pow(p.q, p.L) or max_candidates)
        comps = {"witness": p.L + sum(d["s"]), "independent_check": min(IND.DENSE_ENTRY_CAP, p.L*p.L*p.alpha),
                 "A_matrix": d["A"][0] * d["A"][1]}
        if game == "A":
            comps["collision_dict"] = planned * (p.L + d["t"])
        else:
            per = (p.ell + 1) * (d["y"] + d["v"]) + p.ell * p.r * p.kappa * p.kappa
            echelon_n = p.r**p.ell * p.kappa
            comps.update(transcripts=per * m * 4, recover=per * m * 2,
                         recover_echelon=echelon_n * echelon_n,
                         search=planned * (p.L + d["t"]), sessions=m)
        total = sum(v for v in comps.values() if isinstance(v, int))
        bytes_rough = total * 72
        return {"ok": (1 <= m <= MAX_SESSIONS and bytes_rough <= MAX_COLLECTION_BYTES)
                if game == "B" else bytes_rough <= MAX_COLLECTION_BYTES,
                "sessions": m, "components_ints": comps, "bytes_per_int_assumed": 72,
                "bytes_rough": bytes_rough, "note": RESOURCE_NOTE}
    except (OverflowError, ValueError):
        return {"ok": False, "sessions": None, "components_ints": {}, "bytes_per_int_assumed": 72,
                "bytes_rough": None, "note": RESOURCE_NOTE}


# ---- 正規 opening の候補列挙 ----
def _candidates(p: Params, cfg: SearchConfig) -> Iterator[tuple[int, ...] | None]:
    """f の候補を返す。None は「重複のため数えない」（時間判定だけ行わせる）ことを表す。"""
    q, L = p.q, p.L
    space = _exact_pow(q, L)
    if cfg.order == "lex":
        idx = 0
        while space is None or idx < space:
            x, f = idx, []
            for _ in range(L):
                x, d = divmod(x, q)
                f.append(d)
            yield tuple(f)
            idx += 1
        return
    rng = random.Random(cfg.search_seed)
    tried: set[tuple[int, ...]] = set()
    while space is None or len(tried) < space:
        f = tuple(rng.randrange(q) for _ in range(L))
        if f in tried:
            yield None
            continue
        tried.add(f)
        yield f


class _Loop:
    """候補数・時間・中間報告をまとめて管理する小さな補助。"""

    def __init__(self, cfg: SearchConfig, phase: str):
        self.cfg, self.phase = cfg, phase
        self.start = cfg.clock()
        self.deadline = self.start + cfg.time_limit
        self.tried = 0

    def stop_reason(self) -> str | None:
        if self.cfg.clock() > self.deadline:
            return "time_limit"
        if self.tried >= self.cfg.max_candidates:
            return "candidate_budget_exhausted"
        return None

    def count(self, extra: dict | None = None):
        self.tried += 1
        c = self.cfg
        if c.progress and c.progress_every and self.tried % c.progress_every == 0:
            info = {"phase": self.phase, "candidates_tried": self.tried,
                    "elapsed_seconds": self.cfg.clock() - self.start}
            info.update(extra or {})
            c.progress(info)

    def elapsed(self) -> float:
        return self.cfg.clock() - self.start


def canonical_collision_search(p: Params, A, cfg: SearchConfig) -> dict:
    """ゲーム A の攻撃者: 公開の A だけを使い、正規 Commit で t が一致する f ≠ f′ を探す。"""
    loop = _Loop(cfg, "collision_search")
    seen: dict[tuple[int, ...], tuple[int, ...]] = {}
    status, claim = "exhausted_no_collision", None
    for f in _candidates(p, cfg):
        reason = loop.stop_reason()
        if reason:
            status = reason
            break
        if f is None:
            continue
        t, s = commit(p, A, list(f))
        loop.count({"distinct_t_seen": len(seen)})
        key = tuple(t)
        prev = seen.get(key)
        if prev is not None and prev != f:
            _, s_prev = commit(p, A, list(prev))
            claim = {"t": list(t), "opening0": Opening.of(prev, s_prev), "opening1": Opening.of(f, s)}
            status = "found"
            break
        seen[key] = f
    return {
        "status": status,
        "claim": claim,
        "candidates_tried": loop.tried,
        "commits": loop.tried + (1 if claim else 0),
        "distinct_t_seen": len(seen),
        "search_seconds": loop.elapsed(),
        "search_scope": SEARCH_SCOPE,
    }


def canonical_second_opening_search(p: Params, A, t_target, exclude_f, cfg: SearchConfig) -> dict:
    """ゲーム B の攻撃者の探索部分: 与えた t の、exclude_f とは異なる f′ の正規 opening を探す。"""
    loop = _Loop(cfg, "second_opening_search")
    target = [x % p.q for x in t_target]
    excl = tuple(x % p.q for x in exclude_f)
    status, opening = "exhausted_no_second_opening", None
    for f in _candidates(p, cfg):
        reason = loop.stop_reason()
        if reason:
            status = reason
            break
        if f is None:
            continue
        loop.count()
        if f == excl:
            continue
        t, s = commit(p, A, list(f))
        if t == target:
            status, opening = "found", Opening.of(f, s)
            break
    return {
        "status": status,
        "opening": opening,
        "candidates_tried": loop.tried,
        "search_seconds": loop.elapsed(),
        "search_scope": SEARCH_SCOPE,
    }


# ---- 判定 ----
def _safe_open_check(p, A, t, op: Opening) -> bool:
    try:
        return bool(open_check(p, A, list(t), list(op.f), [list(x) for x in op.s]))
    except (ValueError, TypeError, IndexError):
        return False


def judge_binding(p: Params, setup: SetupRecord, t, op0: Opening, op1: Opening,
                  checker: str = "dense") -> dict:
    """Definition 3 の勝利条件を、同じ A（setup.A）・同じ t について独立に検査する。

    checker="dense" は従来の密行列検査、checker="blockwise" は大きな L 向けの
    ブロック単位検査を使う。どちらも scheme.open_check とは別実装である。
    """
    if checker not in ("dense", "blockwise"):
        raise ValueError("checker は dense か blockwise")
    A = setup.A_list()
    out: dict = {"setup_kind": setup.kind, "setup_seed": setup.seed, "binding_broken": False,
                 "independent_check_mode": checker, "t": list(t), "sis": None}
    try:
        IND.validate_params(p)
    except ValueError:
        out.update(reason="malformed_input", open_check=[False, False], independent_check=None)
        return out
    if (not IND.is_int_matrix(A, p.n, p.dims()["A"][1]) or
            not IND._is_int_vector(t, p.kappa * p.n * p.tau) or
            any(not IND._is_int_vector(op.f, p.L) or not isinstance(op.s, (tuple, list)) or
                len(op.s) != p.ell + 1 or any(not IND._is_int_vector(x, p.s_len(j)) for j, x in enumerate(op.s))
                for op in (op0, op1))):
        out.update(reason="malformed_input", open_check=[False, False], independent_check=None)
        return out
    oc = [_safe_open_check(p, A, t, op) for op in (op0, op1)]
    check = IND.independent_open_check if checker == "dense" else IND.independent_open_check_blockwise
    try:
        ic = [check(p, A, list(t), list(op.f), [list(x) for x in op.s]) for op in (op0, op1)]
    except IND.TooLarge as e:
        out.update(open_check=oc, independent_check=None, reason="independent_check_too_large", detail=str(e))
        return out
    out["open_check"] = oc
    out["independent_check"] = ic
    out["f_distinct_mod_q"] = [x % p.q for x in op0.f] != [x % p.q for x in op1.f]
    for b in (0, 1):
        if oc[b] != ic[b]["ok"]:
            # 2 つの実装の食い違いは実装の誤りを示すので、成功にせず目立つ理由で返す
            out["reason"] = f"checker_disagreement_{b}"
            return out
    for b in (0, 1):
        if not oc[b]:
            out["reason"] = f"invalid_opening_{b}"
            return out
    if not out["f_distinct_mod_q"]:
        out["reason"] = "same_f"
        return out
    sis_check = IND.sis_collision_check if checker == "dense" else IND.sis_collision_check_blockwise
    sis = sis_check(p, A, op0, op1)
    out["sis"] = sis
    if not sis["ok"]:
        out["reason"] = "sis_check_failed"
        return out
    out["binding_broken"] = True
    out["reason"] = "distinct_f_both_open"
    return out


# ---- 対話（検証者が自分でチャレンジを選ぶ） ----
class HonestProver:
    """正直な証明者を 1 ラウンドずつ動かす（scheme.run_session と同じ計算を段階的に行う）。"""

    def __init__(self, p: Params, stmt: Statement, wit: Witness):
        self.p, self.X = p, stmt.X
        self.s = [list(x) for x in wit.s]
        self.f = list(wit.f)
        self.i = 0

    def _msg(self):
        return list(self.s[0]), partial_eval(self.p, self.X, self.f, self.p.ell - self.i)

    def first(self):
        return self._msg()

    def respond(self, C):
        p = self.p
        r, n, tau, alpha, ell = p.r, p.n, p.tau, p.alpha, p.ell
        # NextW_i（式 16）と f の折り畳み。run_session と同じ式。
        self.s = [apply_CT_kron_I(C, self.s[j + 1], r ** (j + 1) * n * tau * alpha, None)
                  for j in range(len(self.s) - 1)]
        self.f = apply_CT_kron_I(C, self.f, r ** (ell - self.i) * n * tau, p.q)
        self.i += 1
        return self._msg()


def run_interactive(params: Params, stmt: Statement, prover, verifier_rng: random.Random) -> dict:
    """検証者側の対話ドライバ。チャレンジは verifier_rng から検証者自身が引き、外から受け取らない。

    prover は first() と respond(C) を持つ任意のオブジェクト（攻撃者の証明者でもよい）。
    transcript には検証者が実際に送ったチャレンジを記録するので、証明者がチャレンジを偽れない。
    """
    p = params
    tr = Transcript()
    try:
        y, v = prover.first()
        tr.y.append(list(y))
        tr.v.append(list(v))
        for _ in range(p.ell):
            C = random_challenge(p, verifier_rng)
            tr.C.append([list(row) for row in C])
            y, v = prover.respond([list(row) for row in C])
            tr.y.append(list(y))
            tr.v.append(list(v))
    except Exception as e:  # 証明者の不正な応答は拒否として扱う
        return {"transcript": tr, "accepted": False, "reason": f"prover error: {e!r}", "challenges_issued": len(tr.C)}
    ok, reason = verify(p, stmt, tr)
    return {"transcript": tr, "accepted": ok, "reason": reason, "challenges_issued": len(tr.C)}


def evaluation_binding_observation(params: Params, A, t, op0: Opening, op1: Opening, points: Iterable[int],
                                   verifier_seed: int, max_points: int = DEFAULT_EVAL_POINT_CAP,
                                   max_consumed: int | None = None) -> dict:
    """同じ評価点で異なる評価値を、新鮮なチャレンジの対話で両方受理させられるかを 1 回観測する。

    points は攻撃者が選ぶ評価点の候補（τ=1 の一変数評価、§6 / Lemma 13）。
    多項式（係数列）が異なっても、調べた全点で値が同じなら観測にしない。q 個すべてを調べて
    一致した場合は same_function_all_points（Z_q 上の関数として同一）と報告する。
    """
    p = params
    if not (isinstance(max_points, int) and 1 <= max_points <= MAX_EVAL_POINTS):
        raise ValueError(f"max_points は 1..{MAX_EVAL_POINTS} の整数")
    out: dict = {"status": None, "point": None, "u": None, "accepted": None, "challenges_issued": None,
                 "verifier_seed": verifier_seed, "points_examined": 0}
    if p.tau != 1:
        out["status"] = "not_applicable_tau_gt_1"
        return out
    if p.kappa * p.n != 1:
        out["status"] = "not_applicable_block_vector"
        return out
    try:
        valid = [_safe_open_check(p, A, t, op) and
                 IND.independent_open_check(p, A, list(t), list(op.f), [list(x) for x in op.s])["ok"]
                 for op in (op0, op1)]
    except IND.TooLarge:
        out["status"] = "unverified_too_large"
        return out
    if not all(valid):
        out["status"] = "invalid_opening"
        return out
    max_consumed = 4 * max_points if max_consumed is None else max_consumed
    if not IND.is_strict_int(max_consumed) or max_consumed < 1:
        raise ValueError("max_consumed は正の厳密整数")
    covered: set[int] = set()
    chosen = None
    consumed = 0
    iterator = iter(points)
    while consumed < max_consumed:
        try:
            z = next(iterator)
        except StopIteration:
            break
        consumed += 1
        z %= p.q
        if z in covered:
            continue
        if len(covered) >= max_points:
            break
        covered.add(z)
        X = univariate_points(p, z)
        u0, u1 = evaluate(p, X, list(op0.f)), evaluate(p, X, list(op1.f))
        if u0 != u1:
            chosen = (z, X, u0, u1)
            break
    out["points_examined"] = len(covered)
    out["points_consumed"] = consumed
    if chosen is None:
        out["status"] = "same_function_all_points" if len(covered) == p.q else "no_distinguishing_point_within_cap"
        return out
    z, X, u0, u1 = chosen
    vrng = random.Random(verifier_seed)
    runs = []
    for op, u in ((op0, u0), (op1, u1)):
        stmt = Statement(A=[list(r) for r in A], t=list(t), X=X, u=u)
        runs.append(run_interactive(p, stmt, HonestProver(p, stmt, op.witness()), vrng))
    out.update(point=z, u=[u0, u1], accepted=[r["accepted"] for r in runs],
               reasons=[r["reason"] for r in runs], challenges_issued=[r["challenges_issued"] for r in runs])
    out["status"] = "observed_distinct_values_both_accepted" if all(out["accepted"]) else "rejected"
    out["note"] = "この 1 回の対話の観測であり、繰り返しで評価 binding の定義を満たすかは別問題。"
    return out


# ---- ゲーム A ----
def _params_json(p: Params) -> dict:
    return dataclasses.asdict(p) | {"alpha": p.alpha, "L": p.L, "beta0": p.beta0}


def run_game_a(params: Params, setup: SetupRecord, cfg: SearchConfig, verifier_seed: int,
               eval_max_points: int = DEFAULT_EVAL_POINT_CAP) -> dict:
    """ゲーム A: 攻撃者は (params, A) だけを受け取り、正規 opening の衝突を探す。"""
    p = params
    pf = resource_preflight(p, "A", cfg.max_candidates)
    if not pf["ok"]:
        raise ValueError(f"resource preflight: {pf['note']}")
    if not IND.is_int_matrix(setup.A, p.n, p.dims()["A"][1]):
        raise ValueError("malformed_input: A は厳密整数行列でない")
    t0 = time.perf_counter()
    est = estimate_search(p, cfg.max_candidates)
    search = canonical_collision_search(p, setup.A_list(), cfg)  # 攻撃者に渡すのは公開の A だけ
    judge = evaluation = None
    outcome = search["status"]
    if search["status"] == "found":
        c = search["claim"]
        judge = judge_binding(p, setup, c["t"], c["opening0"], c["opening1"])
        outcome = "binding_broken" if judge["binding_broken"] else "claim_rejected_by_checks"
        if judge["binding_broken"]:
            evaluation = evaluation_binding_observation(p, setup.A_list(), c["t"], c["opening0"], c["opening1"],
                                                        range(p.q), verifier_seed, eval_max_points)
    return {
        "game": "A",
        "outcome": outcome,
        "params": _params_json(p),
        "setup": setup.to_json(),
        "counts_toward_random_setup_rate": setup.kind == "random_setup",
        "search_config": cfg.describe(),
        "verifier_seed": verifier_seed,
        "estimate": est,
        "search": {k: v for k, v in search.items() if k != "claim"},
        "claim": search["claim"],
        "judge": judge,
        "evaluation": evaluation,
        "counts": {
            "candidates_tried": search["candidates_tried"],
            "commits": search["commits"],
            "verifier_challenges": sum((evaluation or {}).get("challenges_issued") or []),
        },
        "scope_note": SCOPE_NOTE,
        "wall_seconds": time.perf_counter() - t0,
    }


def survey_random_setups(params: Params, setup_seed_start: int, trials: int, cfg: SearchConfig, verifier_seed: int = 0,
                         total_time_limit: float | None = None) -> dict:
    """random Setup を全体予算中に逐次生成する。試行結果も実施分だけ保持する。"""
    p = params
    if total_time_limit is not None and not (isinstance(total_time_limit, (int, float)) and
                                               math.isfinite(total_time_limit) and total_time_limit > 0):
        raise ValueError("total_time_limit は有限の正の秒数")
    pf = resource_preflight(p, "A", cfg.max_candidates)
    if not pf["ok"]:
        raise ValueError(f"resource preflight: {pf['note']}")
    start = cfg.clock()
    per_trial, counts = [], {}
    for offset in range(trials):
        if total_time_limit is not None and cfg.clock() - start >= total_time_limit:
            counts["not_run_time_limit"] = trials - offset
            break
        seed = setup_seed_start + offset
        s = random_setup(p, seed)
        remaining = cfg.time_limit
        if total_time_limit is not None:
            remaining = min(remaining, total_time_limit - (cfg.clock() - start))
            if remaining <= 0:
                counts["not_run_time_limit"] = trials - offset
                break
        g = run_game_a(p, s, dataclasses.replace(cfg, time_limit=remaining), verifier_seed)
        r = {"setup_seed": seed, "outcome": g["outcome"],
             "candidates_tried": g["counts"]["candidates_tried"],
             "evaluation_status": (g["evaluation"] or {}).get("status"),
             "sis_layer_j": ((g["judge"] or {}).get("sis") or {}).get("layer_j"),
             "wall_seconds": g["wall_seconds"]}
        counts[r["outcome"]] = counts.get(r["outcome"], 0) + 1
        per_trial.append(r)
        if cfg.progress:
            cfg.progress({"phase": "survey_trial", "done": offset + 1, "of": trials, **r})
    n = trials
    return {
        "game": "A-survey",
        "params": _params_json(p),
        "setup_kind": "random_setup",
        "setup_seed_range": {"start": setup_seed_start, "stop": setup_seed_start + trials},
        "setup_seeds": [x["setup_seed"] for x in per_trial],
        "trials": n,
        "counts": counts,
        "success_rate": counts.get("binding_broken", 0) / n if n else None,
        "rate_definition": "binding_broken の試行数 / 全試行数（予算切れ・時間切れ・未実行も分母に含む）。"
                           "正規 opening 探索・指定上限での値で、攻撃一般の成功確率ではない。",
        "search_config": cfg.describe(),
        "verifier_seed": verifier_seed,
        "total_time_limit": total_time_limit,
        "estimate": estimate_search(p, cfg.max_candidates),
        "per_trial": per_trial,
        "scope_note": SCOPE_NOTE,
        "elapsed_seconds": cfg.clock() - start,
    }


# ---- ゲーム B ----
@dataclass(frozen=True)
class PublicView:
    """ゲーム B の攻撃者が受け取る公開情報のすべて。witness・seed・乱数生成器は含めない。"""

    params: Params
    A: tuple
    t: tuple
    X: tuple
    u: tuple
    transcripts: tuple


def _freeze(x):
    if isinstance(x, list):
        return tuple(_freeze(v) for v in x)
    return x


def _thaw(x):
    if isinstance(x, tuple):
        return [_thaw(v) for v in x]
    return x


def make_public_view(p: Params, stmt: Statement, transcripts: list[Transcript]) -> PublicView:
    """公開 statement と transcript の独立コピーだけで PublicView を作る。"""
    return PublicView(params=p, A=_freeze(stmt.A), t=_freeze(stmt.t), X=_freeze(stmt.X), u=_freeze(stmt.u),
                      transcripts=tuple(copy.deepcopy(tr) for tr in transcripts))


def game_b_attack(view: PublicView, cfg: SearchConfig) -> dict:
    """ゲーム B の攻撃者。recover の戻り値だけを opening として使い、同じ t の別 opening を探す。"""
    p = view.params
    # cfg.time_limit はこの攻撃全体（recover + 探索）の予算。recover は途中で中断できないので、
    # 終わった後に経過時間を差し引き、期限切れなら探索に進まない。
    start = cfg.clock()
    deadline = start + cfg.time_limit
    stmt = Statement(A=_thaw(view.A), t=_thaw(view.t), X=_thaw(view.X), u=_thaw(view.u))
    copied = [copy.deepcopy(tr) for tr in view.transcripts]
    if cfg.clock() >= deadline:
        return {"recover_status": None, "rejected": [], "layers": [], "recover_checks": {},
                "recover_clock_seconds": cfg.clock() - start, "candidates_tried": 0,
                "recovered_opening": None, "claim": None, "status": "time_limit", "phase": "before_recover"}
    res = _recovery.recover(p, stmt, copied)
    out: dict = {"recover_status": res.status, "rejected": list(res.rejected),
                 "layers": [dict(L.__dict__) for L in res.layers], "recover_checks": dict(res.checks),
                 "recover_clock_seconds": cfg.clock() - start,
                 "candidates_tried": 0, "recovered_opening": None, "claim": None}
    if res.status != "recovered" or res.witness is None:
        out["status"] = "recovery_failed"
        return out
    op0 = Opening.of([x % p.q for x in res.witness.f], res.witness.s)
    out["recovered_opening"] = op0.to_json()
    remaining = deadline - cfg.clock()
    if remaining <= 0:
        out["status"], out["phase"] = "time_limit", "after_recover"
        return out
    search = canonical_second_opening_search(p, stmt.A, stmt.t, op0.f, dataclasses.replace(cfg, time_limit=remaining))
    out["candidates_tried"] = search["candidates_tried"]
    out["search"] = {k: v for k, v in search.items() if k != "opening"}
    out["status"] = search["status"]
    if search["status"] == "found":
        out["claim"] = {"t": list(stmt.t), "opening0": op0, "opening1": search["opening"]}
    return out


def collection_estimate(p: Params, m: int) -> dict:
    """ゲーム B の収集で保持する整数の数とメモリの粗い目安。

    1 transcript = Σ_i (|y_i| + |v_i|) + ℓ·rκ·κ 個の整数。収集・PublicView・recover 用の 3 コピーを持ち、
    Python の int とリストの参照で 1 整数 ≈ 36 バイトとした粗い値（実測ではない）。
    """
    d = p.dims()
    ints = (p.ell + 1) * (d["y"] + d["v"]) + p.ell * p.r * p.kappa * p.kappa
    return {"sessions": m, "ints_per_transcript": ints, "copies": 3, "bytes_rough": 3 * 36 * ints * m}


def run_game_b(params: Params, *, setup_seed: int, witness_seed: int, verifier_seed: int, eval_verifier_seed: int,
               extra_sessions: int, cfg: SearchConfig, tamper: list[int] | None = None,
               eval_max_points: int = DEFAULT_EVAL_POINT_CAP) -> dict:
    """ゲーム B の runner。収集 → 公開 view → 攻撃 → 独立判定 → （最後に）正解との比較。

    tamper に番号を与えると、その transcript の y_0 をノルム上限を超える値に書き換えて、
    公開チャネル上の改ざんを模擬する（検証で拒否され、復元から除外されることの確認用）。
    """
    p = params
    t_wall = time.perf_counter()
    start = cfg.clock()
    deadline = start + cfg.time_limit
    if p.ell * math.log2(p.r) > math.log2(MAX_SESSIONS + abs(extra_sessions) + 1):
        raise ValueError("resource preflight: セッション数指数が上限を超える")
    m = p.r**p.ell + extra_sessions
    if not 1 <= m <= MAX_SESSIONS:
        raise ValueError(f"セッション数 r^ℓ + extra = {m} が 1..{MAX_SESSIONS} の範囲外")
    tampered = sorted(set(tamper or []))
    if any(not isinstance(i, int) or not 0 <= i < m for i in tampered):
        raise ValueError(f"tamper の番号は 0..{m - 1} の整数")
    pf = resource_preflight(p, "B", cfg.max_candidates, sessions=m, extra_sessions=extra_sessions)
    coll = collection_estimate(p, m)
    coll["bytes_rough"] = pf["bytes_rough"]
    coll["resource_components_ints"] = pf["components_ints"]
    coll["note"] = pf["note"]
    if not pf["ok"] or pf["bytes_rough"] is None or pf["bytes_rough"] > MAX_RESOURCE_BYTES:
        raise ValueError(f"resource preflight: 推定メモリ {pf['bytes_rough']} B > 上限 {MAX_RESOURCE_BYTES} B")
    setup = random_setup(p, setup_seed)
    A = setup.A_list()
    wrng = random.Random(witness_seed)
    f = [wrng.randrange(p.q) for _ in range(p.L)]
    t, s = commit(p, A, f)
    if p.tau == 1:
        X = univariate_points(p, wrng.randrange(p.q))
    else:
        X = [[[wrng.randrange(p.q) for _ in range(p.r * p.tau)] for _ in range(p.tau)] for _ in range(p.ell + 1)]
    stmt = Statement(A=A, t=t, X=X, u=evaluate(p, X, f))
    wit = Witness(s=s, f=f)
    result: dict = {
        "game": "B",
        "params": _params_json(p),
        "setup": setup.to_json(),
        "counts_toward_random_setup_rate": True,
        "seeds": {"setup_seed": setup_seed, "witness_seed": witness_seed, "verifier_seed": verifier_seed,
                  "eval_verifier_seed": eval_verifier_seed, "search_seed": cfg.search_seed},
        "search_config": cfg.describe(),
        "estimate": estimate_search(p, cfg.max_candidates),
        "collection_estimate": coll,
        "time_limit_is_soft": True,
        "time_limit_note": TIME_LIMIT_NOTE,
        "judge": None, "evaluation": None, "attack": None,
        "scope_note": SCOPE_NOTE,
    }

    # 1. 収集: 検証者が自分の乱数で毎回新しいチャレンジを選ぶ対話を m 回行う
    vrng = random.Random(verifier_seed)
    transcripts, accepted = [], []
    for _ in range(m):
        if cfg.clock() > deadline:
            result.update(outcome="time_limit", phase="collection",
                          collection={"sessions": m, "completed": len(transcripts)},
                          wall_seconds=time.perf_counter() - t_wall)
            return result
        r = run_interactive(p, stmt, HonestProver(p, stmt, wit), vrng)
        transcripts.append(r["transcript"])
        accepted.append(r["accepted"])
    for idx in tampered:
        transcripts[idx].y[0][0] = 10 * p.q + p.beta0  # ノルム上限 β を必ず超える
    result["collection"] = {"sessions": m, "accepted": accepted, "tampered": tampered,
                            "challenges_issued": m * p.ell}

    # 2. 攻撃: 公開 view だけを渡す（witness・seed・乱数生成器は渡さない）
    remaining = deadline - cfg.clock()
    if remaining <= 0:
        result.update(outcome="time_limit", phase="before_attack", wall_seconds=time.perf_counter() - t_wall)
        return result
    view = make_public_view(p, stmt, transcripts)
    if cfg.clock() >= deadline:
        result.update(outcome="time_limit", phase="public_view_copy", wall_seconds=time.perf_counter() - t_wall)
        return result
    remaining = deadline - cfg.clock()
    if remaining <= 0:
        result.update(outcome="time_limit", phase="public_view_copy", wall_seconds=time.perf_counter() - t_wall)
        return result
    attack = game_b_attack(view, dataclasses.replace(cfg, time_limit=remaining))
    claim = attack.pop("claim")
    result["attack"] = attack
    result["claim"] = claim

    # 3. 判定（独立検査）と評価 binding の観測
    if attack["status"] == "recovery_failed":
        outcome = "recovery_failed"
    elif claim is None:
        outcome = attack["status"]
    else:
        # 判定は攻撃者が申告した t ではなく、runner が保持する観測済みの t で行う
        judge = judge_binding(p, setup, t, claim["opening0"], claim["opening1"])
        result["judge"] = judge
        outcome = "binding_broken" if judge["binding_broken"] else "claim_rejected_by_checks"
        if judge["binding_broken"]:
            # 攻撃者が選ぶ評価点: statement の点（公開 X から読める）を先頭に、Z_q を順に
            z_pub = view.X[0][0][1] if p.tau == 1 and p.r >= 2 else 0
            # 実体のリストを作らず遅延生成する（大きい q でも eval_max_points 件で打ち切られる）
            pts = itertools.chain((z_pub,), range(p.q))
            result["evaluation"] = evaluation_binding_observation(
                p, A, t, claim["opening0"], claim["opening1"], pts, eval_verifier_seed, eval_max_points)
    result["outcome"] = outcome

    # 4. 正解との比較（runner だけが行う。攻撃側には渡していない）
    rec = attack.get("recovered_opening")
    truth = {"recovered_f_equals_true_f": None, "recovered_s_equals_true_s": None, "second_f_equals_true_f": None}
    if rec is not None:
        truth["recovered_f_equals_true_f"] = [x % p.q for x in rec["f"]] == f
        truth["recovered_s_equals_true_s"] = rec["s"] == s
    if claim is not None:
        truth["second_f_equals_true_f"] = list(claim["opening1"].f) == f
    result["truth_check"] = truth
    result["wall_seconds"] = time.perf_counter() - t_wall
    return result


# ---- 手選びの極小例（意図的に弱い A） ----
EXAMPLE_PARAMS = Params(q=5, n=1, r=2, kappa=1, tau=1, ell=0, delta=2)


def handpicked_weak_example() -> dict:
    """q=5, r=2, n=κ=τ=1, ℓ=0, δ=2（α=3, L=2）、A=[[1,1,0,0,0,0]] の手選び例。"""
    p = EXAMPLE_PARAMS
    setup = adversarial_setup(p, [[1, 1, 0, 0, 0, 0]], "手選びの弱い A（第 1・2 列が等しい）。Setup の出力ではない")
    return {
        "params": p,
        "setup": setup,
        "t": [1],
        "opening0": Opening.of([1, 0], [[1, 0, 0, 0, 0, 0]]),
        "opening1": Opening.of([2, 0], [[0, 1, 0, 0, 0, 0]]),
        "demonstrates_random_setup_break": False,
        "scope_note": "手選びの極小例。意図的に弱い A を使っており、random Setup に対する攻撃成功を示さない。",
    }


def run_handpicked_example(verifier_seed: int = 0) -> dict:
    ex = handpicked_weak_example()
    p = ex["params"]
    judge = judge_binding(p, ex["setup"], ex["t"], ex["opening0"], ex["opening1"])
    ev = evaluation_binding_observation(p, ex["setup"].A_list(), ex["t"], ex["opening0"], ex["opening1"],
                                        [0], verifier_seed)
    return {"game": "handpicked-example", "params": _params_json(p), "setup": ex["setup"].to_json(),
            "t": ex["t"], "opening0": ex["opening0"], "opening1": ex["opening1"],
            "judge": judge, "evaluation": ev,
            "demonstrates_random_setup_break": False, "scope_note": ex["scope_note"]}


# ---- 出力（既存ファイルを絶対に上書きしない） ----
def to_jsonable(obj):
    """Opening・SetupRecord・Transcript・Params などを JSON 化できる形にする。"""
    if isinstance(obj, (Opening, SetupRecord)):
        return obj.to_json()
    if isinstance(obj, Params):
        return _params_json(obj)
    if isinstance(obj, Transcript):
        return {"y": obj.y, "v": obj.v, "C": obj.C}
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, range)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, float) and not math.isfinite(obj):
        return str(obj)
    return obj


def write_new_json(path, obj) -> Path:
    """新規ファイルにだけ書く。既に存在すれば FileExistsError（'x' モードで競合も防ぐ）。"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "x", encoding="utf-8") as fh:
        json.dump(to_jsonable(obj), fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    return path


@dataclass
class ProgressLog:
    """中間結果を JSON Lines で新規ファイルに追記し、標準出力にも出す。"""

    path: Path | None
    stream: Callable[[str], None] = print
    _fh: object = field(default=None, repr=False)

    def __post_init__(self):
        if self.path is not None:
            self.path = Path(self.path)
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self._fh = open(self.path, "x", encoding="utf-8")

    def __call__(self, info: dict):
        line = json.dumps(to_jsonable(info), ensure_ascii=False)
        self.stream(f"[progress] {line}")
        if self._fh is not None:
            self._fh.write(line + "\n")
            self._fh.flush()

    def close(self):
        if self._fh is not None:
            self._fh.close()
            self._fh = None
