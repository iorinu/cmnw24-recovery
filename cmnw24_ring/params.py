"""Appendix A 方式のパラメータ・次元・Table 4 の値・A.3 のサイズ式。"""

from __future__ import annotations

import copy
from dataclasses import dataclass, field, replace

from cmnw24_recovery.field import is_prime

# 論文 Table 4（λ = 128）。PDF p.38 を目視で確認して転記した値
TABLE4 = {
    12: dict(L=2**12, log_q=60, d=32, n=76, alpha=3, kappa=8, l=3, r0=6, r1=3, r2=3,
             commitment_kb=106, proof_kb=185),
    16: dict(L=2**16, log_q=60, d=32, n=69, alpha=4, kappa=8, l=3, r0=13, r1=9, r2=8,
             commitment_kb=242, proof_kb=602),
    20: dict(L=2**20, log_q=64, d=32, n=76, alpha=4, kappa=8, l=2, r0=29, r1=28, r2=17,
             commitment_kb=542, proof_kb=1.77 * 1024),
}


def prime_5mod8_below(bound: int) -> int:
    """bound 未満で q ≡ 5 (mod 8) を満たす最大の素数（Appendix A は q ≡ 5 mod 8 を要求）。"""
    k = bound - 1
    k -= (k - 5) % 8
    while not is_prime(k):
        k -= 8
    return k


def _bits_ceil_log2(x: int) -> int:
    """⌈log2 x⌉（x ≥ 1）。"""
    return (x - 1).bit_length()


@dataclass(frozen=True)
class RingParams:
    q: int
    d: int
    n: int
    delta: int
    kappa: int
    lam: int
    r0: int
    r1: int
    r2: int
    L: int  # 評価する多項式の係数（R_q の元）の個数。capacity との差はゼロ詰め
    label: str = field(default="custom", compare=False)

    def __post_init__(self):
        # Appendix A の前提：q は q ≡ 5 (mod 8) の奇素数、d は 2 のべき
        if not is_prime(self.q) or self.q % 8 != 5:
            raise ValueError(f"q={self.q} は q ≡ 5 (mod 8) の素数でない")
        if self.d & (self.d - 1):
            raise ValueError("d は 2 のべき")
        if self.delta < 2:
            raise ValueError("δ ≥ 2")

    # ---- 導出値 ----
    @property
    def alpha(self) -> int:
        """α = ⌈log_δ q⌉（整数演算で計算）。"""
        a, v = 0, 1
        while v < self.q:
            v *= self.delta
            a += 1
        return a

    @property
    def log_q(self) -> int:
        """⌈log q⌉（A.3 のサイズ式・l の定義で使う）。"""
        return _bits_ceil_log2(self.q)

    @property
    def l(self) -> int:  # noqa: E743
        """l = ⌈λ / log q⌉（Fig. 7 の脚注）。"""
        return -(-self.lam // self.log_q)

    @property
    def capacity(self) -> int:
        """r0 r1 r2 n（Eq.(18) で扱える R_q 係数の個数）。"""
        return self.r0 * self.r1 * self.r2 * self.n

    @property
    def padding(self) -> int:
        return self.capacity - self.L

    def require_capacity(self) -> None:
        """容量 r0 r1 r2 n が L 以上でなければ ValueError。

        生成時（__post_init__）には検査しない：Table 4 の L=2^16 列のように容量が足りない設定でも
        params / estimate で値を観察・見積もりできるようにするため。f を実際に作る・扱う入口でだけ呼ぶ。
        """
        if self.capacity < self.L:
            raise ValueError(
                f"{self.label}: 容量 r0·r1·r2·n = {self.r0}·{self.r1}·{self.r2}·{self.n} = {self.capacity} が "
                f"L = {self.L} に {self.L - self.capacity} 個足りない。f の末尾が表現できず結果が誤るため実行を拒否する"
            )

    @property
    def beta(self) -> int:
        """正規 opening のノルム上限。G^{-1} の桁は [0, δ) なので δ-1。"""
        return self.delta - 1

    # Lemma 5（完全性）で要求される最小の値をそのまま使う
    @property
    def beta1(self) -> int:
        return self.beta * self.r0 * self.kappa * self.d

    @property
    def beta_p(self) -> int:
        return self.beta1 * self.r2 * self.n * self.alpha * self.d

    @property
    def beta2(self) -> int:
        return self.beta1 * self.r1 * self.kappa * self.d

    def dims(self) -> dict:
        a, n = self.alpha, self.n
        return {
            "A1": (n, self.r1 * n * a), "A2": (n, self.r2 * n * a),
            "t": self.r0 * n, "s1": self.r0 * self.r1 * n * a, "s2": self.capacity * a,
            "f": self.capacity, "x0": self.r0, "x1": self.r1, "x2": self.r2 * n,
            "v0": self.r0, "y1": self.r1 * n * a, "e": self.r1 * self.r2 * n * a, "v1": self.r1,
            "P": (self.lam, self.r2 * n * a * self.d), "p": self.lam * self.r1, "B": (self.l, self.lam),
            "gamma": self.l * self.r1, "y2": self.r2 * n * a,
        }

    def checks(self) -> dict:
        h = self.q // 2
        return {
            "q_prime_5mod8": is_prime(self.q) and self.q % 8 == 5,
            # [LS18]: ‖c - c'‖ ≤ 2κ < sqrt(q/2) なら差は可逆。κ < sqrt(q/8) ⇔ 8κ^2 < q
            "kappa_lt_sqrt_q_over_8": 8 * self.kappa**2 < self.q,
            # ノルム検査が mod q の巻き戻りで無意味にならないこと
            "beta1_lt_q_half": self.beta1 < h,
            "beta2_lt_q_half": self.beta2 < h,
            "beta_p_lt_q_half": self.beta_p < h,
            "capacity_ge_L": self.capacity >= self.L,
        }

    # ---- A.3 のサイズ式 ----
    def commitment_bits(self) -> int:
        """r0 · n · d · ⌈log q⌉。"""
        return self.r0 * self.n * self.d * self.log_q

    def proof_bits(self, beta1=None, beta2=None, beta_p=None) -> int:
        """r0·d⌈log q⌉ + r1·(nαd⌈log 2β1⌉ + d⌈log q⌉ + λ⌈log 2βp⌉ + l·d⌈log q⌉) + r2·nαd⌈log 2β2⌉。"""
        b1 = self.beta1 if beta1 is None else beta1
        b2 = self.beta2 if beta2 is None else beta2
        bp = self.beta_p if beta_p is None else beta_p
        lq, d, na = self.log_q, self.d, self.n * self.alpha
        lg = lambda b: _bits_ceil_log2(2 * max(b, 1))  # noqa: E731
        return (self.r0 * d * lq
                + self.r1 * (na * d * lg(b1) + d * lq + self.lam * lg(bp) + self.l * d * lq)
                + self.r2 * na * d * lg(b2))

    def soundness_error_log2(self) -> float:
        """A.2 の知識健全性誤差 (r0+r1)/(2κ+1)^d + (2r2nαd+λ)/2^λ の log2（参考値）。"""
        import math
        t1 = (self.r0 + self.r1) / (2 * self.kappa + 1) ** self.d
        t2 = (2 * self.r2 * self.n * self.alpha * self.d + self.lam) / 2**self.lam
        return math.log2(t1 + t2)

    def summary(self) -> dict:
        return {
            "label": self.label, "q": self.q, "q_bits": self.q.bit_length(), "q_mod_8": self.q % 8,
            "d": self.d, "n": self.n, "delta": self.delta, "alpha": self.alpha, "kappa": self.kappa,
            "lambda": self.lam, "l": self.l, "r0": self.r0, "r1": self.r1, "r2": self.r2,
            "L": self.L, "capacity": self.capacity, "padding": self.padding,
            "beta": self.beta, "beta1": self.beta1, "beta2": self.beta2, "beta_p": self.beta_p,
            "checks": self.checks(), "dims": self.dims(),
            "commitment_bytes": self.commitment_bits() // 8,
            "proof_bytes_lemma5_bounds": self.proof_bits() // 8,
            "soundness_error_log2": self.soundness_error_log2(),
        }


def table4_params(row: int) -> RingParams:
    """Table 4 の列（12, 16, 20 = log2 L）から具体パラメータを作る。

    表にない値の選び方：
      q：2^{log q} 未満で q ≡ 5 (mod 8) を満たす最大の素数（⌈log q⌉ が表の値と一致）
      δ：2^{⌈log q / α⌉}（α = ⌈log_δ q⌉ が表の α になる最小の 2 のべき）
      λ = 128（表題の security level）
    """
    t = TABLE4[row]
    q = prime_5mod8_below(2 ** t["log_q"])
    delta = 2 ** (-(-t["log_q"] // t["alpha"]))
    return RingParams(q=q, d=t["d"], n=t["n"], delta=delta, kappa=t["kappa"], lam=128,
                      r0=t["r0"], r1=t["r1"], r2=t["r2"], L=t["L"], label=f"table4-L2^{row}")


# adjust_params で変えてよい項目（label は名前なので含めない）
_ADJUSTABLE = ("q", "d", "n", "delta", "kappa", "lam", "r0", "r1", "r2", "L")


def adjust_params(base: RingParams, label: str, **changes) -> RingParams:
    """base の一部の値だけを変えた実験用パラメータを作る。

    変更がない・存在しない項目・元と同じ値・変更後も容量不足、のいずれも ValueError にする
    （「何を変えたか」を必ず明示させ、変えたつもりで実行できない設定を作らないため）。
    """
    if not changes:
        raise ValueError("adjust_params: 変更する項目がない")
    bad = [k for k in changes if k not in _ADJUSTABLE]
    if bad:
        raise ValueError(f"adjust_params: 変更できない項目 {bad}（変更できるのは {_ADJUSTABLE}）")
    same = [k for k, v in changes.items() if getattr(base, k) == v]
    if same:
        raise ValueError(f"adjust_params: 元と同じ値の項目 {same}")
    p = replace(base, label=label, **changes)  # frozen なので元の base は変わらない
    p.require_capacity()
    return p


def single_param_candidates(p: RingParams) -> dict:
    """r0, r1, r2, n のどれか 1 つだけを増やして容量 ≥ L にするときの最小値と、そのときのゼロ詰め数。"""
    out = {}
    for k in ("r0", "r1", "r2", "n"):
        rest = p.capacity // getattr(p, k)  # 残り 3 つの積
        v = -(-p.L // rest)  # ⌈L / rest⌉
        out[k] = {"value": v, "capacity": v * rest, "padding": v * rest - p.L}
    return out


# 論文 Table 4 の値ではない、実験用に値を変えたプリセット。TABLE4 と table4-<row> は変更しない。
# L=2^16 列は表の値のままでは容量 64584 < 65536 で実行できないため、n だけを最小限増やした
# （選んだ根拠・他の候補・未評価の点は docs/table4-experiment.md §8）
ADJUSTED_TABLE4 = {
    "table4-16-adjusted-n71": dict(row=16, changes={"n": 71}),
}


def adjusted_table4_params(name: str) -> RingParams:
    spec = ADJUSTED_TABLE4[name]
    return adjust_params(table4_params(spec["row"]), name, **spec["changes"])


def adjustment_info(name: str) -> dict:
    """調整プリセットの出自（論文値との差分）。params の出力と実験結果 JSON に付ける。"""
    spec = ADJUSTED_TABLE4[name]
    orig, adj = table4_params(spec["row"]), adjusted_table4_params(name)
    return {
        "is_table4_value": False,
        "is_table4_value_scope": TABLE4_VALUE_SCOPE,
        "security_evaluated": False,
        "note": "論文 Table 4 の値ではない。容量不足を解消するため値を変えた実験用設定。"
                "証明サイズ・コミットメントサイズ・安全性が Table 4 の列と同じとは言えず、評価もしていない",
        "base_preset": f"table4-{spec['row']}",
        "table4_row": dict(TABLE4[spec["row"]]),  # 論文の値（参照用のコピー）
        "changes": {k: {"table4": getattr(orig, k), "adjusted": v} for k, v in spec["changes"].items()},
        "capacity": {"table4": orig.capacity, "adjusted": adj.capacity},
        "padding": {"table4": orig.padding, "adjusted": adj.padding},
        "single_param_candidates": single_param_candidates(orig),
    }


def tiny_presets() -> dict[str, RingParams]:
    """テスト・小規模実験用。Table 4 の値ではなく、構造だけ同じ小さな設定。"""
    return {
        "tiny-d4": RingParams(q=prime_5mod8_below(2**20), d=4, n=1, delta=16, kappa=1, lam=8,
                              r0=2, r1=2, r2=2, L=7, label="tiny-d4"),
        "tiny-d8-n2": RingParams(q=prime_5mod8_below(2**24), d=8, n=2, delta=64, kappa=2, lam=8,
                                 r0=3, r1=2, r2=1, L=12, label="tiny-d8-n2"),
    }


def mid_presets() -> dict[str, RingParams]:
    """Table 4 と同じ q・d・δ・κ・λ で、n と r を小さくした中間規模。"""
    q = prime_5mod8_below(2**60)
    return {
        "mid-d32": RingParams(q=q, d=32, n=2, delta=2**20, kappa=8, lam=128,
                              r0=3, r1=2, r2=2, L=24, label="mid-d32"),
    }


# Table 4 の各列に数値で載っているパラメータ。commitment_kb / proof_kb は方式から出る結果のサイズなので含めない
TABLE4_LISTED_PARAMS = ("L", "log_q", "d", "n", "alpha", "kappa", "l", "r0", "r1", "r2")

# is_table4_value / provenance.kind = "table4" が意味する範囲（機械可読）。
# 「表に列挙されたパラメータと一致するプリセット」というだけで、論文の方式や全値を再現したことは意味しない。
TABLE4_VALUE_SCOPE = "table4_listed_params_only"
TABLE4_SCOPE_NOTE = {
    "is_table4_value_scope": TABLE4_VALUE_SCOPE,
    "listed_params": list(TABLE4_LISTED_PARAMS),
    "description": "is_table4_value=true は、Table 4 の列に載っているパラメータ（L, log q, d, n, α, κ, l, r0, r1, r2）と"
                   "プリセットの値が一致することだけを表す。論文の方式・全値の再現を意味しない",
    # 表にない値はこの実験で選んだ（table4_params の docstring と同じ規則）
    "chosen_by_this_experiment": {
        "q": "2^{log q} 未満で q ≡ 5 (mod 8) を満たす最大の素数",
        "delta": "α = ⌈log_δ q⌉ が表の α になる最小の 2 のべき",
        "lambda": "128（表題の security level から）",
        "beta": "δ − 1、β1・β2・βp は Lemma 5 の最悪上限",
    },
    "paper_optimizations_implemented": False,
    "not_implemented": ["HNF 最適化（A_i = [A'_i | I_n]、y の一部を省略）", "A.3 の確率的なノルム上限"],
    # 全列では照合していないので bool にはせず、確認済みの不一致だけを書く（docs/table4-experiment.md §2, §8.1）
    "sizes_note": "表の commitment / proof サイズとの一致は保証しない（例：L=2^12 の証明は式で 204.1 KiB、表は 185KB）",
    "full_reproduction": False,
    "security_evaluated": False,
}


def table4_listed_match(p: RingParams, row: int) -> dict:
    """表の列に載っているパラメータごとに、p の値が表と一致するか（{名前: {table4, actual, match}}）。"""
    return {k: {"table4": TABLE4[row][k], "actual": getattr(p, k), "match": getattr(p, k) == TABLE4[row][k]}
            for k in TABLE4_LISTED_PARAMS}


def preset_provenance(p: RingParams) -> dict:
    """p がどのプリセットに由来するか（表の列と一致 / 調整済み / 小規模 / 中間規模 / それ以外）。

    ラベルだけでは判定しない：ラベルが一致し、かつ値もプリセットと完全に同じとき（dataclass の == は
    label を比べない）だけそのプリセットとみなす。値を書き換えたものは "custom" にして表の値と混同させない。
    kind = "table4"（is_table4_value = true）は「表に列挙されたパラメータと一致するプリセット」の意味に限る。
    q・δ などはこの実験で選んだ値で、論文の最適化も実装していない（TABLE4_SCOPE_NOTE）。
    """
    groups = [("small", tiny_presets()), ("mid", mid_presets()),
              ("table4", {f"table4-{row}": table4_params(row) for row in TABLE4}),
              ("adjusted_table4", {name: adjusted_table4_params(name) for name in ADJUSTED_TABLE4})]
    for kind, presets in groups:
        for name, q in presets.items():
            if p.label == q.label and p == q:
                out = {"kind": kind, "preset": name, "label": p.label, "is_table4_value": kind == "table4",
                       "is_table4_value_scope": TABLE4_VALUE_SCOPE}
                if kind == "table4":
                    row = int(name.split("-")[1])
                    out["table4_listed_params"] = table4_listed_match(p, row)
                    out["table4_scope"] = copy.deepcopy(TABLE4_SCOPE_NOTE)
                elif kind == "adjusted_table4":
                    row = ADJUSTED_TABLE4[name]["row"]
                    out["base_preset"] = f"table4-{row}"
                    out["table4_listed_params"] = table4_listed_match(p, row)
                    out["table4_scope"] = copy.deepcopy(TABLE4_SCOPE_NOTE)
                return out
    return {"kind": "custom", "preset": None, "label": p.label, "is_table4_value": False,
            "is_table4_value_scope": TABLE4_VALUE_SCOPE,
            "note": "既存のどのプリセットとも値が一致しない設定（論文 Table 4 の値ではない）"}


def provenance_fields(p: RingParams) -> dict:
    """結果 JSON に付ける出自のキー一式。表の列なら table4_row、調整済みなら adjusted_from_table4 を付ける。"""
    prov = preset_provenance(p)
    out = {"preset": prov["preset"], "provenance": prov, "params": p.summary()}
    if prov["kind"] == "table4":
        out["table4_row"] = dict(TABLE4[int(prov["preset"].split("-")[1])])
    elif prov["kind"] == "adjusted_table4":
        out["adjusted_from_table4"] = adjustment_info(prov["preset"])
    return out


def all_presets() -> dict[str, RingParams]:
    out = dict(tiny_presets())
    out.update(mid_presets())
    for row in TABLE4:
        out[f"table4-{row}"] = table4_params(row)
    for name in ADJUSTED_TABLE4:
        out[name] = adjusted_table4_params(name)
    return out
