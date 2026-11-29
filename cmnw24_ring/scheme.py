"""Appendix A：Eq.(18) のコミットメントと Fig. 7 の 9 ラウンド対話型評価証明。

ベクトルの並び（論文の Kronecker 積の定義どおり）:
- G_m = I_m ⊗ g^T（Appendix A の定義）。長さ mα のベクトル s の i 番目の α 個 s[iα..iα+α-1] が
  m 個の出力の i 番目 Σ_k δ^k s[iα+k] になる。
- s1 = (s1_1, ..., s1_{r0})、各ブロックは長さ r1 n α。y1 = Σ_i c1_i · s1_i。
- s2 = (s2_1, ..., s2_{r0})、各ブロックは長さ r1 r2 n α で、さらに r1 個の長さ r2 n α の小ブロックに分かれる。
  e = Σ_i c1_i · s2_i = (e_1, ..., e_{r1})、y2 = Σ_j c2_j · e_j。
- f = G s2 の添字 (i0, i1, i2)（i2 < r2 n）を k = (i0·r1 + i1)·r2n + i2 と一列に並べ、
  F(Y) = Σ_k f_k Y^k を点 z ∈ R_q で評価する：x2[i] = z^i, x1[i] = z^{r2 n i}, x0[i] = z^{r1 r2 n i}。
- γ は j（r1 側）を外側に並べる：gamma[j·l + i] = γ_{i,j}。(c2^T ⊗ I_l)·γ = N·y2 が成り立つのはこの並び。

P は λ × (r2 n α d) の 3 値行列。メモリ節約のため bytes に「値 + 1」（0,1,2）を行優先で詰めて持つ。
"""

from __future__ import annotations

import functools
import operator
from dataclasses import dataclass, field

from .params import RingParams
from .ring import Ring


@functools.lru_cache(maxsize=None)
def ring_of(p: RingParams) -> Ring:
    return Ring(p.q, p.d)


# 1 バイトの乱数 b を χ（-1:1/4, 0:1/2, 1:1/4）に写す表。b0 - b1（b0,b1 は独立な 1 ビット）+ 1
_CHI_TABLE = bytes(((b & 1) - ((b >> 1) & 1) + 1) for b in range(256))


@dataclass
class Statement:
    A1: list  # n × r1nα
    A2: list  # n × r2nα
    t: list
    z: list  # 評価点（参考）。検証には x0, x1, x2 を使う
    x0: list
    x1: list
    x2: list
    u: list
    cache: dict = field(default_factory=dict, compare=False, repr=False)


@dataclass
class Witness:
    s1: list
    s2: list
    f: list  # 長さ capacity（末尾 padding 個は 0）


@dataclass
class Transcript:
    v0: list
    c1: list
    y1: list
    v1: list
    P: bytes
    p: list
    B: list
    gamma: list
    c2: list
    y2: list


# ---- gadget ----
def gadget_inverse(p: RingParams, vec: list) -> list:
    """G_m^{-1}：各係数を δ 進 α 桁（0 ≤ 桁 < δ）に分解する。"""
    a, dl = p.alpha, p.delta
    out = []
    for elem in vec:
        digs = [[0] * p.d for _ in range(a)]
        for c, x in enumerate(elem):
            for k in range(a):
                x, digs[k][c] = divmod(x, dl)
        out.extend(digs)
    return out


def gadget_apply(p: RingParams, s: list) -> list:
    """G_m · s（m = len(s)/α）。"""
    a, q = p.alpha, p.q
    pw = [pow(p.delta, k, q) for k in range(a)]
    out = []
    for i in range(len(s) // a):
        blk = s[i * a:(i + 1) * a]
        out.append([sum(pw[k] * blk[k][c] for k in range(a)) % q for c in range(p.d)])
    return out


def xg_vector(p: RingParams, x2: list) -> list:
    """(x2^T · G_{r2 n}) を長さ r2 n α の行ベクトルとして返す：要素 kα+a は δ^a · x2[k]。"""
    R = ring_of(p)
    return [R.scal(pow(p.delta, a, p.q), x) for x in x2 for a in range(p.alpha)]


def _enc_list(R: Ring, v: list) -> list:
    return [R.enc(a) for a in v]


def _dot(R: Ring, ea: list, eb: list):
    return R.dec(sum(map(operator.mul, ea, eb)))


def _enc_A(p: RingParams, stmt: Statement, name: str) -> list:
    """A1/A2 の各行の enc をステートメントにキャッシュする（公開値なので共有してよい）。"""
    key = "enc_" + name
    if key not in stmt.cache:
        R = ring_of(p)
        stmt.cache[key] = [_enc_list(R, row) for row in getattr(stmt, name)]
    return stmt.cache[key]


def mat_blocks(p: RingParams, eA: list, s: list, nblocks: int) -> list:
    """(I_{nblocks} ⊗ A)·s。eA は enc 済みの A の行。"""
    R = ring_of(p)
    es = _enc_list(R, s)
    w = len(eA[0])
    return [_dot(R, row, es[b * w:(b + 1) * w]) for b in range(nblocks) for row in eA]


def tensor_eval(p: RingParams, f: list, x0: list, x1: list, x2: list):
    """v0 = (I_{r0} ⊗ x1^T)(I_{r0 r1} ⊗ x2^T) f と u = x0^T v0 を返す。"""
    R = ring_of(p)
    w2 = p.r2 * p.n
    ex2 = _enc_list(R, x2)
    ef = _enc_list(R, f)
    inner = [_dot(R, ex2, ef[b * w2:(b + 1) * w2]) for b in range(p.r0 * p.r1)]
    ex1 = _enc_list(R, x1)
    v0 = [_dot(R, ex1, _enc_list(R, inner[i * p.r1:(i + 1) * p.r1])) for i in range(p.r0)]
    return v0, R.dot(x0, v0)


def eval_vectors(p: RingParams, z: list):
    R = ring_of(p)
    w2 = p.r2 * p.n
    x2 = [R.pow(z, i) for i in range(w2)]
    zb = R.pow(z, w2)
    x1 = [R.pow(zb, i) for i in range(p.r1)]
    zc = R.pow(z, w2 * p.r1)
    x0 = [R.pow(zc, i) for i in range(p.r0)]
    return x0, x1, x2


def commit(p: RingParams, stmt_A1, stmt_A2, f: list):
    """Eq.(18)：s2 = G^{-1}(f), s1 = G^{-1}((I ⊗ A2) s2), t = (I ⊗ A1) s1。f はゼロ詰め済み（長さ capacity）。"""
    p.require_capacity()
    # 長さが違うと mat_blocks が先頭 r0 r1 ブロックだけを使い、余りを黙って捨てる（または不足する）ので先に止める
    if len(f) != p.capacity:
        raise ValueError(f"commit: f の長さ {len(f)} が容量 {p.capacity} と一致しない（ゼロ詰め済みの f を渡す）")
    R = ring_of(p)
    eA1 = [_enc_list(R, r) for r in stmt_A1]
    eA2 = [_enc_list(R, r) for r in stmt_A2]
    s2 = gadget_inverse(p, f)
    w = mat_blocks(p, eA2, s2, p.r0 * p.r1)
    s1 = gadget_inverse(p, w)
    t = mat_blocks(p, eA1, s1, p.r0)
    return t, s1, s2, eA1, eA2


def make_instance(p: RingParams, rng, f: list | None = None, z: list | None = None):
    """公開行列・多項式・評価点を乱数で作り、(Statement, Witness) を返す。

    f を渡す場合は長さ L（ゼロ詰め前）。末尾に capacity - L 個の 0 を足してからコミットする。
    """
    # 大きな乱数生成の前に検査する（容量不足の設定で A1, A2 を作り始めない）
    p.require_capacity()
    if f is not None and len(f) != p.L:
        raise ValueError(f"make_instance: 明示された f の長さ {len(f)} が L = {p.L} と一致しない")
    q, d = p.q, p.d
    rnd = lambda: [rng.randrange(q) for _ in range(d)]  # noqa: E731
    na = p.n * p.alpha
    A1 = [[rnd() for _ in range(p.r1 * na)] for _ in range(p.n)]
    A2 = [[rnd() for _ in range(p.r2 * na)] for _ in range(p.n)]
    if f is None:
        f = [rnd() for _ in range(p.L)]
    f = [list(x) for x in f] + [[0] * d for _ in range(p.capacity - len(f))]
    if z is None:
        z = rnd()
    t, s1, s2, eA1, eA2 = commit(p, A1, A2, f)
    x0, x1, x2 = eval_vectors(p, z)
    _, u = tensor_eval(p, f, x0, x1, x2)
    stmt = Statement(A1=A1, A2=A2, t=t, z=z, x0=x0, x1=x1, x2=x2, u=u)
    stmt.cache["enc_A1"], stmt.cache["enc_A2"] = eA1, eA2
    return stmt, Witness(s1=s1, s2=s2, f=f)


# ---- 検証者の乱数 ----
def sample_challenge(p: RingParams, rng) -> list:
    """C = {c ∈ R_q : ‖c‖ ≤ κ} から一様に。"""
    k, q = p.kappa, p.q
    return [rng.randint(-k, k) % q for _ in range(p.d)]


def sample_P(p: RingParams, rng) -> bytes:
    W = p.r2 * p.n * p.alpha * p.d
    return rng.randbytes(p.lam * W).translate(_CHI_TABLE)


def sample_B(p: RingParams, rng) -> list:
    return [[rng.randrange(p.q) for _ in range(p.lam)] for _ in range(p.l)]


def bp_rows(p: RingParams, B: list, P: bytes) -> list:
    """B·P の各行 n⃗_i ∈ Z_q^{r2 n α d}。P は「値+1」で持っているので Σ_t B[i][t] を最後に引く。"""
    W = len(P) // p.lam
    rows = [P[t * W:(t + 1) * W] for t in range(p.lam)]
    out = []
    for bi in B:
        acc = [0] * W
        for b, row in zip(bi, rows):
            if b:
                acc = [a + b * c for a, c in zip(acc, row)]
        sb = sum(bi)
        out.append([(a - sb) % p.q for a in acc])
    return out


def n_ring_enc(p: RingParams, nrow: list) -> list:
    """n⃗_i を R_q^{r2 n α} の元 n_i と見て、σ_{-1}(n_i) の各成分を enc したもの。"""
    R, d = ring_of(p), p.d
    return [R.enc(R.sigma_inv(nrow[w * d:(w + 1) * d])) for w in range(len(nrow) // d)]


# ---- 証明者 ----
class Prover:
    """正直な証明者。1 セッションごとに msg0 → msg1 → … → msg4 の順に呼ぶ。"""

    def __init__(self, p: RingParams, stmt: Statement, wit: Witness):
        self.p, self.stmt, self.R = p, stmt, ring_of(p)
        R = self.R
        self.es1 = _enc_list(R, wit.s1)
        self.es2 = _enc_list(R, wit.s2)
        self.f = gadget_apply(p, wit.s2)  # f = G s2
        self.exg = _enc_list(R, xg_vector(p, stmt.x2))

    def msg0(self):
        v0, _ = tensor_eval(self.p, self.f, self.stmt.x0, self.stmt.x1, self.stmt.x2)
        return v0

    def msg1(self, c1):
        p, R = self.p, self.R
        ec1 = _enc_list(R, c1)
        b1 = p.r1 * p.n * p.alpha
        be = p.r1 * p.r2 * p.n * p.alpha
        y1 = [_dot(R, ec1, self.es1[w::b1]) for w in range(b1)]
        e = [_dot(R, ec1, self.es2[w::be]) for w in range(be)]
        self.e = e
        self.ee = _enc_list(R, e)
        b2 = p.r2 * p.n * p.alpha
        v1 = [_dot(R, self.exg, self.ee[j * b2:(j + 1) * b2]) for j in range(p.r1)]
        return y1, v1

    def msg2(self, P: bytes):
        p, R = self.p, self.R
        self.P = P
        W = len(P) // p.lam
        out = []
        for j in range(p.r1):
            # e⃗_j の係数（中心化した整数）。e は短いので整数のまま内積を取ってから mod q
            ec = [R.center(x) for a in self.e[j * W // p.d:(j + 1) * W // p.d] for x in a]
            se = sum(ec)
            for t in range(p.lam):
                out.append((sum(map(operator.mul, P[t * W:(t + 1) * W], ec)) - se) % p.q)
        return out

    def msg3(self, B):
        p, R = self.p, self.R
        b2 = p.r2 * p.n * p.alpha
        ns = [n_ring_enc(p, row) for row in bp_rows(p, B, self.P)]
        gamma = []
        for j in range(p.r1):
            ej = self.ee[j * b2:(j + 1) * b2]
            for i in range(p.l):
                gamma.append(_dot(R, ns[i], ej))
        return gamma

    def msg4(self, c2):
        p, R = self.p, self.R
        b2 = p.r2 * p.n * p.alpha
        ec2 = _enc_list(R, c2)
        return [_dot(R, ec2, self.ee[w::b2]) for w in range(b2)]


def run_session(p: RingParams, stmt: Statement, prover: Prover, rng, fixed: Transcript | None = None) -> Transcript:
    """1 セッションを最初から実行する。チャレンジは検証者の rng から（fixed があればその値を再利用）。"""
    v0 = prover.msg0()
    c1 = fixed.c1 if fixed else [sample_challenge(p, rng) for _ in range(p.r0)]
    y1, v1 = prover.msg1(c1)
    P = fixed.P if fixed else sample_P(p, rng)
    pv = prover.msg2(P)
    B = fixed.B if fixed else sample_B(p, rng)
    gamma = prover.msg3(B)
    c2 = fixed.c2 if fixed else [sample_challenge(p, rng) for _ in range(p.r1)]
    y2 = prover.msg4(c2)
    return Transcript(v0=v0, c1=[list(c) for c in c1], y1=y1, v1=v1, P=P, p=pv, B=[list(b) for b in B],
                      gamma=gamma, c2=[list(c) for c in c2], y2=y2)


# ---- 検証者 ----
def _format_errors(p: RingParams, tr: Transcript) -> list[str]:
    q, d = p.q, p.d
    R = ring_of(p)
    dm = p.dims()
    errs = []

    def ring_vec(name, v, n):
        if not isinstance(v, list) or len(v) != n:
            errs.append(f"format_{name}_len")
            return
        for a in v:
            if not isinstance(a, list) or len(a) != d or not all(isinstance(x, int) and 0 <= x < q for x in a):
                errs.append(f"format_{name}_elem")
                return

    ring_vec("v0", tr.v0, dm["v0"])
    ring_vec("c1", tr.c1, p.r0)
    ring_vec("y1", tr.y1, dm["y1"])
    ring_vec("v1", tr.v1, dm["v1"])
    ring_vec("gamma", tr.gamma, dm["gamma"])
    ring_vec("c2", tr.c2, p.r1)
    ring_vec("y2", tr.y2, dm["y2"])
    if not errs:
        if any(R.norm(c) > p.kappa for c in tr.c1 + tr.c2):
            errs.append("challenge_not_in_C")
    lamW = p.lam * p.r2 * p.n * p.alpha * d
    if not isinstance(tr.P, (bytes, bytearray)) or len(tr.P) != lamW or tr.P.translate(None, b"\x00\x01\x02"):
        errs.append("format_P")
    if not isinstance(tr.p, list) or len(tr.p) != dm["p"] or not all(isinstance(x, int) and 0 <= x < q for x in tr.p):
        errs.append("format_p")
    if (not isinstance(tr.B, list) or len(tr.B) != p.l
            or not all(isinstance(b, list) and len(b) == p.lam and all(isinstance(x, int) and 0 <= x < q for x in b)
                       for b in tr.B)):
        errs.append("format_B")
    return errs


def verify(p: RingParams, stmt: Statement, tr: Transcript):
    """Fig. 7 の検証者の最終判定。公開情報（stmt, tr）だけを使う。(受理か, 不成立の検査名リスト) を返す。"""
    errs = _format_errors(p, tr)
    if errs:
        return False, errs
    R, q = ring_of(p), p.q
    n, a, lam = p.n, p.alpha, p.lam
    fail = []
    # 1. x0^T v0 = u
    if R.dot(stmt.x0, tr.v0) != stmt.u:
        fail.append("eval_v0")
    # 2. x1^T v1 = c1^T v0
    if R.dot(stmt.x1, tr.v1) != R.dot(tr.c1, tr.v0):
        fail.append("fold_v1")
    # 3. x2^T G_{r2n} y2 = c2^T v1
    ey2 = _enc_list(R, tr.y2)
    if _dot(R, _enc_list(R, xg_vector(p, stmt.x2)), ey2) != R.dot(tr.c2, tr.v1):
        fail.append("eval_y2")
    # 4. γ̃_{i,j} = ⟨b⃗_i, p⃗_j⟩
    for j in range(p.r1):
        pj = tr.p[j * lam:(j + 1) * lam]
        for i in range(p.l):
            if tr.gamma[j * p.l + i][0] != sum(map(operator.mul, tr.B[i], pj)) % q:
                fail.append("gamma_const")
                break
        else:
            continue
        break
    # 5. A1 y1 = (c1^T ⊗ I_n) t
    ey1 = _enc_list(R, tr.y1)
    lhs = [_dot(R, row, ey1) for row in _enc_A(p, stmt, "A1")]
    rhs = [R.dot(tr.c1, stmt.t[k::n]) for k in range(n)]
    if lhs != rhs:
        fail.append("A1")
    # 6. A2 y2 = (c2^T ⊗ I_n) G_{r1 n} y1
    gy1 = gadget_apply(p, tr.y1)
    lhs = [_dot(R, row, ey2) for row in _enc_A(p, stmt, "A2")]
    rhs = [R.dot(tr.c2, gy1[k::n]) for k in range(n)]
    if lhs != rhs:
        fail.append("A2")
    # 7. N y2 = (c2^T ⊗ I_l) γ
    ns = [n_ring_enc(p, row) for row in bp_rows(p, tr.B, tr.P)]
    lhs = [_dot(R, ni, ey2) for ni in ns]
    rhs = [R.dot(tr.c2, tr.gamma[i::p.l]) for i in range(p.l)]
    if lhs != rhs:
        fail.append("N")
    # 8. ノルム
    if R.norm_vec(tr.y1) > p.beta1:
        fail.append("norm_y1")
    if max(abs(R.center(x)) for x in tr.p) > p.beta_p:
        fail.append("norm_p")
    if R.norm_vec(tr.y2) > p.beta2:
        fail.append("norm_y2")
    return not fail, fail
