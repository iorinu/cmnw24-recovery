"""環方式の A2 kernel を使う binding 攻撃の構成（研究用）。

このモジュールは、公開行列 `A2` の短い kernel vector `y` から、同じ `t` に対する
2 つの有効 opening を作る。`A2 y = 0`、`G y != 0`、`||y||∞ <= β2` を満たす `y` が
得られれば、`s1 = 0`、`s2` の先頭ブロックだけ `y` とする opening と、`s2 = 0` の
opening がどちらも Eq.(18) を満たす。これは opening レベルの反例であり、環方式の
SIS 抽出器や full binding gate を実装したものではない。
"""

from __future__ import annotations

from dataclasses import dataclass

from . import scheme
from .binding import Opening, judge_openings, ring_open_check
from .params import RingParams
from .ring import Ring


@dataclass(frozen=True)
class KernelLattice:
    """A2 の部分集合に対する q-ary kernel 格子。"""

    params: RingParams
    subset: tuple[int, ...]
    basis: tuple[tuple[int, ...], ...]
    col_order: tuple[int, ...]
    pivot_cols: tuple[int, ...]
    free_cols: tuple[int, ...]

    @property
    def dimension(self) -> int:
        return len(self.subset) * self.params.d

    @property
    def q_row_count(self) -> int:
        return len(self.pivot_cols) * self.params.d

    @property
    def free_dimension(self) -> int:
        return len(self.free_cols) * self.params.d


def _unit_rref(p: RingParams, M):
    """A2 の部分行列を環上で RREF 化し、unit pivot だけを採用する。

    pivot に非零だが非単元な元しかない列は使わない。その場合、未使用行に非零が残り
    `residual=True` になる。bounded-rank fallback は未実装なので、呼び出し側は
    この状態を成功として扱わない。
    """
    R = Ring(p.q, p.d)
    rows = [[list(x) for x in row] for row in M]
    used = [False] * len(rows)
    pivot_cols: list[int] = []
    pivot_rows: list[int] = []
    for col in range(len(rows[0])):
        piv = None
        inv = None
        for i, row in enumerate(rows):
            if used[i] or not any(row[col]):
                continue
            inv = R.inv(row[col])
            if inv is not None:
                piv = i
                break
        if piv is None:
            continue
        used[piv] = True
        rows[piv] = [R.mul(inv, x) for x in rows[piv]]
        for i, row in enumerate(rows):
            if i == piv or not any(row[col]):
                continue
            f = row[col]
            rows[i] = [R.sub(x, R.mul(f, y)) for x, y in zip(row, rows[piv])]
        pivot_cols.append(col)
        pivot_rows.append(piv)
    residual = any(any(x) for i, row in enumerate(rows) if not used[i] for x in row)
    free_cols = [c for c in range(len(rows[0])) if c not in set(pivot_cols)]
    return pivot_cols, pivot_rows, free_cols, residual, rows


def _x_powers(p: RingParams):
    R = Ring(p.q, p.d)
    x = [0, 1] + [0] * (p.d - 2)
    out = [R.const(1)]
    for _ in range(1, p.d):
        out.append(R.mul(out[-1], x))
    return out


def a2_kernel_lattice(p: RingParams, A2, subset) -> KernelLattice:
    """A2 の `subset` 列だけを使った q-ary kernel 格子を作る。

    列は「unit pivot のスカラー座標 -> 自由変数のスカラー座標」の順に並べる。
    行は `q e_i` を先、自由変数行を後に置く。この並びは flatter が lower-triangular
    入力として認識するためのもので、格子の幾何は変えない。
    """
    total = p.r2 * p.n * p.alpha
    subset = tuple(int(j) for j in subset)
    if len(subset) != len(set(subset)):
        raise ValueError("subset に重複した列がある")
    if any(j < 0 or j >= total for j in subset):
        raise ValueError(f"subset の列番号は 0..{total - 1} の範囲")
    if len(subset) <= p.n:
        raise ValueError("subset の列数は A2 の行数より大きくする（自由変数が必要）")
    Ms = [[row[j] for j in subset] for row in A2]
    pivot_cols, pivot_rows, free_cols, residual, rows = _unit_rref(p, Ms)
    if residual:
        raise ValueError("unit pivot で消去できない残差がある（bounded-rank fallback 未実装）")
    xpow = _x_powers(p)
    R = Ring(p.q, p.d)
    free_basis: list[dict[int, int]] = []
    for g in free_cols:
        for c in range(p.d):
            vec: dict[int, int] = {g * p.d + c: 1}
            for pc, pr in zip(pivot_cols, pivot_rows):
                val = R.neg(R.mul(rows[pr][g], xpow[c]))
                for i, x in enumerate(val):
                    if x:
                        vec[pc * p.d + i] = x % p.q
            free_basis.append(vec)
    qrows = [{pc * p.d + c: p.q} for pc in pivot_cols for c in range(p.d)]
    basis_dicts = qrows + free_basis
    col_order = [pc * p.d + c for pc in pivot_cols for c in range(p.d)]
    col_order += [g * p.d + c for g in free_cols for c in range(p.d)]
    basis = tuple(tuple(vec.get(j, 0) for j in col_order) for vec in basis_dicts)
    return KernelLattice(p, subset, basis, tuple(col_order), tuple(pivot_cols), tuple(free_cols))


def row_to_full_vector(lattice: KernelLattice, row) -> list[list[int]]:
    """格子の行（col_order 順）を、元の A2 列座標の全長ベクトルに戻す。"""
    p = lattice.params
    if len(row) != lattice.dimension:
        raise ValueError(f"行の長さ {len(row)} が格子次元 {lattice.dimension} と一致しない")
    local = [0] * lattice.dimension
    for pos, value in zip(lattice.col_order, row):
        local[pos] = int(value) % p.q
    full = [[0] * p.d for _ in range(p.r2 * p.n * p.alpha)]
    for pos, j in enumerate(lattice.subset):
        full[j] = local[pos * p.d:(pos + 1) * p.d]
    return full


def check_kernel_vector(p: RingParams, A2, y, subset=None) -> dict:
    """A2 y=0、G y≠0、ノルム上限を確認する。`subset` 指定時は y を部分ベクトルとして扱う。"""
    R = Ring(p.q, p.d)
    total = p.r2 * p.n * p.alpha
    if subset is None:
        if len(y) != total:
            raise ValueError(f"y の長さ {len(y)} が A2 の列数 {total} と一致しない")
        full = [[int(x) % p.q for x in a] for a in y]
    else:
        subset = tuple(int(j) for j in subset)
        if len(subset) != len(y):
            raise ValueError("subset と y の長さが一致しない")
        if len(subset) != len(set(subset)) or any(j < 0 or j >= total for j in subset):
            raise ValueError("subset が不正")
        full = [[0] * p.d for _ in range(total)]
        for pos, j in enumerate(subset):
            full[j] = [int(x) % p.q for x in y[pos]]
    out = [R.dot(row, full) for row in A2]
    gy = scheme.gadget_apply(p, full)
    return {
        "A2_zero": not any(any(x) for x in out),
        "G_nonzero": any(any(x) for x in gy),
        "norm": R.norm_vec(full),
        "beta2": p.beta2,
        "within_beta2": R.norm_vec(full) <= p.beta2,
    }


def openings_from_a2_kernel(p: RingParams, A1, A2, y, subset=None) -> tuple[Opening, Opening]:
    """短い A2 kernel vector から、同じ t=0 に対する 2 つの opening を作る。

    opening 0 はすべてゼロ、opening 1 は `s2` の先頭 r2 n α ブロックだけ `y` とし、
    `s1=0`、`f=G y` とする。A2 y=0 なので `(I⊗A2)s2=0=G s1` が成り立つ。
    """
    check = check_kernel_vector(p, A2, y, subset)
    if not check["A2_zero"]:
        raise ValueError("y は A2 の kernel vector ではない")
    if not check["G_nonzero"]:
        raise ValueError("G y がゼロなので f が変化しない")
    if not check["within_beta2"]:
        raise ValueError(f"||y||∞={check['norm']} が β2={p.beta2} を超える")
    total = p.r2 * p.n * p.alpha
    if subset is None:
        if len(y) != total:
            raise ValueError(f"y の長さ {len(y)} が A2 の列数 {total} と一致しない")
        y_full = [[int(x) % p.q for x in a] for a in y]
    else:
        subset = tuple(int(j) for j in subset)
        if len(subset) != len(y):
            raise ValueError("subset と y の長さが一致しない")
        y_full = [[0] * p.d for _ in range(total)]
        for pos, j in enumerate(subset):
            y_full[j] = [int(x) % p.q for x in y[pos]]
    s2 = [[0] * p.d for _ in range(p.capacity * p.alpha)]
    for i, a in enumerate(y_full):
        s2[i] = list(a)
    s1 = [[0] * p.d for _ in range(p.r0 * p.r1 * p.n * p.alpha)]
    f = scheme.gadget_apply(p, s2)
    f0 = [[0] * p.d for _ in range(p.capacity)]
    s20 = [[0] * p.d for _ in range(p.capacity * p.alpha)]
    s10 = [[0] * p.d for _ in range(p.r0 * p.r1 * p.n * p.alpha)]
    t = [[0] * p.d for _ in range(p.r0 * p.n)]
    return Opening.of(f0, s10, s20), Opening.of(f, s1, s2)


def attack_from_a2_kernel(p: RingParams, A1, A2, y, subset=None) -> dict:
    """opening を作り、`ring_open_check` と `judge_openings` の結果を返す。"""
    op0, op1 = openings_from_a2_kernel(p, A1, A2, y, subset)
    t = [[0] * p.d for _ in range(p.r0 * p.n)]
    check = check_kernel_vector(p, A2, y, subset)
    return {
        "kernel": check,
        "open_check": [ring_open_check(p, A1, A2, t, op.f, op.s1, op.s2) for op in (op0, op1)],
        "judge": judge_openings(p, A1, A2, t, op0, op1),
    }
