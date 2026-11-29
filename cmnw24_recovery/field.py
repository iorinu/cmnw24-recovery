"""有限体 F_q（q は素数）上の算術と線形代数。標準ライブラリのみで実装する。

大きな密行列を作らずに済むよう、行を 1 本ずつ追加していく「逐次掃き出し」を中心にしている。
"""

from __future__ import annotations

# 決定的 Miller–Rabin の底。n < 3.3·10^24 ならこの底で素数判定が厳密になる。
_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def is_prime(n: int) -> bool:
    """n が素数かを判定する（n < 3.3·10^24 で厳密）。"""
    if n < 2:
        return False
    for p in _MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def prev_prime(n: int) -> int:
    """n 未満で最大の素数を返す。"""
    k = n - 1
    while not is_prime(k):
        k -= 1
    return k


class IncrementalEchelon:
    """行を 1 本ずつ追加しながら F_q 上の階段形を保つクラス。

    各行は「左側 ncols 列（係数行列）」と「右側（右辺ベクトル、任意長）」を持つ。
    ランクは左側だけで数える。追加のたびにランクが上がったかを返すので、
    「何件目のトランスクリプトでフルランクに達したか」を余計な計算なしに記録できる。

    基底行は先頭非零（ピボット）が 1 に正規化され、ピボットより左はすべて 0。
    新しい行は左から走査し、ピボット列に非零があればその基底行で消去する。
    消去はピボット列より右の部分だけを触るので計算量を抑えられる。
    """

    def __init__(self, ncols: int, q: int):
        self.ncols = ncols
        self.q = q
        self.pivot_row: dict[int, list[int]] = {}  # ピボット列 → 基底行（右辺込み）
        self.inconsistent = False  # 左側が 0 なのに右辺が非零の行が来たか

    @property
    def rank(self) -> int:
        return len(self.pivot_row)

    def add(self, row: list[int]) -> bool:
        """行を追加する。ランクが 1 上がったら True。"""
        q = self.q
        row = [x % q for x in row]
        c = 0
        n = self.ncols
        while c < n:
            if row[c] == 0:
                c += 1
                continue
            base = self.pivot_row.get(c)
            if base is None:
                # 新しいピボット：先頭を 1 に正規化して登録
                inv = pow(row[c], -1, q)
                self.pivot_row[c] = [0] * c + [x * inv % q for x in row[c:]]
                return True
            f = row[c]
            # ピボット列 c より右だけ更新（左はどちらも 0）
            row[c:] = [(a - f * b) % q for a, b in zip(row[c:], base[c:])]
            c += 1
        if any(row[n:]):
            self.inconsistent = True
        return False

    def solve(self) -> list[list[int]] | None:
        """フルランクなら、右辺を列ごとに並べた解 X（ncols 行）を返す。

        各基底行 b_c は「x_c + Σ_{c'>c} b_c[c']·x_{c'} = rhs_c」を表すので、
        右の列から順に後退代入する。
        """
        if self.rank < self.ncols:
            return None
        q, n = self.q, self.ncols
        width = len(next(iter(self.pivot_row.values()))) - n
        x: list[list[int]] = [None] * n  # type: ignore[list-item]
        for c in range(n - 1, -1, -1):
            b = self.pivot_row[c]
            acc = b[n:]
            for c2 in range(c + 1, n):
                coef = b[c2]
                if coef:
                    xc2 = x[c2]
                    acc = [(a - coef * v) for a, v in zip(acc, xc2)]
            x[c] = [a % q for a in acc] if width else []
        return x

    def null_space_basis(self) -> list[list[int]]:
        """左側の係数行列の核（右零空間）の基底を返す。小規模用。"""
        q, n = self.q, self.ncols
        # まず既約階段形（RREF）にする：各ピボット列を他の基底行から消す
        piv = sorted(self.pivot_row)
        rows = {c: self.pivot_row[c][:n] for c in piv}
        for c in reversed(piv):
            for c0 in piv:
                if c0 < c and rows[c0][c]:
                    f = rows[c0][c]
                    rows[c0] = [(a - f * b) % q for a, b in zip(rows[c0], rows[c])]
        free = [c for c in range(n) if c not in rows]
        basis = []
        for fc in free:
            v = [0] * n
            v[fc] = 1
            for c in piv:
                v[c] = (-rows[c][fc]) % q
            basis.append(v)
        return basis


def rank_mod(rows: list[list[int]], q: int) -> int:
    """行の並びの F_q 上のランク。"""
    if not rows:
        return 0
    e = IncrementalEchelon(len(rows[0]), q)
    for r in rows:
        e.add(r)
    return e.rank
