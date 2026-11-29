"""R_q = Z_q[X]/(X^d + 1) の演算（Appendix A の環）。標準ライブラリのみ。

元は長さ d の係数リスト [a_0, ..., a_{d-1}]（各 a_i は 0 ≤ a_i < q）で表す。

積は「Kronecker 置換」で計算する。多項式 a(X) の X に 2^K を代入して 1 つの大きな整数にし、
Python の多倍長整数の積（C 実装の Karatsuba）を 1 回呼ぶ。そのあと K ビットずつ切り出せば、
通常の積の係数がそのまま得られる。純 Python の二重ループ（d^2 回の乗算）より桁違いに速い。
K は「d·(q-1)^2 を 2^20 個まで足しても溢れない」幅に取るので、内積の途中では剰余を取らずに整数のまま足し込める。
"""

from __future__ import annotations


class Ring:
    def __init__(self, q: int, d: int):
        if d < 1 or d & (d - 1):
            raise ValueError("d は 2 のべき")
        self.q = q
        self.d = d
        # 1 係数あたりのビット幅（8 の倍数にしてバイト単位で切り出せるようにする）
        bits = 2 * (q - 1).bit_length() + d.bit_length() + 20
        self.kbytes = (bits + 7) // 8
        self._zero = [0] * d

    # ---- 基本 ----
    def zero(self) -> list[int]:
        return [0] * self.d

    def const(self, c: int) -> list[int]:
        return [c % self.q] + [0] * (self.d - 1)

    def add(self, a, b):
        q = self.q
        return [(x + y) % q for x, y in zip(a, b)]

    def sub(self, a, b):
        q = self.q
        return [(x - y) % q for x, y in zip(a, b)]

    def neg(self, a):
        q = self.q
        return [(-x) % q for x in a]

    def scal(self, c: int, a):
        """Z_q のスカラー倍。"""
        q = self.q
        return [c * x % q for x in a]

    def center(self, x: int) -> int:
        """(-q/2, q/2] の代表元。"""
        x %= self.q
        return x - self.q if x > self.q // 2 else x

    def norm(self, a) -> int:
        """無限大ノルム ‖a‖ = max |a_i|（中心化した代表元で測る）。"""
        return max((abs(self.center(x)) for x in a), default=0)

    def norm_vec(self, v) -> int:
        return max((self.norm(a) for a in v), default=0)

    # ---- Kronecker 置換 ----
    def enc(self, a) -> int:
        """係数リストを 1 つの整数に詰める（係数は 0 ≤ a_i < q を仮定）。"""
        kb = self.kbytes
        return int.from_bytes(b"".join(x.to_bytes(kb, "little") for x in a), "little")

    def dec(self, acc: int) -> list[int]:
        """積（または積の和）の整数から、X^d = -1 で折り返して mod q した係数を取り出す。"""
        kb, d, q = self.kbytes, self.d, self.q
        raw = acc.to_bytes(2 * d * kb, "little")
        c = [int.from_bytes(raw[i * kb:(i + 1) * kb], "little") for i in range(2 * d)]
        return [(c[i] - c[i + d]) % q for i in range(d)]

    def mul(self, a, b):
        return self.dec(self.enc(a) * self.enc(b))

    def dot(self, xs, ys):
        """Σ xs[i]·ys[i]。"""
        enc = self.enc
        return self.dec(sum(enc(a) * enc(b) for a, b in zip(xs, ys)))

    def dot_enc(self, exs, eys):
        """あらかじめ enc 済みの列どうしの内積（enc 済みを使い回して高速化する）。"""
        acc = 0
        for a, b in zip(exs, eys):
            acc += a * b
        return self.dec(acc)

    def pow(self, a, k: int):
        r = self.const(1)
        base = a
        while k:
            if k & 1:
                r = self.mul(r, base)
            base = self.mul(base, base)
            k >>= 1
        return r

    # ---- Appendix A で使う写像 ----
    def sigma_inv(self, a):
        """σ_{-1}: X ↦ X^{-1}。X^{-i} = -X^{d-i}（0<i<d）なので係数を反転して符号を変える。"""
        q, d = self.q, self.d
        out = [0] * d
        out[0] = a[0] % q
        for i in range(1, d):
            out[d - i] = (-a[i]) % q
        return out

    def rot(self, a) -> list[list[int]]:
        """a 倍写像の d×d 行列（列 k が a·X^k の係数）。行優先で返す。"""
        q, d = self.q, self.d
        cols = []
        cur = [x % q for x in a]
        for _ in range(d):
            cols.append(cur)
            # cur·X：右に 1 つずらし、あふれた最高次は -1 倍で定数項へ
            cur = [(-cur[-1]) % q] + cur[:-1]
        return [[cols[k][i] for k in range(d)] for i in range(d)]

    def inv(self, a):
        """a の逆元。可逆でなければ None。rot(a)·x = e_0 を F_q 上の掃き出しで解く。"""
        q, d = self.q, self.d
        M = [row + [1 if i == 0 else 0] for i, row in enumerate(self.rot(a))]
        for c in range(d):
            piv = next((r for r in range(c, d) if M[r][c]), None)
            if piv is None:
                return None  # 特異：零因子
            M[c], M[piv] = M[piv], M[c]
            iv = pow(M[c][c], -1, q)
            M[c] = [x * iv % q for x in M[c]]
            for r in range(d):
                if r != c and M[r][c]:
                    f = M[r][c]
                    M[r] = [(x - f * y) % q for x, y in zip(M[r], M[c])]
        return [M[i][d] for i in range(d)]
