"""CuPy 経由の厳密な CUDA 有限体演算。通常の CPU API とは独立している。"""

from __future__ import annotations

import importlib
import os
import tempfile
from pathlib import Path


_MUL_KERNEL = r"""
extern "C" __global__ void mul_mod(const unsigned long long* a,
                                    const unsigned long long* b,
                                    unsigned long long* out,
                                    const unsigned long long q,
                                    const int kbits,
                                    const unsigned long long c,
                                    const unsigned long long n) {
    unsigned long long i = (unsigned long long)blockDim.x * blockIdx.x + threadIdx.x;
    if (i >= n) return;
    unsigned long long x = a[i], y = b[i], r = 0;
    if (c != 0) {
        unsigned long long lo = x * y;
        unsigned long long hi = __umul64hi(x, y);
        unsigned long long low = kbits == 64 ? lo : lo & ((1ULL << kbits) - 1ULL);
        unsigned long long high = kbits == 64 ? hi : (hi << (64 - kbits)) | (lo >> kbits);
        unsigned long long folded_lo = high * c;
        unsigned long long folded_hi = __umul64hi(high, c);
        unsigned long long sum = low + folded_lo;
        unsigned long long carry = sum < low;
        unsigned long long top = folded_hi + carry;
        unsigned long long extra = top * (c << (64 - kbits));
        unsigned long long reduced = sum + extra;
        unsigned long long overflow = reduced < sum;
        unsigned long long low2 = kbits == 64 ? reduced : reduced & ((1ULL << kbits) - 1ULL);
        unsigned long long high2 = kbits == 64 ? overflow : (reduced >> kbits) + (overflow << (64 - kbits));
        reduced = low2 + high2 * c;
        if (reduced >= q) reduced -= q;
        out[i] = reduced;
        return;
    }
    // 対応外の法は overflow-free な二進 double-and-add にフォールバックする。
    while (y != 0) {
        if (y & 1ULL) r = (r >= q - x) ? r - (q - x) : r + x;
        y >>= 1;
        if (y != 0) x = (x >= q - x) ? x - (q - x) : x + x;
    }
    out[i] = r;
}

__device__ __forceinline__ unsigned long long add_mod(unsigned long long a,
                                                       unsigned long long b,
                                                       unsigned long long q) {
    return a >= q - b ? a - (q - b) : a + b;
}
__device__ __forceinline__ unsigned long long sub_mod(unsigned long long a,
                                                       unsigned long long b,
                                                       unsigned long long q) {
    return a >= b ? a - b : q - (b - a);
}
__device__ __forceinline__ unsigned long long mul_mod_exact(unsigned long long a,
                                                             unsigned long long b,
                                                             unsigned long long q,
                                                              int kbits,
                                                             unsigned long long c) {
    if (c != 0) {
        unsigned long long lo = a * b;
        unsigned long long hi = __umul64hi(a, b);
        unsigned long long low = kbits == 64 ? lo : lo & ((1ULL << kbits) - 1ULL);
        unsigned long long high = kbits == 64 ? hi : (hi << (64 - kbits)) | (lo >> kbits);
        unsigned long long folded_lo = high * c;
        unsigned long long folded_hi = __umul64hi(high, c);
        unsigned long long sum = low + folded_lo;
        unsigned long long top = folded_hi + (sum < low);
        unsigned long long reduced = sum + top * (c << (64 - kbits));
        unsigned long long overflow = reduced < sum;
        unsigned long long low2 = kbits == 64 ? reduced : reduced & ((1ULL << kbits) - 1ULL);
        unsigned long long high2 = kbits == 64 ? overflow : (reduced >> kbits) + (overflow << (64 - kbits));
        reduced = low2 + high2 * c;
        if (reduced >= q) reduced -= q;
        return reduced;
    }
    unsigned long long r = 0;
    while (b != 0) {
        if (b & 1ULL) r = add_mod(r, a, q);
        b >>= 1;
        if (b != 0) a = add_mod(a, a, q);
    }
    return r;
}
extern "C" __global__ void dot_negacyclic(const unsigned long long* xs,
                                          const unsigned long long* ys,
                                          unsigned long long* out,
                                          const unsigned long long q,
                                          const int kbits,
                                          const unsigned long long c,
                                          const int d,
                                          const unsigned long long count) {
    int coeff = blockIdx.x * blockDim.x + threadIdx.x;
    if (coeff >= d) return;
    unsigned long long acc = 0;
    for (unsigned long long n = 0; n < count; ++n) {
        for (int i = 0; i < d; ++i) {
            for (int j = 0; j < d; ++j) {
                int degree = i + j;
                if (degree % d != coeff) continue;
                unsigned long long x = xs[n * d + i];
                unsigned long long y = ys[n * d + j];
                unsigned long long term = mul_mod_exact(x, y, q, kbits, c);
                acc = degree >= d ? sub_mod(acc, term, q) : add_mod(acc, term, q);
            }
        }
    }
    out[coeff] = acc;
}
"""


class CudaBackend:
    """uint64 入力を別個の GPU 配列で扱う CUDA バックエンド。

    Table 4 の q60/q64 では 2^k-c の折り畳みで積を厳密に還元する。
    対応する形でない法では overflow-free な double-and-add に戻す。
    """

    def __init__(self, q: int):
        if not 2 <= q < 2**64:
            raise ValueError("CUDA uint64 backend は 2 <= q < 2^64 の法に対応")
        # CuPy/NVRTC のコンパイル生成物もリポジトリ内に限定する。
        cache = Path(__file__).resolve().parent.parent / '.cuda-cache'
        cache.mkdir(exist_ok=True)
        os.environ['CUPY_CACHE_DIR'] = str(cache)
        tempfile.tempdir = str(cache)
        try:
            self.cp = importlib.import_module("cupy")
            count = self.cp.cuda.runtime.getDeviceCount()
            if count < 1:
                raise RuntimeError("CUDA device が見つからない")
            self.device = self.cp.cuda.Device()
            props = self.cp.cuda.runtime.getDeviceProperties(self.device.id)
        except Exception as exc:
            raise RuntimeError(f"CUDA backend を初期化できません: {exc}") from exc
        self.q = q
        self.k = q.bit_length()
        candidate_c = (1 << self.k) - q
        self.c = candidate_c if q in (2**64-59, 2**60-107) else 0
        self.kernel = self.cp.RawKernel(_MUL_KERNEL, "mul_mod")
        self.dot_kernel = self.cp.RawKernel(_MUL_KERNEL, "dot_negacyclic")
        self.metadata = {
            "backend": "cupy-rawkernel-exact-pseudo-mersenne",
            "device_name": props["name"].decode() if isinstance(props["name"], bytes) else props["name"],
            "device_id": self.device.id,
            "q": q,
            "q_bits": q.bit_length(),
        }

    def mul_mod(self, pairs: list[tuple[int, int]]) -> list[int]:
        """配列要素ごとの a*b mod q。GPU にデータを詰め、一括で処理する。"""
        if not pairs:
            return []
        cp = self.cp
        a = cp.asarray([x % self.q for x, _ in pairs], dtype=cp.uint64)
        b = cp.asarray([y % self.q for _, y in pairs], dtype=cp.uint64)
        out = cp.empty_like(a)
        threads = 128
        self.kernel(((len(pairs) + threads - 1) // threads,), (threads,),
                    (a, b, out, cp.uint64(self.q), cp.int32(self.k), cp.uint64(self.c),
                     cp.uint64(len(pairs))))
        return [int(x) for x in cp.asnumpy(out)]

    def dot_ring(self, xs: list[list[int]], ys: list[list[int]]) -> list[int]:
        """Σ aᵢbᵢ を R_q で厳密に計算する。入力サイズに比例する GPU バッファを使う。"""
        if len(xs) != len(ys):
            raise ValueError("dot_ring の左右の長さが異なる")
        if not xs:
            return [0] * 1
        d = len(xs[0])
        if d == 0 or any(len(a) != d for a in xs + ys):
            raise ValueError("dot_ring は同じ正の係数長の環要素を要求")
        cp = self.cp
        a = cp.asarray([[x % self.q for x in row] for row in xs], dtype=cp.uint64).ravel()
        b = cp.asarray([[x % self.q for x in row] for row in ys], dtype=cp.uint64).ravel()
        out = cp.empty((d,), dtype=cp.uint64)
        threads = min(128, max(32, 1 << (d - 1).bit_length()))
        self.dot_kernel(((d + threads - 1) // threads,), (threads,),
                        (a, b, out, cp.uint64(self.q), cp.int32(self.k), cp.uint64(self.c),
                         cp.int32(d), cp.uint64(len(xs))))
        return [int(x) for x in cp.asnumpy(out)]
