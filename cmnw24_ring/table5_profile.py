"""Table 5-inspired 実験専用のパラメータ。Table 4 の RingParams と区別する。"""
from __future__ import annotations

from dataclasses import dataclass

from cmnw24_recovery.field import is_prime

from .params import prime_5mod8_below


@dataclass(frozen=True)
class Table5Profile:
    scalar_L: int
    ring_L: int
    q: int
    d: int
    n: int
    delta: int
    kappa: int
    lam: int
    r0: int
    r1: int
    r2: int
    label: str
    challenge_weight: int = 39

    @property
    def capacity(self):
        return self.r0 * self.r1 * self.r2 * self.n

    @property
    def padding(self):
        return self.capacity - self.ring_L

    @property
    def K(self):
        return self.r0 * self.r1

    @property
    def alpha(self):
        if type(self.delta) is not int or self.delta < 2 or type(self.q) is not int or self.q < 1:
            raise ValueError("invalid delta/q for alpha")
        a, v = 0, 1
        while v < self.q:
            v *= self.delta
            a += 1
        return a

    def checks(self):
        out = {"q_prime_5mod8": is_prime(self.q) and self.q % 8 == 5,
                "dimensions_positive": all(x > 0 for x in (self.scalar_L, self.ring_L, self.q, self.d,
                    self.n, self.delta, self.kappa, self.lam, self.r0, self.r1, self.r2,
                    self.challenge_weight)),
                "scalar_length_divisible_by_d": self.scalar_L == self.ring_L * self.d,
                "capacity_ge_ring_L": self.capacity >= self.ring_L,
                "padding_consistent": self.padding == self.capacity - self.ring_L,
                "challenge_fits": self.challenge_weight <= self.d,
                "alpha_is_three": (type(self.delta) is int and self.delta >= 2
                                   and type(self.q) is int and self.q > 0 and self.alpha == 3)}
        # RingParams の Table 4 共通条件も、専用プロファイルの validation に含める。
        try:
            from .params import RingParams
            ring = RingParams(self.q, self.d, self.n, self.delta, self.kappa, self.lam,
                              self.r0, self.r1, self.r2, self.ring_L, self.label)
            out.update({"ring_" + key: value for key, value in ring.checks().items()})
        except (ValueError, TypeError):
            out["ring_parameters_valid"] = False
        return out

    def validate(self):
        if any(type(x) is not int for x in (self.scalar_L, self.ring_L, self.q, self.d, self.n,
                                             self.delta, self.kappa, self.lam, self.r0, self.r1,
                                             self.r2, self.challenge_weight)):
            raise ValueError("Table5 profile dimensions must be integers")
        # alpha は delta の反復計算を行うため、不正な delta を先に拒否する。
        if self.delta < 2:
            raise ValueError("delta must be at least 2")
        if self.d < 1 or self.d & (self.d - 1):
            raise ValueError("d must be a positive power of two")
        if self.kappa != 1 or self.lam != 192 or self.challenge_weight != 39:
            raise ValueError("Table5 challenge/profile invariants are fixed")
        if any(x <= 0 for x in (self.scalar_L, self.ring_L, self.q, self.n, self.r0, self.r1, self.r2)):
            raise ValueError("dimensions must be positive")
        if not all(self.checks().values()):
            raise ValueError(f"invalid Table5 profile: {self.checks()}")
        return self

    def metadata(self):
        self.validate()
        return {"profile": self.label, "kind": "table5_inspired_experimental",
                "is_exact_table5_reproduction": False, "paper_table_values_inferred": False,
                "security_evaluated": False, "fiat_shamir": False, "hnf_optimization": False,
                "dimensions": {"scalar_L": self.scalar_L, "ring_L": self.ring_L, "ring_degree_d": self.d,
                               "capacity": self.capacity, "padding": self.padding, "K": self.K},
                "challenge": {"distribution": "exact_ternary_hamming_weight_39",
                              "signs": "independent_uniform"},
                "parameters": {"q": self.q, "n": self.n, "delta": self.delta, "alpha": self.alpha,
                               "kappa": self.kappa, "lambda": self.lam,
                               "r0": self.r0, "r1": self.r1, "r2": self.r2}}


def l25_profile():
    return Table5Profile(2**25, 2**17, 2**60 - 107, 256, 12, 2**20, 1, 192,
                         25, 22, 20, "table5-inspired-l25").validate()


def tiny_profile():
    return Table5Profile(7 * 256, 7, 2**60 - 107, 256, 1, 2**20, 1, 192,
                         2, 2, 2, "table5-inspired-tiny").validate()
