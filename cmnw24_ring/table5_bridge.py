"""正準ブロック配置による Z_q スカラー係数と R_q 公開値の橋渡し。"""
from __future__ import annotations


def _canonical_scalar(value, q, name):
    if type(value) is not int or not 0 <= value < q:
        raise ValueError(f"{name} must be a canonical integer in [0,q)")


def scalar_horner(coeffs, x, q):
    """元のスカラー係数列に対する独立な Horner 参照評価。"""
    _canonical_scalar(x, q, "x")
    value = 0
    for coefficient in reversed(coeffs):
        _canonical_scalar(coefficient, q, "coefficient")
        value = (value * x + coefficient) % q
    return value


def bridge(profile, scalar_coeffs, x):
    """a[jd+k] を Y^k 成分に配置し、z=x^d と y=f(x) を返す。"""
    profile.validate()
    if not isinstance(scalar_coeffs, (list, tuple)) or len(scalar_coeffs) != profile.scalar_L:
        raise ValueError("scalar_coeffs shape mismatch")
    _canonical_scalar(x, profile.q, "x")
    for a in scalar_coeffs:
        _canonical_scalar(a, profile.q, "coefficient")
    q, d, ring_L = profile.q, profile.d, profile.ring_L
    z = [pow(x, d, q)] + [0] * (d - 1)
    g = [sum(scalar_coeffs[j * d + k] * pow(x, d * j, q)
             for j in range(ring_L)) % q for k in range(d)]
    y = sum(g[k] * pow(x, k, q) for k in range(d)) % q
    return g, z, y


def check_public_bridge(profile, x, y, g, z):
    """公開値だけで canonical shape/range と scalar/ring evaluation binding を検査。"""
    try:
        profile.validate()
        q, d = profile.q, profile.d
        _canonical_scalar(x, q, "x")
        _canonical_scalar(y, q, "y")
        if not isinstance(g, (list, tuple)) or len(g) != d or any(type(a) is not int or not 0 <= a < q for a in g):
            return False
        if not isinstance(z, (list, tuple)) or len(z) != d or any(type(a) is not int or not 0 <= a < q for a in z):
            return False
        if list(z) != [pow(x, d, q)] + [0] * (d - 1):
            return False
        scalar_y = sum(g[k] * pow(x, k, q) for k in range(d)) % q
        return scalar_y == y
    except (AttributeError, TypeError, ValueError, OverflowError):
        return False
