"""Exact arithmetic for Laurent polynomials and truncated power series.

Only the Python standard library is used.  Everything here is exact: the
coefficients are Python integers or ``fractions.Fraction``.

Laurent polynomials
-------------------
A Laurent polynomial in ``n`` variables is a ``dict`` mapping an exponent
tuple of length ``n`` to a nonzero coefficient.  The functions below take the
number of variables implicitly from the exponent tuples.

Power series
------------
A power series in one variable with nonnegative exponents is a ``list`` of
coefficients, index = exponent (missing high terms are zero).
"""

from fractions import Fraction

# ---------------------------------------------------------------- Laurent
# variables are ordered: 0 = q, 1 = t (or 1 = Q, 2 = Y, ...)


def add(*polys):
    """Sum of Laurent polynomials."""
    out = {}
    for p in polys:
        for k, v in p.items():
            s = out.get(k, 0) + v
            if s:
                out[k] = s
            elif k in out:
                del out[k]
    return out


def neg(p):
    return {k: -v for k, v in p.items()}


def sub(a, b):
    return add(a, neg(b))


def scale(p, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in p.items()}


def mul(a, b, cap=None):
    """Product.  ``cap`` is an optional per-variable upper bound (exponents
    above it are discarded)."""
    out = {}
    if not a or not b:
        return out
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            if cap is not None and any(x > c for x, c in zip(k, cap)):
                continue
            s = out.get(k, 0) + va * vb
            if s:
                out[k] = s
            elif k in out:
                del out[k]
    return out


def prod(polys, cap=None):
    out = {(0,) * len(next(iter(polys[0]))): 1}
    for p in polys:
        out = mul(out, p, cap)
    return out


def power(p, n, cap=None):
    assert n >= 0
    dim = len(next(iter(p)))
    out = {(0,) * dim: 1}
    for _ in range(n):
        out = mul(out, p, cap)
    return out


def monomial(dim, **exps):
    """monomial(2, v0=3, v1=-1) = q^3 t^-1 for variables (q, t)."""
    key = tuple(exps.get('v%d' % i, 0) for i in range(dim))
    return {key: 1}


def shift(p, delta, c=1):
    """Multiply by c * prod x_i^delta_i."""
    return {tuple(x + d for x, d in zip(k, delta)): v * c for k, v in p.items()}


def deg(p, i):
    """Max exponent of variable ``i`` (integer, -inf as None if p is zero)."""
    if not p:
        return None
    return max(k[i] for k in p)


def degs(p):
    if not p:
        return None
    n = len(next(iter(p)))
    return tuple(max(k[i] for k in p) for i in range(n))


def mindegs(p):
    if not p:
        return None
    n = len(next(iter(p)))
    return tuple(min(k[i] for k in p) for i in range(n))


def is_zero(p):
    return not p


def content(p):
    """gcd of the coefficients (positive); sign of the leading monomial kept."""
    from math import gcd
    g = 0
    for v in p.values():
        if not isinstance(v, int):
            return 1
        g = gcd(g, abs(v))
    return g or 1


def to_terms(p, vars=('q', 't')):
    """Serialise as [[e0, e1, ..., c], ...] sorted by exponents."""
    return [list(k) + [p[k]] for k in sorted(p)]


def from_terms(terms):
    return {tuple(t[:-1]): t[-1] for t in terms if t[-1]}


def subst(p, i, value):
    """Set variable ``i`` to the integer ``value``."""
    if value == 0:
        out = {}
        for k, v in p.items():
            if k[i] != 0:
                continue
            out[k[:i] + k[i + 1:]] = out.get(k[:i] + k[i + 1:], 0) + v
        return {k: v for k, v in out.items() if v}
    out = {}
    for k, v in p.items():
        kk = k[:i] + k[i + 1:]
        c = v * value ** k[i]
        out[kk] = out.get(kk, 0) + c
    return {k: v for k, v in out.items() if v}


# ------------------------------------------------------------ power series

def ps_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def ps_mul(a, b, n):
    """Product of two series, truncated to length ``n``."""
    out = [0] * n
    la = min(len(a), n)
    for i in range(la):
        ai = a[i]
        if ai:
            lb = min(len(b), n - i)
            for j in range(lb):
                out[i + j] += ai * b[j]
    return out


def ps_pow(a, k, n):
    out = [1] + [0] * (n - 1)
    for _ in range(k):
        out = ps_mul(out, a, n)
    return out


def ps_inv(a, n):
    """Inverse of a series with a[0] = 1, truncated to length ``n``."""
    assert a[0] == 1
    out = [1] + [0] * (n - 1)
    for i in range(1, n):
        s = 0
        for j in range(1, i + 1):
            if j < len(a):
                s += a[j] * out[i - j]
        out[i] = -s
    return out


def ps_add(a, b, n):
    out = [0] * n
    for i in range(min(len(a), n)):
        out[i] += a[i]
    for i in range(min(len(b), n)):
        out[i] += b[i]
    return out


def ps_neg(a):
    return [-x for x in a]


def inv_pochhammer(n_max, N):
    """1/(q;q)_k for k = 0..n_max as integer series of length N.

    Multiplication by 1/(1-q^k) is the cumulative sum with stride k."""
    out = [[1] + [0] * (N - 1)]
    for k in range(1, n_max + 1):
        s = list(out[-1])
        for e in range(k, N):
            s[e] += s[e - k]
        out.append(s)
    return out
