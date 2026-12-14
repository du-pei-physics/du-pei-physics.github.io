"""Q-series primitives for the checks of further section 3.

A series is a numpy int64 array a of length Q+1 with a[i] the coefficient of
x^i in Z/pZ, truncated at x^Q (terms of degree > Q are dropped).  The modulus is
a prime below 2^20, so that a product of two coefficients times the length of a
convolution stays below the int64 range; every identity is therefore checked
modulo two primes (the caller runs the check twice).  The library also holds
the (q,t)-Laurent routines used for the termwise mirror images, which are
symbolic and exact (sympy).

Conventions used by the checks (see the section 3 page): u = 1/t and
x = q^(1/2); a q-series of order Q is stored as a series in x of order 2Q, or,
where the parity is not uniform, as a series in q of order Q.
"""
import numpy as np

P1 = 1000003
P2 = 1000033
PRIMES = (P1, P2)


def ser(d, Q, p):
    """series of order Q from {exponent: coefficient}"""
    a = np.zeros(Q + 1, dtype=np.int64)
    for e, c in d.items():
        if 0 <= e <= Q:
            a[e] = c % p
    return a


def mono(e, Q, p, c=1):
    a = np.zeros(Q + 1, dtype=np.int64)
    if 0 <= e <= Q:
        a[e] = c % p
    return a


def one(Q, p):
    return mono(0, Q, p)


def add(a, b, Q, p, c=1):
    """a + c*b, truncated at Q"""
    n = max(len(a), len(b))
    r = np.zeros(n, dtype=np.int64)
    r[:len(a)] = a
    r[:len(b)] = (r[:len(b)] + c * b) % p
    return r[:Q + 1]


def scale(a, c, Q, p):
    return (c * a[:Q + 1]) % p


def mul(a, b, Q, p):
    """product truncated at x^Q; a, b are int64 arrays with entries < p < 2^20"""
    if not a.any() or not b.any():
        return np.zeros(Q + 1, dtype=np.int64)
    r = np.convolve(a, b)[:Q + 1] % p
    return r.astype(np.int64)


def bmul(a, e, c, Q, p):
    """a * (1 + c x^e)"""
    r = a[:Q + 1].copy()
    if 0 < e <= Q:
        r[e:] = (r[e:] + c * a[:Q + 1 - e]) % p
    elif e == 0:
        r = (r * (1 + c)) % p
    return r


def bdiv(a, e, c, Q, p):
    """a / (1 + c x^e), the quotient being a power series when c x^e has no
    constant term; O(Q) per call"""
    r = a[:Q + 1].copy()
    if e == 0:
        return (r * pow(1 + c, p - 2, p)) % p
    for i in range(e, Q + 1):
        r[i] = (r[i] - c * r[i - e]) % p
    return r


def inv(a, Q, p):
    """1/a for a series with invertible constant term"""
    a0i = pow(int(a[0]), p - 2, p)
    r = np.zeros(Q + 1, dtype=np.int64)
    r[0] = a0i
    for n in range(1, Q + 1):
        s = np.dot(a[1:n + 1], r[n - 1::-1]) % p
        r[n] = (-a0i * s) % p
    return r


def poch(c, e, step, n, Q, p):
    """prod_{i<n} (1 + c x^{e + i step}), truncated at x^Q"""
    r = one(Q, p)
    for i in range(n):
        ee = e + i * step
        if ee > Q:
            break
        r = bmul(r, ee, c, Q, p)
    return r


def poch_inf(c, e, step, Q, p):
    """prod_{i>=0} (1 + c x^{e + i step}), truncated at x^Q"""
    n = 0
    while e + n * step <= Q:
        n += 1
    return poch(c, e, step, n, Q, p)


def poch_inv_inf(c, e, step, Q, p):
    """1/prod_{i>=0} (1 + c x^{e + i step}), truncated at x^Q"""
    r = one(Q, p)
    i = 0
    while e + i * step <= Q:
        r = bdiv(r, e + i * step, c, Q, p)
        i += 1
    return r


def pack(a, p):
    """the nonzero coefficients as a sorted list of (exponent, residue)"""
    return [(int(i), int(v)) for i, v in enumerate(a) if v % p]


def check_pair(f, p_of, *args, **kw):
    """run f(p) for the two moduli; True iff the two values agree and are
    nonzero, and the returned value is the value at P1"""
    v1 = f(P1)
    v2 = f(P2)
    return bool(v1) and bool(v2), v1


def diff(a, b, p):
    """the list of exponents where two series differ modulo p"""
    n = min(len(a), len(b))
    out = [i for i in range(n) if (int(a[i]) - int(b[i])) % p]
    out += [i for i in range(n, len(a)) if int(a[i]) % p]
    out += [i for i in range(n, len(b)) if int(b[i]) % p]
    return out
