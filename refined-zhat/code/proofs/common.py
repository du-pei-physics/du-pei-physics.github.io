"""Shared exact-arithmetic helpers for the proof checks in this folder.

A series is a list ``f = [c0, c1, ...]`` of ``fractions.Fraction`` meaning
``sum_k c_k x^k`` in one variable x, truncated to some degree D.  Identities of
formal power series are checked coefficientwise; q, t and the free parameters
are set to generic rational numbers, so every comparison is an equality of
exact rationals (no floating point anywhere in this module).

Only the standard library is used.
"""

from fractions import Fraction as Fr

ZERO = Fr(0)
ONE = Fr(1)


# --------------------------------------------------------------------------
# q-Pochhammer symbols
# --------------------------------------------------------------------------

def poch(q, a, n):
    """(a;q)_n = prod_{i=0}^{n-1} (1 - a q^i) for n >= 0."""
    r = ONE
    for i in range(n):
        r *= 1 - a * q ** i
    return r


def poch_m1(q, a):
    """(a;q)_{-1} = 1/(1 - a/q), the standard extension to n = -1."""
    return 1 / (1 - a / q)


def qfact(q, n):
    """(q;q)_n."""
    return poch(q, q, n)


# --------------------------------------------------------------------------
# truncated series in one variable
# --------------------------------------------------------------------------

def mul(f, g, D):
    """product of two series, truncated at x^D."""
    h = [ZERO] * (D + 1)
    for i, fi in enumerate(f[:D + 1]):
        if fi == 0:
            continue
        for j, gj in enumerate(g[:D + 1 - i]):
            if gj:
                h[i + j] += fi * gj
    return h


def inv(f, D):
    """inverse of a series with f[0] != 0, truncated at x^D."""
    g = [ZERO] * (D + 1)
    g[0] = 1 / f[0]
    for n in range(1, D + 1):
        g[n] = -sum(f[k] * g[n - k] for k in range(1, min(n, len(f) - 1) + 1)) / f[0]
    return g


def add(f, g, D, sign=1):
    """f + sign*g, truncated at x^D."""
    return [f[n] + sign * (g[n] if n < len(g) else ZERO) for n in range(D + 1)]


def scale(f, c, D):
    """c*f, truncated at x^D."""
    return [c * (f[n] if n < len(f) else ZERO) for n in range(D + 1)]


def prod(fs, D):
    """product of a list of series."""
    h = [ONE] + [ZERO] * D
    for f in fs:
        h = mul(h, f, D)
    return h


def Pinf(q, c, D):
    """(c x; q)_inf as a series in x, by Euler: sum_k (-1)^k q^{k(k-1)/2} (cx)^k/(q;q)_k."""
    return [(-1) ** k * q ** (k * (k - 1) // 2) * c ** k / qfact(q, k) for k in range(D + 1)]


def Pinf_inv(q, c, D):
    """1/(c x; q)_inf as a series in x: sum_k (cx)^k/(q;q)_k."""
    return [c ** k / qfact(q, k) for k in range(D + 1)]


def polypoch(q, c, n, D):
    """(c x; q)_n as a polynomial in x, truncated at x^D."""
    p = [ONE] + [ZERO] * D
    for i in range(n):
        p = mul(p, [ONE, -c * q ** i], D)
    return p


def qbin(q, n, k):
    """Gaussian binomial [n choose k]_q."""
    return qfact(q, n) / (qfact(q, k) * qfact(q, n - k))


# --------------------------------------------------------------------------
# two-variable series in x and y (rational coefficients), used for the kernel
# --------------------------------------------------------------------------

def mul2(f, g, D):
    """product of two D by D tables f[i][j] of coefficients of x^i y^j."""
    h = [[ZERO] * (D + 1) for _ in range(D + 1)]
    for i in range(D + 1):
        for j in range(D + 1):
            v = f[i][j]
            if v == 0:
                continue
            for a in range(D + 1 - i):
                for b in range(D + 1 - j):
                    if g[a][b]:
                        h[i + a][j + b] += v * g[a][b]
    return h


def kernel_series(q, t, D):
    """K(x,y) = Kt(x,y)/(qt;q)_inf as a table of coefficients of x^i y^j.

    Kt is the kernel of eq:kernel (paper 1.5),
        Kt(x,y) = (qt)_inf (qxy)_inf / ((qtx)_inf (qty)_inf)
                  * sum_n (x/t)_n (y/t)_n (qt)^n / ((q)_n (qxy)_n) ,
    so K is the same series without the constant (qt;q)_inf.  Only powers of
    Kt(Z,X_2) Kt(Z,X_3) Kt(Z,Y) enter the tree series, and the constant powers
    of (qt)_inf cancel there, so K is what the published computations use.
    """
    D1 = D
    rows = [[ZERO] * (D + 1) for _ in range(D + 1)]
    for n in range(D + 1):
        nx = polypoch(q, 1 / t, n, D1)          # (x/t)_n
        ny = polypoch(q, 1 / t, n, D1)          # (y/t)_n
        inv_n = [[ZERO] * (D + 1) for _ in range(D + 1)]
        inv_n[0][0] = ONE
        for i in range(n):                       # multiply by 1/(1 - x y q^{i+1})
            new = [[ZERO] * (D + 1) for _ in range(D + 1)]
            for a in range(D + 1):
                for b in range(D + 1):
                    v = inv_n[a][b]
                    if v == 0:
                        continue
                    for s in range(D + 1 - max(a, b)):
                        new[a + s][b + s] += v * q ** ((i + 1) * s)
            inv_n = new
        const = (q * t) ** n / qfact(q, n)
        for i in range(D + 1):
            if nx[i] == 0:
                continue
            for j in range(D + 1):
                if ny[j] == 0:
                    continue
                for a in range(D + 1 - i):
                    for b in range(D + 1 - j):
                        if inv_n[a][b]:
                            rows[i + a][j + b] += const * nx[i] * ny[j] * inv_n[a][b]
    # prefactor (qxy)_inf / ((qtx)_inf (qty)_inf)
    diag = [(-1) ** k * q ** (k * (k - 1) // 2) * q ** k / qfact(q, k) for k in range(D + 1)]
    tmp = [[ZERO] * (D + 1) for _ in range(D + 1)]
    for k in range(D + 1):
        if diag[k] == 0:
            continue
        for a in range(D + 1 - k):
            for b in range(D + 1 - k):
                if rows[a][b]:
                    tmp[a + k][b + k] += diag[k] * rows[a][b]
    px = Pinf_inv(q, q * t, D)                                   # 1/(qtx)_inf
    py = mul(Pinf(q, q, D), Pinf_inv(q, q * t, D), D)            # (qy)_inf/(qty)_inf
    out = [[ZERO] * (D + 1) for _ in range(D + 1)]
    for a in range(D + 1):
        for b in range(D + 1):
            v = tmp[a][b]
            if v == 0:
                continue
            for i in range(D + 1 - a):
                if px[i] == 0:
                    continue
                for j in range(D + 1 - b):
                    if py[j]:
                        out[a + i][b + j] += v * px[i] * py[j]
    return out


def kernel_branch(q, t, D):
    """K(0,y) F_{y/t}(x) as a table: the right side of C.2(a)."""
    k0 = mul(Pinf(q, q, D), Pinf_inv(q, q * t, D), D)            # K(0,y) = (qy)_inf/(qty)_inf
    rows = [[ZERO] * (D + 1) for _ in range(D + 1)]
    for n in range(D + 1):
        py = polypoch(q, 1 / t, n, D)
        coef = mul(py, inv(polypoch(q, q, n, D), D), D)          # (y/t)_n/(qy)_n
        coef = [v * poch(q, 1 / t, n) * (q * t) ** n / qfact(q, n) for v in coef]
        for j in range(D + 1):
            rows[n][j] += mul(k0, coef, D)[j]
    return rows


# --------------------------------------------------------------------------
# bookkeeping of the checks
# --------------------------------------------------------------------------

class Report:
    """Collects the checks of one proof step and prints PASS/FAIL with a note."""

    def __init__(self, title):
        self.title = title
        self.npass = 0
        self.nfail = 0

    def check(self, cond, name, proves, does_not):
        cond = bool(cond)
        if cond:
            self.npass += 1
        else:
            self.nfail += 1
        print(("PASS " if cond else "FAIL ") + name)
        print("      proves: " + proves)
        print("      does not: " + does_not)
        return cond

    def note(self, text):
        print("INFO " + text)

    def finish(self):
        print("")
        print("%s: %d checks passed, %d failed" % (self.title, self.npass, self.nfail))
        return self.nfail == 0


def full(argv):
    """True if the command line asks for the long version."""
    return "--full" in argv
