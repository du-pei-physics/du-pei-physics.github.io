"""Definitions shared by the roots-of-unity dataset (details sections E.3, E.4, E.5).

Conventions
  * q is a root of unity, q = zeta = e(1/K), e(x) = exp(2 pi i x).
  * Delta_b(w) = prod_{j=0}^{b-1} (1 - q^j w)(1 - q^j / w),  b = beta + 1.
  * [n] = (q^{n/2} - q^{-n/2}) / (q^{1/2} - q^{-1/2}).
  * Exact quantities (constant terms, the coefficients v_l of E.3, the coefficients of
    the edge polynomial) are handled as fractions / sympy expressions; mpmath (with the
    precision set by the caller) is used only for the final complex numbers.

The routines are transcriptions of the definitions of the details page.
"""
import functools
import mpmath as mp

# ---------------------------------------------------------------- Laurent series in y


class Laurent:
    """Laurent series in one variable with mpmath complex coefficients.

    lo    : power of y carried by coefs[0]
    coefs : coefficients from y^lo upwards
    """

    def __init__(self, lo, coefs):
        self.lo = lo
        self.coefs = list(coefs)

    @staticmethod
    def one():
        return Laurent(0, [mp.mpc(1)])

    def __mul__(self, other):
        if not isinstance(other, Laurent):
            return Laurent(self.lo, [c * other for c in self.coefs])
        n = len(self.coefs) + len(other.coefs) - 1
        out = [mp.mpc(0)] * n
        for i, a in enumerate(self.coefs):
            if a == 0:
                continue
            for j, b in enumerate(other.coefs):
                out[i + j] += a * b
        return Laurent(self.lo + other.lo, out)

    __rmul__ = __mul__

    def inv(self):
        lo, c = self.lo, self.coefs
        assert c[0] != 0
        n = len(c)
        out = [mp.mpc(0)] * n
        out[0] = 1 / c[0]
        for m in range(1, n):
            out[m] = -sum(c[i] * out[m - i] for i in range(1, m + 1)) / c[0]
        return Laurent(-lo, out)

    def __pow__(self, k):
        r = Laurent.one()
        for _ in range(abs(int(k))):
            r = r * self
        return r.inv() if k < 0 else r


def e(x):
    """e(x) = exp(2 pi i x)."""
    return mp.expjpi(2 * mp.mpf(x))


_PM = {}


def _powers(order):
    """[(2 pi i)^m / m! for m = 0..order], cached (the y-expansion of exp(2 pi i y))."""
    if order not in _PM:
        _PM[order] = [(2 * mp.pi * 1j) ** m / mp.factorial(m) for m in range(order + 1)]
    return _PM[order]


def factor_series(c, s, order):
    """Laurent series of (1 - c exp(2 pi i s y)) up to y^order (starts at y^1 if c == 1)."""
    pm = _powers(order)
    coefs = [mp.mpc(1) - c] + [-c * (s ** m) * pm[m] for m in range(1, order + 1)]
    return Laurent(1, coefs[1:]) if c == 1 else Laurent(0, coefs)


def power_ct(powers, p, order):
    """CT_y prod_i (1 - c_i exp(2 pi i s_i y))^{q_i} raised to the power p.

    powers: list of (c, s, q) with integer q."""
    r = Laurent.one()
    for c, s, q in powers:
        r = r * factor_series(c, s, order) ** q
    r = r ** p
    i = -r.lo
    return r.coefs[i] if 0 <= i < len(r.coefs) else mp.mpc(0)


# ---------------------------------------------------------------- the q-data at q = zeta

def qpow(r, K):
    """q^r at q = e(1/K)."""
    return e(mp.mpf(r) / K)


def Delta(b, w, K):
    """Delta_b(w) at q = e(1/K)."""
    r = mp.mpc(1)
    for j in range(b):
        r *= (1 - qpow(j, K) * w) * (1 - qpow(j, K) / w)
    return r


@functools.lru_cache(maxsize=None)
def ct_wall(beta, g, n, K):
    """c_n(g) = CT_y [(-1)^{g-1} Delta_{beta+1}(zeta^n e(y))^{1-g}]   (E.4.1).

    Cached per (beta, g, n, K); the cache must be cleared if the mpmath precision
    changes (clear_caches())."""
    if g == 1:
        return mp.mpc(1)
    powers = []
    for j in range(beta + 1):
        powers.append((qpow(j + n, K), 1, 1))     # (1 - q^j w), w = zeta^n e(y)
        powers.append((qpow(j - n, K), -1, 1))    # (1 - q^j w^{-1}) = (1 - q^{j-n} e^{-y})
    return (-1) ** (g - 1) * power_ct(powers, 1 - g, 2 * g + 2)


def clear_caches():
    ct_wall.cache_clear()
    _PM.clear()


def vertex_ct(beta, g_v, d_v, x, K, order=8):
    """CT_y V_v(zeta^x e(y)), V_v(w) = (1-w)^{1-g_v} R(w)^{1-d_v-g_v}  (E.5.0)."""
    powers = [(qpow(x, K), 1, 1 - g_v)]
    for j in range(-beta, beta + 1):
        powers.append((qpow(j + x, K), 1, 1 - d_v - g_v))
    return power_ct(powers, 1, order)


# ---------------------------------------------------------------- refined CS data (E.4.2)

@functools.lru_cache(maxsize=None)
def cs_data_inner(beta, K):
    return cs_data(beta, K)


def cs_data(beta, K):
    """g_lambda, Shat_lambda, That_lambda for lambda = 0..k with k = K - 2b (E.4.2)."""
    b = beta + 1
    k = K - 2 * b
    qq = lambda r: qpow(r, K)
    br = lambda n: mp.sin(mp.pi * n / K) / mp.sin(mp.pi / K)
    S0 = mp.mpf(1)
    for m in range(b):
        S0 *= qq(-mp.mpf(b + m) / 2) - qq(mp.mpf(b + m) / 2)
    Shat, g, That = [], [], []
    for lam in range(k + 1):
        d = mp.mpf(1)
        gg = mp.mpf(1)
        for m in range(b):
            d *= br(lam + b + m) / br(b + m)
            gg *= br(lam + b + m) / br(lam + b - m)
        Shat.append(S0 * d)
        g.append(gg)
        That.append(e(mp.mpf((lam + b) ** 2) / (4 * K)))
    return dict(Shat=Shat, g=g, T=That, k=k, b=b, g0=g[0])


def Z_AS(beta, K, g, p, D=None):
    """Z_AS(g,p) = sum_lambda g_lambda^{g-1} That_lambda^{-p} Shat_lambda^{2-2g}."""
    if D is None:
        D = cs_data(beta, K)
    tot = mp.mpc(0)
    for l in range(D['k'] + 1):
        tot += D['g'][l] ** (g - 1) * D['T'][l] ** (-p) * D['Shat'][l] ** (2 - 2 * g)
    return tot


def c_K(beta, K):
    """c = (-1)^b q^{-b(b-1)/2} at q = zeta, b = beta + 1 (E.4.2)."""
    b = beta + 1
    return (-1) ** b * e(-mp.mpf(b * (b - 1)) / (2 * K))


def wall_labels(beta, K):
    return set(r % K for r in range(-beta, beta + 1))


def split_sides(beta, K, g, p, D=None):
    """The left side of E.3.2 for f = f_beta, split as in E.4.2.

    Returns (nonwall, wall, rhs, Wg):
      nonwall : sum over the 2K labels outside the walls of (-1)^{g-1} Delta_b^{1-g}(zeta^n) e(-p n^2/4K)
      wall    : sum over the wall labels of c_n(g) e(-p n^2/4K)
      rhs     : 2 (-1)^{g-1} c_K^{g-1} Z_AS(g,p)
      Wg      : the wall term W_g(p) as printed in E.4.2
    """
    b = beta + 1
    wl = wall_labels(beta, K)
    nonwall = mp.mpc(0)
    wall = mp.mpc(0)
    for n in range(2 * K):
        ph = e(-mp.mpf(p * n * n) / (4 * K))
        if n % K in wl:
            nn = n % K
            if nn > beta:
                nn -= K
            wall += ct_wall(beta, g, nn, K) * ph
        else:
            nonwall += (-1) ** (g - 1) * Delta(b, e(mp.mpf(n) / K), K) ** (1 - g) * ph
    rhs = 2 * (-1) ** (g - 1) * c_K(beta, K) ** (g - 1) * Z_AS(beta, K, g, p, D)
    Wg = sum(ct_wall(beta, g, nn, K) *
             (e(-mp.mpf(p * nn * nn) / (4 * K)) + e(-mp.mpf(p * (nn + K) ** 2) / (4 * K)))
             for nn in range(-beta, beta + 1))
    return nonwall, wall, rhs, Wg
