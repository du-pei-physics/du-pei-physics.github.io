"""Proof of Proposition prop:baileyform in the form of details B.3.3.

The script checks, for the torus knots T(r,s):
  [PLUMB]  the star-shaped plumbings Gamma_0, Gamma^+_k and Gamma^-_k: determinant one,
           leg orders (r, s, rsk +- 1), effective weight one along the tail, delta = 2g-1;
  [BLOCK]  the block-inverse identities used when a tail vertex is attached;
  [EIG]    the eigenvalue equation of Lemma 2 (U_delta on Y^n F_{Aq^{2n}}) exactly through Y^8;
  [TIP]    the values of T_delta on the same elements, from Lemma 2;
  [OPEN]   compatibility of the open series under a vertex of effective weight one;
  [PROP]   end to end: the series S of the plumbing of S^3_{-1/k}(K) equals the Bailey form,
           and both equal the direct sum of eq:refined, at sample points.
Supporting classical identities:
  [F]      1phi1 summation (DLMF 17.5.5) at random complex points, at the specialisation used
           in the proof, and its terminating case exactly;
  [BL]     the summed Bailey lemma with rho = qt, rho_2 -> infinity, genus 1 and 2;
  [CHAIN]  the chain step eq:chain, exactly.
Every comparison is either exact (fractions.Fraction) or mpmath at the precision stated in the
check line.  Negative controls are marked [NC].
"""

import sys
import itertools
import random
import time
from fractions import Fraction as Fr

import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from common import Report

REP = Report("Section B.3.3 (Proposition prop:baileyform)")
T0 = time.time()

PROVES = {
    "F": "the printed 1phi1 formula (F) = DLMF 17.5.5 holds at the tested points and in the specialisation used in the proof, and its terminating case exactly",
    "BL": "the summed Bailey lemma with rho = qt and rho_2 -> infinity holds for a random Bailey pair in genus 1 and genus 2",
    "CHAIN": "the chain step eq:chain maps the Bailey pair (a^n q^{n^2} alpha_n, beta) to a Bailey pair, exactly for m <= 8",
    "PLUMB": "for T(2,3), T(2,5), T(3,4), T(2,7), T(3,5) and k <= 6: det C = 1, leg orders (r,s,rsk+-1), effective weight one along the tail and delta = 2g-1 for Gamma^+_k and Gamma^-_k",
    "BLOCK": "the block-inverse identities used when a tail vertex is attached hold exactly on the tested trees",
    "EIG": "the eigenvalue equation of Lemma 2 for U_delta on Y^n F_{Aq^{2n}}, and the symmetry of the kernel, hold exactly through Y^8 at delta = 1, 3",
    "TIP": "the values of T_delta on Y^n F_{Aq^{2n}} printed in Lemma 2 are reproduced to the stated accuracy",
    "OPEN": "attaching a vertex of effective weight one acts on the open series by U_1, as used in the proof",
    "PROP": "the plumbing series S of S^3_{-1/k}(K) equals the Bailey form (and its alpha side) for the listed knots and k at two sample points",
    "NC": "the control fails as required, so the corresponding comparison distinguishes the correct normalisation",
}
DOES_NOT = {
    "F": "numerical at finitely many points (except the terminating case); it is not a proof of (F)",
    "BL": "one random Bailey pair per genus, numerical; it does not prove Bailey's lemma",
    "CHAIN": "nothing beyond m = 8; it verifies the step, not the convergence of the chain",
    "PLUMB": "k <= 6 and five knots; the leg orders identify the Seifert structure but do not prove the surgery description in general",
    "BLOCK": "finitely many random m on the tested trees, not the general block-inverse identity",
    "EIG": "nothing beyond Y^8; it checks the eigenvalue equation, not the spectral theorem behind it",
    "TIP": "numerical at two points (q,t) and n <= 3; it is not a proof of the closed form",
    "OPEN": "one tree and one vertex, through Y^6; not the general gluing lemma",
    "PROP": "finitely many (knot, k, q, t), numerical; it confirms the proposition in the form proved, not for all torus knots",
    "NC": "controls only; a failing control does not by itself establish the positive statement",
}


def _tag(name):
    return name.split("]", 1)[0].lstrip("[")


def check(name, cond, info=""):
    tag = _tag(name)
    REP.check(bool(cond), name + (("  " + info) if info else ""), PROVES.get(tag, "the stated identity"), DOES_NOT.get(tag, "the check is limited to the printed truncation"))


def control(name, failed, info=""):
    REP.check(bool(failed), name + (("  " + info) if info else ""),
              PROVES["NC"], DOES_NOT["NC"])

def poch(a, n, q):
    r = a * 0 + 1
    for i in range(n):
        r *= (1 - a * q**i)
    return r


def pinf(a, q):  # (a;q)_infinity, mpmath
    return mp.qp(a, q)


# =====================================================================================================
# [F] formula (F) = DLMF 17.5.5
mp.mp.dps = 50


def phi11(a, c, z, q, nmax=400):
    s, term = mp.mpf(0), mp.mpf(1)
    for n in range(nmax):
        s += term
        term *= (1 - a * q**n) / ((1 - q**(n + 1)) * (1 - c * q**n)) * (-q**n) * z
        if abs(term) < mp.mpf(10)**(-60) and n > 10:
            break
    return s


random.seed(7)
worst = 0
for _ in range(6):
    q = mp.mpc(random.uniform(0.1, 0.6), random.uniform(-0.3, 0.3))
    a = mp.mpc(random.uniform(-2, 2), random.uniform(-2, 2))
    c = mp.mpc(random.uniform(-0.9, 0.9), random.uniform(-0.9, 0.9))
    lhs = phi11(a, c, c / a, q)
    rhs = pinf(c / a, q) / pinf(c, q)
    worst = max(worst, abs(lhs - rhs) / abs(rhs))
check("[F] DLMF 17.5.5 at 6 random complex points", worst < mp.mpf(10)**(-45), "max rel. dev. %s" % mp.nstr(worst, 3))

worst = 0
for g in (1, 2):
    for (q, t) in ((mp.mpf('0.3'), mp.mpf('0.6')), (mp.mpf('0.2'), mp.mpc('1.3', '0.4'))):
        aB = (q * t)**(2 * g - 1); rho = q * t
        for n in range(4):
            a1, c1 = rho * q**n, aB * q**(2 * n + 1)
            lhs = phi11(a1, c1, c1 / a1, q)
            rhs = pinf(c1 / a1, q) / pinf(c1, q)
            worst = max(worst, abs(lhs - rhs) / abs(rhs))
check("[F] at (a,c) = (qt q^n, a q^{2n+1}), a = (qt)^{2g-1}, g = 1, 2, n <= 3", worst < mp.mpf(10)**(-45), "max rel. dev. %s" % mp.nstr(worst, 3))

# terminating case, exact: sum_i q^{i^2} b^i (q)_N/((q)_{N-i}(q)_i(bq)_i) = 1/(bq)_N
qf, bf = Fr(2, 7), Fr(-5, 3)
okT = True
for N in range(9):
    lhs = sum(qf**(i * i) * bf**i * poch(qf, N, qf) / (poch(qf, N - i, qf) * poch(qf, i, qf) * poch(bf * qf, i, qf)) for i in range(N + 1))
    okT = okT and lhs == 1 / poch(bf * qf, N, qf)
    # the same as DLMF 17.5.5 at (a, c) = (q^-N, bq), term by term in the 1phi1 form
    lhs2 = sum(poch(qf**(-N), i, qf) / (poch(qf, i, qf) * poch(bf * qf, i, qf)) * (-1)**i * qf**(i * (i - 1) // 2) * (bf * qf * qf**N)**i for i in range(N + 1))
    okT = okT and lhs2 == 1 / poch(bf * qf, N, qf)
check("[F] terminating case (a,c) = (q^-N, bq), N <= 8 (exact)", okT)

# negative control: argument c/(aq) instead of c/a
q, a, c = mp.mpf('0.3'), mp.mpf('0.7'), mp.mpf('0.4')
dev = abs(phi11(a, c, c / (a * q), q) - pinf(c / a, q) / pinf(c, q))
control("[NC] (F) with argument c/(aq)", dev > mp.mpf(10)**(-5), "deviation %s" % mp.nstr(dev, 3))

# =====================================================================================================
# [BL] summed Bailey lemma with rho2 -> oo:
#   sum_m (rho)_m (-1)^m q^{m(m-1)/2} (aq/rho)^m beta_m = (aq/rho)_inf/(aq)_inf sum_n (rho)_n (-1)^n q^{n(n-1)/2} (aq/rho)^n alpha_n/(aq/rho)_n
worst = 0
for g in (1, 2):
    q, t = mp.mpf('0.3'), mp.mpf('0.65')
    aB = (q * t)**(2 * g - 1); rho = q * t; A = aB * q / rho
    NN = 45
    alpha = [mp.mpf(random.uniform(-1, 1)) * mp.mpf('0.5')**n for n in range(NN)]
    beta = [sum(alpha[n] / (poch(q, m - n, q) * poch(aB * q, m + n, q)) for n in range(m + 1)) for m in range(NN)]
    lhs = sum(poch(rho, m, q) * (-1)**m * q**(m * (m - 1) // 2) * A**m * beta[m] for m in range(NN))
    rhs = pinf(A, q) / pinf(aB * q, q) * sum(poch(rho, n, q) * (-1)**n * q**(n * (n - 1) // 2) * A**n * alpha[n] / poch(A, n, q) for n in range(NN))
    worst = max(worst, abs(lhs - rhs) / abs(rhs))
check("[BL] summed Bailey lemma, rho = qt, aq/rho = A, g = 1, 2 (random pair)", worst < mp.mpf(10)**(-40), "max rel. dev. %s" % mp.nstr(worst, 3))

# =====================================================================================================
# [CHAIN] exact
qf, af = Fr(3, 11), Fr(-2, 5)
alpha = [Fr(random.randint(-9, 9), random.randint(1, 9)) for _ in range(9)]
beta = [sum(alpha[n] / (poch(qf, m - n, qf) * poch(af * qf, m + n, qf)) for n in range(m + 1)) for m in range(9)]
betap = [sum(af**r * qf**(r * r) * beta[r] / poch(qf, m - r, qf) for r in range(m + 1)) for m in range(9)]
betap2 = [sum(af**n * qf**(n * n) * alpha[n] / (poch(qf, m - n, qf) * poch(af * qf, m + n, qf)) for n in range(m + 1)) for m in range(9)]
check("[CHAIN] chain step on beta = pair of a^n q^{n^2} alpha_n (exact, m <= 8)", betap == betap2)

# =====================================================================================================
# trees
def cf_leg(p, qq):
    """weights b_1..b_l (>=2) of a leg with continued fraction p/qq = b_1 - 1/(b_2 - ...)."""
    out = []
    while qq != 0:
        b = -(-p // qq)
        out.append(b)
        p, qq = qq, b * qq - p
    return out


def star(center, legs):
    """weights b_v (= -a_v) and edges; vertex 0 = centre; returns (b, edges, leg vertex lists)."""
    b = [center]; edges = []; legv = []
    for leg in legs:
        prev = 0; vs = []
        for w in leg:
            b.append(w); v = len(b) - 1; edges.append((prev, v)); prev = v; vs.append(v)
        legv.append(vs)
    return b, edges, legv


def Cmat(b, edges):
    n = len(b)
    C = [[Fr(0)] * n for _ in range(n)]
    for i in range(n):
        C[i][i] = Fr(b[i])
    for (u, v) in edges:
        C[u][v] = C[v][u] = Fr(-1)
    return C


def inv(C):
    n = len(C)
    M = [row[:] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(C)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return [row[n:] for row in M]


def det(C):
    n = len(C); M = [row[:] for row in C]; d = Fr(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]; d = -d
        d *= M[col][col]
        for r in range(col + 1, n):
            f = M[r][col] / M[col][col]
            M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return d


def degrees(n, edges):
    d = [0] * n
    for (u, v) in edges:
        d[u] += 1; d[v] += 1
    return d


def continuant(ws):
    p0, p1 = 1, 0  # K() = 1, K(-1) = 0
    # K(b_1..b_l): recursion from the end
    a, bprev = 1, 0
    for w in reversed(ws):
        a, bprev = w * a - bprev, a
    return a


def knot_legs(r, s):
    rp = (-pow(s, -1, r)) % r
    sp = (-pow(r, -1, s)) % s
    assert rp * s + r * sp == r * s - 1
    return rp, sp


def gamma_plus(r, s, k):
    rp, sp = knot_legs(r, s)
    legs = [cf_leg(r, rp), cf_leg(s, sp)]
    if k >= 1:
        legs.append([r * s + 1] + [2] * (k - 1))
    return star(1, legs)


def gamma_minus(r, s, k):
    rp, sp = knot_legs(r, s)
    legs = [cf_leg(r, r - rp), cf_leg(s, s - sp)]
    third = [2] * (r * s - 2) + ([3] + [2] * (k - 2) if k >= 2 else [])
    legs.append(third)
    return star(2, legs)


# =====================================================================================================
# [PLUMB] structure of the plumbings, exact
okP = True; okBlock = True
for (r, s) in ((2, 3), (2, 5), (3, 4), (2, 7), (3, 5)):
    g = (r - 1) * (s - 1) // 2
    for sign in (+1, -1):
        for k in range(1, 7):
            if sign == +1:
                b, edges, legv = gamma_plus(r, s, k)
                bflat, eflat, lflat = gamma_plus(r, s, 0)
                vflat = 0                               # the centre
                tail_len = k                            # u_1..u_n, n = k
            else:
                if k == 1:
                    continue
                b, edges, legv = gamma_minus(r, s, k)
                bflat, eflat, lflat = gamma_minus(r, s, 1)
                vflat = lflat[2][-1]                    # end of the third leg of Gamma^-_1
                tail_len = k - 1
            C = Cmat(b, edges)
            okP &= det(C) == 1
            # Seifert orders
            orders = sorted(continuant([b[v] for v in L]) for L in legv)
            okP &= orders == sorted([r, s, r * s * k + sign])
            # the flat tree and the tail
            Cf = Cmat(bflat, eflat)
            okP &= det(Cf) == 1
            nflat = len(bflat)
            tail = list(range(nflat, len(b)))
            okP &= len(tail) == tail_len
            # effective weights along the tail: det of every truncation is 1
            for j in range(1, tail_len + 1):
                keep = list(range(nflat)) + tail[:j]
                Cj = [[C[x][y] for y in keep] for x in keep]
                okP &= det(Cj) == 1
            # delta at the open vertex: (C^-1 dtilde_open)_v with dtilde_open = d + e_v - 2
            dflat = degrees(nflat, eflat)
            dt = [dflat[u] - 2 + (1 if u == vflat else 0) for u in range(nflat)]
            Ci = inv(Cf)
            delta = sum(Ci[vflat][u] * dt[u] for u in range(nflat))
            okP &= delta == 2 * g - 1
            NK = k - 1 if sign == +1 else k - 2
            okP &= (tail_len - 1) == NK
            # [BLOCK] block inverse rule for the first tail vertex, random m
            Cp = [[C[x][y] for y in list(range(nflat)) + [tail[0]]] for x in list(range(nflat)) + [tail[0]]]
            Cpi = inv(Cp)
            for _ in range(5):
                m = [random.randint(0, 4) for _ in range(nflat)]; nu = random.randint(0, 4)
                lam = sum(Ci[vflat][u] * m[u] for u in range(nflat))
                L = nu + lam
                mp_ = m + [nu]
                lhs = sum(mp_[x] * Cpi[x][y] * mp_[y] for x in range(nflat + 1) for y in range(nflat + 1))
                rhs = sum(m[x] * Ci[x][y] * m[y] for x in range(nflat) for y in range(nflat)) + L * L
                okBlock &= lhs == rhs
                # t-exponent, u closed leaf (dtilde_u = -1) and u open (dtilde_u = 0)
                for du in (-1, 0):
                    dd = dt + [du]
                    lhs = sum(dd[x] * Cpi[x][y] * mp_[y] for x in range(nflat + 1) for y in range(nflat + 1))
                    rhs = sum(dt[x] * Ci[x][y] * m[y] for x in range(nflat) for y in range(nflat)) + L * (delta + du)
                    okBlock &= lhs == rhs
                okBlock &= sum(Cpi[nflat][y] * mp_[y] for y in range(nflat + 1)) == L
check("[PLUMB] Gamma^+-_k: det 1, orders (r,s,rsk+-1), unit tail, delta = 2g-1, N_k (5 knots, k <= 6)", okP)
check("[BLOCK] (m',C'^-1 m') = (m,C^-1 m) + L^2, t-exponent (d,C^-1 m) + L(delta + d_u), (C'^-1 m')_u = L", okBlock)

# =====================================================================================================
# exact series in one variable for [EIG]
qf, tf = Fr(2, 7), Fr(3, 5)
D = 8


def smul(f, g, D):
    h = [f[0] * 0] * (D + 1)
    for i, fi in enumerate(f[:D + 1]):
        if fi == 0:
            continue
        for j, gj in enumerate(g[:D + 1 - i]):
            h[i + j] += fi * gj
    return h


def sinv(f, D):
    g = [f[0] * 0] * (D + 1); g[0] = 1 / f[0]
    for n in range(1, D + 1):
        g[n] = -sum(f[k] * g[n - k] for k in range(1, min(n, len(f) - 1) + 1)) / f[0]
    return g


def qbin_series(a, z, q, D):
    """coefficients of sum_j (a;q)_j (z y)^j/(q;q)_j = (a z y)_inf/(z y)_inf in y."""
    return [poch(a, j, q) * z**j / poch(q, j, q) for j in range(D + 1)]


def kernel(q, t, D):
    one = q * 0 + 1
    K0 = qbin_series(one / t, q * t, q, D)                 # K~(0,y) = (qy)_inf/(qty)_inf
    k = [[q * 0] * (D + 1) for _ in range(D + 1)]
    for n in range(D + 1):
        num = [one] + [q * 0] * D
        for i in range(n):
            num = smul(num, [one, -q**i / t], D)                # (y/t;q)_n
        den = [one] + [q * 0] * D
        for i in range(n):
            den = smul(den, [one, -q**(i + 1)], D)              # (qy;q)_n
        coef = smul(num, sinv(den, D), D)
        coef = [c * poch(one / t, n, q) / poch(q, n, q) * (q * t)**n for c in coef]
        row = smul(K0, coef, D)
        for j in range(D + 1):
            k[n][j] = row[j]
    return k


def Rser(q, t, D):
    one = q * 0 + 1
    return qbin_series(one / (q * t * t), q * t, q, D)          # R(w) = (w/t)_inf/(qtw)_inf


def Fcoef(A, i, q, t):
    one = q * 0 + 1
    return (q * t)**i * poch(one / t, i, q) * poch(A, i, q) / (poch(q, i, q) * poch(q * t * A, i, q))


def Uop(g, delta, q, t, kmat, rho, D):
    """U_delta g(Y') = sum_N q^{N^2}(qt)^{delta N} Y'^N [Y^N](rho(Y) K~(Y,Y') g(Y)), through Y'^D."""
    rg = smul(rho, g, D)
    out = [q * 0] * (D + 1)
    for M in range(D + 1):
        s = q * 0
        for N in range(M + 1):
            # [Y^N Y'^{M-N}] of rg(Y) K~(Y,Y')
            s += q**(N * N) * (q * t)**(delta * N) * sum(rg[i] * kmat[N - i][M - N] for i in range(N + 1))
        out[M] = s
    return out


kmat = kernel(qf, tf, D)
check("[EIG] kernel K~ symmetric through degree 8 (sanity)", all(kmat[i][j] == kmat[j][i] for i in range(D + 1) for j in range(D + 1 - i)))
rhoS = smul([Fr(1), Fr(-1)], sinv(Rser(qf, tf, D), D), D)
okE = True
for delta in (1, 3):
    aB = (qf * tf)**delta; A = aB / tf
    for n in range(3):
        f = [Fr(0)] * n + [Fcoef(A * qf**(2 * n), i, qf, tf) for i in range(D + 1 - n)]
        Uf = Uop(f, delta, qf, tf, kmat, rhoS, D)
        okE &= all(Uf[M] == aB**n * qf**(n * n) * f[M] for M in range(D + 1))
check("[EIG] U_delta(Y^n F_{Aq^{2n}}) = a^n q^{n^2} Y^n F_{Aq^{2n}}, delta = 1, 3, n <= 2, through Y^8 (exact)", okE)

# =====================================================================================================
# [TIP] numerical
mp.mp.dps = 40
worst = 0
for delta in (1, 3):
    for (q, t) in ((mp.mpf('0.3'), mp.mpf('0.6')), (mp.mpf('0.25'), mp.mpf('1.4'))):
        aB = (q * t)**delta; A = aB / t
        for n in range(4):
            NT = 40
            Fc = [Fcoef(A * q**(2 * n), i, q, t) for i in range(NT + 1)]
            g1 = [Fc[0]] + [Fc[i] - Fc[i - 1] for i in range(1, NT + 1)]     # (1-Y) F
            tip = sum(q**((n + j)**2) * (q * t)**((delta - 1) * (n + j)) * g1[j] for j in range(NT + 1))
            exp_ = A**n * q**(n * (n - 1)) * pinf(A * q**(2 * n), q) / pinf(aB * q**(2 * n + 1), q)
            worst = max(worst, abs(tip - exp_) / abs(exp_))
check("[TIP] T_delta(Y^n F_{Aq^{2n}}) = A^n q^{n(n-1)}(Aq^{2n})_inf/(aq^{2n+1})_inf, delta = 1, 3, n <= 3", worst < mp.mpf(10)**(-30), "max rel. dev. %s" % mp.nstr(worst, 3))

# =====================================================================================================
# multivariate truncated series (mpmath) for [OPEN] and [PROP]


def mv_mul(f, g, Dtot):
    h = {}
    for ef, cf in f.items():
        sf = sum(ef)
        for eg, cg in g.items():
            if sf + sum(eg) > Dtot:
                continue
            e = tuple(x + y for x, y in zip(ef, eg))
            h[e] = h.get(e, 0) + cf * cg
    return h


def unit(nv, i, coeffs):
    """univariate series in variable i as a multivariate dict."""
    out = {}
    for j, c in enumerate(coeffs):
        e = [0] * nv; e[i] = j; out[tuple(e)] = c
    return out


def biv(nv, i, j, kmat, Dtot):
    out = {}
    for a in range(Dtot + 1):
        for b in range(Dtot + 1 - a):
            e = [0] * nv; e[i] += a; e[j] += b
            out[tuple(e)] = out.get(tuple(e), 0) + kmat[a][b]
    return out


def gen_function(b, edges, q, t, Dtot, open_v=None, kmat=None):
    """coefficients of prod_v (1-w_v) R(w_v)^{1-d_v} prod_edges K~(w_u,w_v) [ * K~(w_open, Y) ], Y = last variable."""
    n = len(b); nv = n + (1 if open_v is not None else 0)
    d = degrees(n, edges)
    if open_v is not None:
        d[open_v] += 1
    R = Rser(q, t, Dtot); Ri = sinv(R, Dtot)
    f = {tuple([0] * nv): mp.mpf(1)}
    for v in range(n):
        ser = [mp.mpf(1)] + [mp.mpf(0)] * Dtot
        p = 1 - d[v]
        base = R if p > 0 else Ri
        for _ in range(abs(p)):
            ser = smul(ser, base, Dtot)
        ser = smul(ser, [mp.mpf(1), mp.mpf(-1)], Dtot)
        f = mv_mul(f, unit(nv, v, ser), Dtot)
    for (u, v) in edges:
        f = mv_mul(f, biv(nv, u, v, kmat, Dtot), Dtot)
    if open_v is not None:
        f = mv_mul(f, biv(nv, open_v, n, kmat, Dtot), Dtot)
    return f, d


def S_direct(b, edges, q, t, Dtot, kmat):
    """S = sum_m c_m (qt)^{(dt, C^-1 m)} q^{(m, C^-1 m)} for a unimodular tree."""
    C = Cmat(b, edges); Ci = inv(C); n = len(b)
    f, d = gen_function(b, edges, q, t, Dtot, None, kmat)
    dt = [x - 2 for x in d]
    tot = mp.mpf(0); tail = mp.mpf(0)
    for e, c in f.items():
        Cm = [sum(Ci[x][y] * e[y] for y in range(n)) for x in range(n)]
        Q = sum(e[x] * Cm[x] for x in range(n)); L = sum(dt[x] * Cm[x] for x in range(n))
        assert Q.denominator == 1 and L.denominator == 1
        term = c * (q * t)**int(L) * q**int(Q)
        tot += term
        if sum(e) == Dtot:
            tail = max(tail, abs(term))
    return tot, tail


def Phi_open(b, edges, v, q, t, Dtot, kmat):
    """open series Phi_{Gamma,v}(Y) through Y^Dtot."""
    C = Cmat(b, edges); Ci = inv(C); n = len(b)
    f, d = gen_function(b, edges, q, t, Dtot, v, kmat)
    dt = [x - 2 for x in d]
    phi = [mp.mpf(0)] * (Dtot + 1)
    for e, c in f.items():
        m = e[:n]; j = e[n]
        Cm = [sum(Ci[x][y] * m[y] for y in range(n)) for x in range(n)]
        N = int(Cm[v]) + j
        if N > Dtot:
            continue
        Q = sum(m[x] * Cm[x] for x in range(n)); L = sum(dt[x] * Cm[x] for x in range(n))
        phi[N] += c * (q * t)**int(L) * q**int(Q)
    delta = sum(Ci[v][u] * dt[u] for u in range(n))
    return phi, delta


def bailey_side(phi, g, q, t, NK, Dm, wrong_a=False, extra_step=0, outer_a=False):
    """beta^(0) from the HC components of phi; returns (alpha-side value, beta-side value)."""
    gg = g + (0.5 if wrong_a else 0)
    aB = (q * t)**int(2 * gg - 1) if not wrong_a else (q * t)**(2 * g)
    A = aB / t
    c = []
    for n in range(Dm + 1):
        c.append(phi[n] - sum(c[i] * Fcoef(A * q**(2 * i), n - i, q, t) for i in range(n)))
    alpha = [(-1)**n * q**(n * (n - 1) // 2) * c[n] * poch(aB * q, 2 * n, q) / (poch(A * q**n, n, q) * poch(q * t, n, q)) for n in range(Dm + 1)]
    beta = [sum(alpha[n] / (poch(q, m - n, q) * poch(aB * q, m + n, q)) for n in range(m + 1)) for m in range(Dm + 1)]
    for _ in range(NK + extra_step):
        beta = [sum(aB**r * q**(r * r) * beta[r] / poch(q, m - r, q) for r in range(m + 1)) for m in range(Dm + 1)]
    outer = (lambda m: poch(aB, m, q)) if outer_a else (lambda m: poch(q * t, m, q))
    bside = sum((-1)**m * q**(m * (m - 1) // 2) * A**m * outer(m) * beta[m] for m in range(Dm + 1))
    aside = sum(c[n] * (aB**n * q**(n * n))**NK * A**n * q**(n * (n - 1)) * pinf(A * q**(2 * n), q) / pinf(aB * q**(2 * n + 1), q) for n in range(Dm + 1))
    return aside, bside, beta, c


# [OPEN]: Gamma^+_0 of the trefoil open at the centre -> attach u_1 (weight 7), open at u_1
mp.mp.dps = 40
q, t = mp.mpf('0.05'), mp.mpf('0.7')
Dt = 6
km = kernel(q, t, Dt)
b0, e0, _ = gamma_plus(2, 3, 0)
phi0, d0 = Phi_open(b0, e0, 0, q, t, Dt, km)
b1, e1, l1 = gamma_plus(2, 3, 1)
phi1, d1 = Phi_open(b1, e1, l1[2][0], q, t, Dt, km)
rhoN = smul([mp.mpf(1), mp.mpf(-1)], sinv(Rser(q, t, Dt), Dt), Dt)
Uphi0 = Uop(phi0, int(d0), q, t, km, rhoN, Dt)
dev = max(abs(Uphi0[M] - phi1[M]) for M in range(Dt + 1))
check("[OPEN] Phi_{Gamma',u_1} = U_1 Phi_{Gamma,v} (trefoil, through Y^6, direct sums)", dev < mp.mpf(10)**(-30) and d0 == 1 and d1 == 1,
      "max dev. %s; delta = %s, %s" % (mp.nstr(dev, 3), d0, d1))

# =====================================================================================================
# [PROP] end to end
cases = [((2, 3), +1, 1), ((2, 3), +1, 2), ((2, 3), +1, 3), ((2, 5), +1, 1), ((2, 5), +1, 2), ((2, 3), -1, 2), ((2, 3), -1, 3)]
points = [(mp.mpf('0.03'), mp.mpf('0.7')), (mp.mpf('0.04'), mp.mpf('1.9'))]
Dtot_direct = {4: 6, 5: 6, 6: 5, 7: 5, 9: 5, 10: 5}
results = {}
for (q, t) in points:
    km = kernel(q, t, 7)
    flat_cache = {}
    for (rs, sign, k) in cases:
        r, s = rs; g = (r - 1) * (s - 1) // 2
        if sign == +1:
            b, edges, _ = gamma_plus(r, s, k); bf, ef, lf = gamma_plus(r, s, 0); vf = 0; NK = k - 1
        else:
            b, edges, _ = gamma_minus(r, s, k); bf, ef, lf = gamma_minus(r, s, 1); vf = lf[2][-1]; NK = k - 2
        key = (rs, sign)
        Dphi = 6
        if key not in flat_cache:
            flat_cache[key] = Phi_open(bf, ef, vf, q, t, Dphi, km)
        phi, delta = flat_cache[key]
        Dd = Dtot_direct[len(b)]
        Sd, tailmax = S_direct(b, edges, q, t, Dd, km)
        aside, bside, beta0, cn = bailey_side(phi, g, q, t, NK, Dphi)
        dev_b = abs(Sd - bside) / abs(Sd); dev_a = abs(aside - bside) / abs(Sd)
        name = "T(%d,%d)%s k=%d" % (r, s, "+" if sign > 0 else "-", k)
        check("[PROP] %s at (q,t)=(%s,%s): plumbing S = Bailey form" % (name, mp.nstr(q, 2), mp.nstr(t, 2)),
              dev_b < mp.mpf(10)**(-20) and dev_a < mp.mpf(10)**(-25) and delta == 2 * g - 1 and abs(cn[0] - 1) < mp.mpf(10)**(-35),
              "S = %s, rel. dev. %s (alpha side %s), truncation tail %s" % (mp.nstr(Sd, 15), mp.nstr(dev_b, 3), mp.nstr(dev_a, 3), mp.nstr(tailmax, 3)))
        results[(name, q)] = (Sd, phi, g, NK)
        # trefoil +: the seed of Theorem thm:bailey
        if rs == (2, 3) and sign == +1 and k == 1:
            dev = max(abs(beta0[m] - 1 / poch(q, 2 * m, q)) for m in range(Dphi + 1))
            check("[PROP] T(2,3)+: beta^(0)_m = 1/(q;q)_{2m}, m <= 6 (B.3.2(iii), consistency)", dev < mp.mpf(10)**(-25), "max dev. %s" % mp.nstr(dev, 3))
        if rs == (2, 3) and sign == -1 and k == 2:
            # informational: the seed of Conjecture conj:minus, two chain steps
            seed = [t**(-m) * q**(m * m - m) / poch(q, 2 * m, q) for m in range(Dphi + 1)]
            aB = q * t
            for _ in range(1):
                seed = [sum(aB**rr * q**(rr * rr) * seed[rr] / poch(q, m - rr, q) for rr in range(m + 1)) for m in range(Dphi + 1)]
            dev = max(abs(beta0[m] - seed[m]) for m in range(Dphi + 1))
            REP.note("T(2,3), one chain step of the conjectured seed of conj:minus, m <= %d: max dev. %s (a conjecture, not a proof)" % (Dphi, mp.nstr(dev, 3)))

# negative controls on two cases
for (name, q0) in (("T(2,3)+ k=2", points[0][0]), ("T(2,5)+ k=2", points[0][0])):
    q, t = points[0]
    Sd, phi, g, NK = results[(name, q0)]
    a1, b1_, _, _ = bailey_side(phi, g, q, t, NK, 6, wrong_a=True)
    control("[NC] %s with a = (qt)^{2g}" % name, abs(Sd - b1_) / abs(Sd) > mp.mpf(10)**(-30), "rel. dev. %s" % mp.nstr(abs(Sd - b1_) / abs(Sd), 3))
    a2, b2_, _, _ = bailey_side(phi, g, q, t, NK, 6, extra_step=1)
    control("[NC] %s with one chain step too many" % name, abs(Sd - b2_) / abs(Sd) > mp.mpf(10)**(-30), "rel. dev. %s" % mp.nstr(abs(Sd - b2_) / abs(Sd), 3))
q, t = points[0]
Sd, phi, g, NK = results[("T(2,5)+ k=2", q)]
_, b3_, _, _ = bailey_side(phi, g, q, t, NK, 6, outer_a=True)
control("[NC] T(2,5)+ k=2 with (a;q)_m in place of (qt;q)_m", abs(Sd - b3_) / abs(Sd) > mp.mpf(10)**(-30), "rel. dev. %s" % mp.nstr(abs(Sd - b3_) / abs(Sd), 3))

print("")
sys.exit(0 if REP.finish() else 1)
