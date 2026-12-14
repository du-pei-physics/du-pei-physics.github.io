"""The radial limit at t = q (details B.6: Proposition prop:finite and the comparison eq:star).

S(q,t) = sum_m (-1)^m q^{m(m+1)/2} (qt;q)_m/(q;q)_{2m};  a_m = (-1)^m q^{m(m+1)/2} (q;q)_m/(q;q)_{2m};
H_s = sum_m a_m q^{sm}.  Checks:

  [HREC]   H_s + (1+q^{s+1})H_{s+1} - q^{-1}(H_{s+2}+H_{s+3}) = 2(1-q^{-1}), s = -4..3,
           exactly through q^(Q-6) (Laurent series, integer coefficients);
  [SQQ]    S(q,q) = ((1+q)H_0 - q^2 C)/(1-q) - 2q, C = H_{-2} + (1+q^{-1})H_{-1}, and equals
           the direct expansion of the sum through q^Q;
  [RAD]    the radial limit (Richardson extrapolation in epsilon of the theta-type form at
           q = zeta e^{-epsilon}) equals R(zeta) of eq:finite for N = 2..NMAX;
  [STAR]   eq:star: Z^AS_K(Sigma(2,3,7); b=2) from the closed forms of the b = 2 data equals
           -i zeta^10 R(zeta)/(2(1-zeta^2)(1-zeta^3)), K = 1..KMAX, 30 digits;
  [NC]     zeta^9 in place of zeta^10, and the half-period sum without the factor 1/2,
           do not reproduce the right sides.

Quick mode: Q = 120, NMAX = 8, KMAX = 20.  Full mode: Q = 200, NMAX = 12, KMAX = 60.
"""

import sys
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from common import Report, full

FULL = full(sys.argv)
Q = 200 if FULL else 120
NMAX = 16 if FULL else 8
KMAX = 60 if FULL else 20
REP = Report("Section B.6 (Proposition prop:finite and eq:star)")

PROVES = {
    "HREC": "the three-term recursion for H_s holds exactly through q^(Q-6) for s = -4..3",
    "SQQ": "S(q,q) equals the displayed combination of H_0, H_-1, H_-2 and the direct expansion of the sum, through q^Q",
    "RAD": "the Richardson-extrapolated radial limit of the theta-type form equals R(zeta) of eq:finite",
    "STAR": "eq:star holds with the closed-form b = 2 data, Z^AS_K = -i zeta^10 R(zeta)/(2(1-zeta^2)(1-zeta^3))",
    "NC": "the control fails as required, so eq:star is sensitive to the exponent and to the half-period factor",
}
DOES_NOT = {
    "HREC": "a truncation at q^Q, not a proof of the recursion",
    "SQQ": "a truncation; it verifies the algebra of B.6.2, not its convergence",
    "RAD": "a numerical extrapolation at N <= NMAX; it does not prove eq:finite",
    "STAR": "numerical at K <= KMAX and one normalisation of S and T; a proof of eq:star for all K is open",
    "NC": "controls only; they do not establish the positive statement",
}


def check(cond, name, tag):
    REP.check(bool(cond), name, PROVES[tag], DOES_NOT[tag])


# Laurent series in q: dict exponent -> integer, truncated at exponent Q
def lmul(a, b, Qm=Q):
    c = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= Qm:
                c[i + j] = c.get(i + j, 0) + x * y
    return {k: v for k, v in c.items() if v}


def ladd(*ps):
    c = {}
    for p in ps:
        for k, v in p.items():
            c[k] = c.get(k, 0) + v
    return {k: v for k, v in c.items() if v}


def lscale(a, c, sh=0, Qm=Q):
    return {k + sh: v * c for k, v in a.items() if k + sh <= Qm and v * c}


def inv_poch_series(lo, m, Qm=Q):
    s = [0] * (Qm + 1)
    s[0] = 1
    for i in range(lo, lo + m):
        for e in range(i, Qm + 1):
            s[e] += s[e - i]
    return {e: v for e, v in enumerate(s) if v}


def poch_poly(lo, m):
    p = {0: 1}
    for i in range(lo, lo + m):
        p = lmul(p, {0: 1, i: -1}, 10 ** 9)
    return p


def H(s, Qm=Q):
    out = {}
    m = 0
    while True:
        base = m * (m + 1) // 2 + s * m
        if m > abs(s) + 1 and base > Qm:
            break
        if base <= Qm:
            out = ladd(out, lscale(inv_poch_series(m + 1, m, Qm - base), (-1) ** m, base, Qm))
        m += 1
    return out


Hs = {s: H(s) for s in range(-4, 7)}
good = True
for s in range(-4, 4):
    lhs = ladd(Hs[s], Hs[s + 1], lscale(Hs[s + 1], 1, s + 1), lscale(Hs[s + 2], -1, -1),
               lscale(Hs[s + 3], -1, -1))
    lhs = {k: v for k, v in lhs.items() if k <= Q - 6}
    if lhs != {0: 2, -1: -2}:
        good = False
check(good, "[HREC] H_s + (1+q^(s+1))H_(s+1) - q^-1(H_(s+2)+H_(s+3)) = 2(1-q^-1), s = -4..3, through q^%d" % (Q - 6), "HREC")

geo = {e: 1 for e in range(0, Q + 1)}
Sqq = lmul(ladd(Hs[0], lscale(Hs[1], -1, 1)), geo)
direct = {}
m = 0
while m * (m + 1) // 2 <= Q:
    base = m * (m + 1) // 2
    term = lmul(poch_poly(2, m), inv_poch_series(1, 2 * m, Q - base), Q - base)
    direct = ladd(direct, lscale(term, (-1) ** m, base))
    m += 1
C = ladd(Hs[-2], Hs[-1], lscale(Hs[-1], 1, -1))
rhs = ladd(lmul(ladd(lscale(Hs[0], 1), lscale(Hs[0], 1, 1), lscale(C, -1, 2)), geo), {1: -2})
rhs = {k: v for k, v in rhs.items() if k <= Q - 3}
check(Sqq == direct and rhs == {k: v for k, v in Sqq.items() if k <= Q - 3},
      "[SQQ] S(q,q) = (H_0 - qH_1)/(1-q) = ((1+q)H_0 - q^2 C)/(1-q) - 2q, C = H_-2 + (1+q^-1)H_-1, through q^%d" % Q,
      "SQQ")


# R(zeta) of eq:finite and the theta-type form whose radial limit it is
def E(d, j):
    return (21 * j * j + j) // 2 if d == 0 else (21 * j * j - 13 * j + 2) // 2


def nd(d, j):
    return 3 * j if d == 0 else 3 * j - 1


def R(N, half=True, Eshift=False):
    z = mp.expjpi(mp.mpf(2) / N)
    tot = mp.mpc(0)
    for d in (0, 1):
        for j in range(d, d + (N if half else 2 * N)):
            n = nd(d, j)
            Ej = E(d, j) if not Eshift else ((21 * j * j - j) // 2 if d == 0 else E(d, j))
            Dn = 1 + z - z ** 3 - z ** (2 * n + 4) - z ** (2 - 2 * n)
            tot += (-1) ** j * z ** Ej * (1 - z ** (2 * n + 1)) * Dn
    return -2 * z + tot / (2 * (1 - z))


def theta_val(qv, eps):
    J = int(mp.sqrt(2 * 200 / (21 * eps))) + 10
    tot = mp.mpc(0)
    q21 = qv ** 21
    for d in (0, 1):
        B0, C0 = (1, 0) if d == 0 else (-13, 2)
        for (e1, c1) in [((0, 0), 1), ((6, 2 * (-d) + 1), -1)]:
            for (e2, c2) in [((0, 0), 1), ((0, 1), 1), ((0, 3), -1), ((6, 2 * (-d) + 4), -1), ((-6, 2 + 2 * d), -1)]:
                B, Cc = B0 + 2 * (e1[0] + e2[0]), C0 + 2 * (e1[1] + e2[1])
                x = qv ** ((21 * d * d + B * d + Cc) // 2)
                r = qv ** (21 * d + (21 + B) // 2)
                s_ = mp.mpc(0)
                sgn = (-1) ** d
                for j in range(d, d + J):
                    s_ += sgn * x
                    x *= r
                    r *= q21
                    sgn = -sgn
                tot += c1 * c2 * s_
    return -2 * qv + tot / (1 - qv)


def radial(N, K=10):
    z = mp.expjpi(mp.mpf(2) / N)
    eps0 = mp.mpf(2) / (21 * N * N)
    eps = [eps0 / 2 ** k for k in range(K)]
    vals = [theta_val(z * mp.exp(-e), e) for e in eps]
    T = [vals]
    for lev in range(1, K):
        prev = T[-1]
        T.append([(2 ** lev * prev[i + 1] - prev[i]) / (2 ** lev - 1) for i in range(len(prev) - 1)])
    return T[-1][0]


mp.mp.dps = 40
worst = mp.mpf(0)
worstNC = mp.inf
for N in range(2, NMAX + 1):
    lim = radial(N)
    r = R(N)
    worst = max(worst, abs(lim - r))
    worstNC = min(worstNC, abs(lim - (2 * r + 2 * mp.expjpi(mp.mpf(2) / N))))
check(worst < mp.mpf('1e-8'), "[RAD] radial limit of the theta-type form = R(zeta) of eq:finite, N = 2..%d, worst %s" % (NMAX, mp.nstr(worst, 3)), "RAD")
check(worstNC > mp.mpf('1e-3'), "[NC] half-period sum without the factor 1/2 does not give R(zeta), smallest deviation %s" % mp.nstr(worstNC, 3), "NC")


# eq:star: closed forms of the b = 2 data
def ZB(N):
    K = N - 4
    Qh = mp.expjpi(mp.mpf(1) / N)
    z = Qh ** 2
    d = Qh - 1 / Qh
    br = lambda x: (Qh ** x - Qh ** (-x)) / d
    lam = [k + 2 for k in range(K + 1)]
    g = [br(l + 1) / (br(3) * br(l - 1)) for l in lam]
    T = [z ** (1 - mp.mpf(l * l) / 4) for l in lam]
    St = [[(br(l - 1) * br((l + 1) * m) / br(l + 1) - br((l - 1) * m)) / (br(2) * br(m - 1) * d ** 2)
           for m in lam] for l in lam]
    SS00 = sum(St[0][m] * St[m][0] for m in range(K + 1))
    S00n = 1 / mp.sqrt(SS00)
    S = [[S00n * x for x in row] for row in St]

    def leg(n):
        return [sum(S[0][m] * T[m] ** (-n) * S[m][k] for m in range(K + 1)) for k in range(K + 1)]

    legs = [leg(n) for n in (2, -3, -7)]
    Z = sum(legs[0][k] * legs[1][k] * legs[2][k] / (g[k] * S[0][k]) for k in range(K + 1))
    return Z / S[0][0], SS00


mp.mp.dps = 30


def rhs(N, power=10):
    z = mp.expjpi(mp.mpf(2) / N)
    return -1j * z ** power * R(N) / (2 * (1 - z ** 2) * (1 - z ** 3))


worst = mp.mpf(0)
worstNC = mp.inf
for K in range(1, KMAX + 1):
    N = K + 4
    r = rhs(N)
    z, _ = ZB(N)
    worst = max(worst, abs(r - z) / abs(z))
    worstNC = min(worstNC, abs(rhs(N, 9) - z) / abs(z))
check(worst < mp.mpf('1e-20'), "[STAR] eq:star with the closed-form b = 2 data, K = 1..%d, worst relative deviation %s" % (KMAX, mp.nstr(worst, 3)), "STAR")
check(worstNC > mp.mpf('1e-3'), "[NC] eq:star with zeta^9 in place of zeta^10, smallest relative deviation %s" % mp.nstr(worstNC, 3), "NC")

mp.mp.dps = 30
for K in (1, 2, 3, 10, 30):
    if K <= KMAX:
        N = K + 4
        z, _ = ZB(N)
        REP.note("K = %d: Z^AS = %s" % (K, mp.nstr(z, 12)))

print("")
sys.exit(0 if REP.finish() else 1)
