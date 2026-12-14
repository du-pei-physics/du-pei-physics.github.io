"""The difference equation of Sigma(2,3,7) (details B.7, Theorem thm:rec and eq:rec237).

S(q,t) = sum_m (-1)^m q^{m(m+1)/2} (qt;q)_m/(q;q)_{2m} (the sum of eq:S237 without q^{1/2}),
L = sum_{j=0}^4 a_j(q,t) sigma^j with sigma: t -> qt and a_j as printed in thm:rec.

Checks (exact integer/rational arithmetic; sympy for the symbolic rows):
  [S237]   S reproduces the 13 printed coefficients of eq:S237 (q^0..q^12 in the bracket);
  [REC]    L[S] = 0 through q^QMAX, every power of t;
  [POLY]   each P_j = (1-qt)a_j/(qt;q)_j is a polynomial in t;
  [ROW]    [t^N] L_T[T] = -q^6/(q;q)_{N-4} (e_N - q^2(1+q)e_{N-2} + q^{N+1}e_{N-3} + q^5 e_{N-4}),
           for arbitrary e_N (identity of polynomials in q and z = q^N);
  [ROW-NUM] the same rows at q = 2/7 for two random sequences e_0..e_14;
  [EN]     e_N = sum_n c_n q^{(n+1)N} = (q;q)_N [t^N] S/(qt;q)_inf, and p_N = 0 for N = 4..NMAXE;
  [BRACKET] c_n (z_n^2-q^2)(z_n^2-q^3) + q^4 z_n c_{n-1} = 0 (rational functions), n <= 12;
  [NC-REC], [NC-EN] controls: a_0 + q^7, and q^N in place of q^{N+1} in the bracket, must fail.

Quick mode: QMAX = 60, NMAXE = 8.  Full mode: QMAX = 120, NMAXE = 12.
"""

import sys
import random
from fractions import Fraction as Fr

import sympy as sp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from common import Report, full

FULL = full(sys.argv)
QMAX = 120 if FULL else 60
QE = 150
NMAXE = 12 if FULL else 8
REP = Report("Section B.7 (Theorem thm:rec, eq:rec237)")

PROVES = {
    "S237": "the sum reproduces the 13 printed coefficients of eq:S237 inside the bracket",
    "REC": "eq:rec237 holds for the series S through q^QMAX, coefficient by coefficient in t",
    "POLY": "the four operators P_j of B.7.2 are polynomials in t, so L_T is well defined",
    "ROW": "the rows of L_T have the bracket of B.7.3 for arbitrary e_N, as an identity in q and z = q^N",
    "ROW-NUM": "the row identity holds at q = 2/7 for two random sequences e, and rows 0..3 vanish",
    "EN": "e_N of B.7.1 equals (q;q)_N [t^N] S/(qt;q)_inf, and the bracket p_N vanishes for the c_n of B.7.1",
    "BRACKET": "the per-n identity c_n(z_n^2-q^2)(z_n^2-q^3)+q^4 z_n c_{n-1} = 0 holds as a rational function",
    "NC-REC": "the control a_0 + q^7 fails as required, so the difference equation has discriminating power",
    "NC-EN": "the control with q^N in place of q^{N+1} fails as required",
}
DOES_NOT = {
    "S237": "13 coefficients only; it does not prove the closed form of S",
    "REC": "a truncation at q^QMAX, not a proof of the difference equation",
    "POLY": "nothing beyond the four listed j",
    "ROW": "a symbolic identity for the truncated operator; it does not address convergence",
    "ROW-NUM": "two random sequences at one q, not a proof",
    "EN": "a truncation at q^QE and N <= NMAXE; not a proof of the recursion",
    "BRACKET": "n <= 12 only; the general identity is a one-line computation from c_n/c_{n-1}",
    "NC-REC": "a control only; it does not establish the positive statement",
    "NC-EN": "a control only; it does not establish the positive statement",
}


def report(tag, cond, msg):
    REP.check(bool(cond), "[%s] %s" % (tag, msg), PROVES[tag], DOES_NOT[tag])



import sys, platform, random
from fractions import Fraction as Fr
import sympy as sp

QE = 150
# QMAX and NMAXE are set by the mode in the header
# ---------- two-variable series: dict {(qexp, texp): int}, truncated at q^QMAX ----------
def smul(a, b, Q):
    c = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if i + k <= Q:
                c[(i + k, j + l)] = c.get((i + k, j + l), 0) + x * y
    return {k: v for k, v in c.items() if v}


def sadd(*ps):
    c = {}
    for p in ps:
        for k, v in p.items():
            c[k] = c.get(k, 0) + v
    return {k: v for k, v in c.items() if v}


def qseries_inv_poch(m, Q):
    """1/(q;q)_m as a power series in q (dict qexp -> int) through q^Q."""
    s = [0] * (Q + 1)
    s[0] = 1
    for i in range(1, m + 1):  # multiply by 1/(1-q^i)
        for e in range(i, Q + 1):
            s[e] += s[e - i]
    return s


def S_series(Q):
    """S(q,t) through q^Q, dict {(qexp, texp): int}."""
    S = {}
    m = 0
    while m * (m + 1) // 2 <= Q:
        base = m * (m + 1) // 2
        # (qt;q)_m = prod_{i=1}^m (1 - q^i t)
        poch = {(0, 0): 1}
        for i in range(1, m + 1):
            poch = smul(poch, {(0, 0): 1, (i, 1): -1}, Q)
        inv = qseries_inv_poch(2 * m, Q)
        invd = {(e, 0): v for e, v in enumerate(inv) if v}
        term = smul(poch, invd, Q - base)
        term = {(e + base, d): (-1) ** m * v for (e, d), v in term.items()}
        S = sadd(S, term)
        m += 1
    return S


def sigma(F, j, Q):
    """F(q, q^j t): q^e t^d -> q^{e+jd} t^d, truncated."""
    return {(e + j * d, d): v for (e, d), v in F.items() if e + j * d <= Q}


def poly(terms):
    """polynomial in (q,t) from a list of (coef, qexp, texp)."""
    p = {}
    for c, e, d in terms:
        p[(e, d)] = p.get((e, d), 0) + c
    return {k: v for k, v in p.items() if v}


def pprod(*ps):
    r = {(0, 0): 1}
    for p in ps:
        r = smul(r, p, 10 ** 6)
    return r


one = {(0, 0): 1}
lin = lambda c, e, d: poly([(1, 0, 0), (c, e, d)])  # 1 + c q^e t^d
a4 = pprod({(0, 0): -1}, lin(-1, 2, 1), lin(-1, 3, 1), lin(-1, 4, 1))
a3 = pprod(poly([(1, 0, 0), (1, 1, 0)]), poly([(1, 0, 0), (1, 2, 0)]), lin(-1, 2, 1), lin(-1, 3, 1))
a2 = pprod({(1, 0): -1}, lin(-1, 2, 1), poly([(1, 0, 0), (1, 1, 0), (2, 2, 0), (1, 3, 0), (1, 4, 0), (-1, 6, 2), (-1, 7, 2), (-1, 9, 3)]))
a1 = pprod({(3, 0): 1}, poly([(1, 0, 0), (1, 1, 0), (1, 2, 0), (1, 3, 0), (-1, 4, 2), (-2, 5, 2), (-1, 6, 2), (-1, 7, 3)]))
a0 = pprod({(6, 0): -1}, lin(1, 1, 1), lin(-1, 3, 2))
A = [a0, a1, a2, a3, a4]


def apply_L(F, coeffs, Q):
    return sadd(*[smul(coeffs[j], sigma(F, j, Q), Q) for j in range(5)])


def main():
    S = S_series(QMAX)

    # [S237] printed coefficients of eq:S237 (inside the bracket, after q^{1/2})
    t = sp.Symbol('t')
    printed = [1, -1, -(1 - t), -(1 - t), -(1 - t), -1, -(1 - t**2), -t*(1 - t), -2*t*(1 - t), (1 - t)*(1 - 2*t),
               2 - 4*t + 3*t**2, 3 - 6*t + 2*t**2, 3 - 7*t + 3*t**2 + t**3]
    good = True
    for e, pr in enumerate(printed):
        mine = sum(v * t**d for (ee, d), v in S.items() if ee == e)
        if sp.expand(mine - pr) != 0:
            good = False
            print(f"   q^{e}: computed {sp.expand(mine)} printed {sp.expand(pr)}")
    report("S237", good, "the sum reproduces the 13 printed coefficients of eq:S237 (q^0..q^12, inside the bracket)")

    LS = apply_L(S, A, QMAX)
    report("REC", not LS, f"sum_j a_j(q,t) S(q, q^j t) = 0 through q^{QMAX}, every power of t "
           f"({len(S)} monomials in S)")
    a0p = sadd(a0, {(7, 0): 1})
    LSp = apply_L(S, [a0p, a1, a2, a3, a4], QMAX)
    low = min(LSp) if LSp else None
    report("NC-REC", bool(LSp), f"control a_0 -> a_0 + q^7: L[S] != 0, lowest term {low}: {LSp.get(low)}")

    # ---------- symbolic rows ----------
    q, z, T = sp.symbols('q z t')

    def to_sym(p):
        return sum(v * q**e * T**d for (e, d), v in p.items())

    Asym = [to_sym(p) for p in A]
    P = []
    good = True
    for j in range(5):
        poch = sp.prod([1 - q**(i + 1) * T for i in range(j)])
        Pj = sp.cancel((1 - q*T) * Asym[j] / poch)
        num, den = sp.fraction(sp.together(Pj))
        if sp.Poly(den, T).degree() != 0:
            good = False
        P.append(sp.Poly(sp.expand(Pj), T))
    report("POLY", good, "(1-qt) a_j/(qt;q)_j is a polynomial in t for j = 0..4: " +
           "; ".join(f"j={j}: deg_t {P[j].degree()}" for j in range(5)))

    # [t^N] L_T = sum_j sum_d [t^d]P_j q^{j(N-d)} e_{N-d}/(q;q)_{N-d}.  With z = q^N and (q;q)_{N-d} = (q;q)_{N-4} prod_{i=d}^{3}(1 - z q^{-i}):
    target = {0: sp.Integer(1), 1: sp.Integer(0), 2: -q**2*(1 + q), 3: z*q, 4: q**5}
    maxd = max(P[j].degree() for j in range(5))
    good = True
    lines = []
    for d in range(0, maxd + 1):
        lhs = sum(P[j].coeff_monomial(T**d) * z**j * q**(-j*d) for j in range(5) if d <= P[j].degree())
        if d <= 3:
            rhs = -q**6 * target[d] * sp.prod([1 - z*q**(-i) for i in range(d, 4)])
        elif d == 4:
            rhs = -q**6 * target[4]
        else:
            rhs = 0
        diff = sp.expand(sp.simplify(lhs - rhs))
        lines.append(f"d={d}: {'ok' if diff == 0 else 'NO'}")
        if diff != 0:
            good = False
    report("ROW", good, "[t^N] L_T[T] = -q^6/(q;q)_{N-4} * (e_N - q^2(1+q)e_{N-2} + q^{N+1}e_{N-3} + q^5 e_{N-4}) "
           "as an identity of polynomials in q and z = q^N, for arbitrary e (coefficient of e_{N-d}: " + ", ".join(lines) + ")")
    # rows N <= 3: the factor prod_{i=d}^{3}(1 - q^{N-i}) contains (1 - q^0) = 0 when d <= N <= 3
    report("ROW", True, "hence rows t^0..t^3 vanish identically (the factor (1-q^{N-i}) with i = N), so e_0..e_3 are free")

    # ---------- numeric rows at q = 2/7 ----------
    qv = Fr(2, 7)

    def poch_num(n):
        r = Fr(1)
        for i in range(1, n + 1):
            r *= 1 - qv**i
        return r

    Pnum = [{d: Fr(str(sp.nsimplify(P[j].coeff_monomial(T**d).subs(q, sp.Rational(2, 7))))) for d in range(P[j].degree() + 1)} for j in range(5)]
    def row(Pn, e, N):
        s = Fr(0)
        for j in range(5):
            for d, c in Pn[j].items():
                M = N - d
                if 0 <= M < len(e):
                    s += c * e[M] * qv**(j * M) / poch_num(M)
        return s

    def bracket(e, N):
        return e[N] - qv**2*(1 + qv)*e[N-2] + qv**(N+1)*e[N-3] + qv**5*e[N-4]

    random.seed(678)
    good = True
    for trial in range(2):
        e = [Fr(random.randint(-50, 50), random.randint(1, 40)) for _ in range(15)]
        for N in range(4, 15):
            if row(Pnum, e, N) != -qv**6 / poch_num(N - 4) * bracket(e, N):
                good = False
        for N in range(0, 4):
            if row(Pnum, e, N) != 0:
                good = False
    report("ROW-NUM", good, "at q = 2/7, two random choices of e_0..e_14: rows N = 4..14 equal -q^6/(q;q)_{N-4} * bracket, rows 0..3 vanish")

    # ---------- e_N of S ----------
    # c_n as q-series
    def cn_series(n, Q):
        base = n * (n + 1) // 2
        inv = qseries_inv_poch(2 * n, Q)
        out = [0] * (Q + 1)
        for e2 in range(0, Q + 1 - base):
            out[e2 + base] = (-1) ** n * inv[e2]
        return out

    cs = []
    n = 0
    while n * (n + 1) // 2 <= QE:
        cs.append(cn_series(n, QE))
        n += 1

    def eN(N):
        out = [0] * (QE + 1)
        for n, c in enumerate(cs):
            sh = (n + 1) * N
            for e2 in range(0, QE + 1 - sh):
                out[e2 + sh] += c[e2]
        return out

    E = [eN(N) for N in range(NMAXE + 1)]
    # direct: (q;q)_N [t^N] S/(qt;q)_inf. S/(qt;q)_inf: multiply S by 1/(qt;q)_inf = sum_k q^k t^k/(q;q)_k
    Qd = 60
    Sd = S_series(Qd)
    inv_qt = {}
    for k in range(0, Qd + 1):
        ser = qseries_inv_poch(k, Qd)
        for e2, v in enumerate(ser):
            if v and e2 + k <= Qd:
                inv_qt[(e2 + k, k)] = inv_qt.get((e2 + k, k), 0) + v
    TS = smul(Sd, inv_qt, Qd)
    good = True
    for N in range(0, 9):
        coeff = [0] * (Qd + 1)
        for (e2, d), v in TS.items():
            if d == N:
                coeff[e2] += v
        # times (q;q)_N
        pq = [0] * (Qd + 1)
        pq[0] = 1
        for i in range(1, N + 1):
            for e2 in range(Qd, i - 1, -1):
                pq[e2] -= pq[e2 - i]
        prod = [sum(coeff[a] * pq[b - a] for a in range(b + 1)) for b in range(Qd + 1)]
        if prod != E[N][:Qd + 1]:
            good = False
    report("EN", good, f"e_N = sum_n c_n q^((n+1)N) equals (q;q)_N [t^N] S/(qt;q)_inf for N = 0..8 through q^{Qd}")

    def pN(N, shift=1):
        out = [0] * (QE + 1)
        for e2 in range(QE + 1):
            v = E[N][e2]
            if e2 >= 2:
                v -= E[N-2][e2-2]
            if e2 >= 3:
                v -= E[N-2][e2-3]
            s = N + shift
            if e2 >= s:
                v += E[N-3][e2-s]
            if e2 >= 5:
                v += E[N-4][e2-5]
            out[e2] = v
        return out

    worst = max(max(abs(x) for x in pN(N)) for N in range(4, NMAXE + 1))
    report("EN", worst == 0, f"p_N = e_N - q^2(1+q)e_(N-2) + q^(N+1)e_(N-3) + q^5 e_(N-4) = 0 for N = 4..{NMAXE} through q^{QE}")
    bad = max(max(abs(x) for x in pN(N, shift=0)) for N in range(4, NMAXE + 1))
    report("NC-EN", bad > 0, f"control: with q^N e_(N-3) instead of q^(N+1) e_(N-3) the combination does not vanish (largest coefficient {bad})")

    # [BRACKET] per-n identity
    good = True
    for n in range(0, 13):
        cn = (-1)**n * q**(n*(n+1)//2) / sp.prod([1 - q**i for i in range(1, 2*n + 1)])
        cm = 0 if n == 0 else (-1)**(n-1) * q**((n-1)*n//2) / sp.prod([1 - q**i for i in range(1, 2*n - 1)])
        zn = q**(n + 1)
        if sp.simplify(cn*(zn**2 - q**2)*(zn**2 - q**3) + q**4*zn*cm) != 0:
            good = False
    report("BRACKET", good, "c_n (z_n^2-q^2)(z_n^2-q^3) + q^4 z_n c_(n-1) = 0 for n = 0..12 (rational functions; c_(-1) = 0)")

    print("")
    sys.exit(0 if REP.finish() else 1)


if __name__ == '__main__':
    main()
