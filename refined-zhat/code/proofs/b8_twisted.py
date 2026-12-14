"""Exact twisted-sum checks for details B.8.5 (called by b8_sphere.py).

P = p + 2, alpha_r = g_{r-1/2} - g_{r+1/2} with g_l = [w^l] 1/((tqw;q)(tq/w;q)),
alpha^top_s = [w^s] (w^{1/2}-w^{-1/2})(tw;q)(t/w;q).  Polynomials in t of degree <= NT with
Laurent coefficients in y = z^2, exact fractions at three rational q.
"""

from fractions import Fraction as Fr
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
from common import full

from fractions import Fraction as Fr

NT = 10
QS = [Fr(2, 7), Fr(-3, 5), Fr(5, 11)]


# polynomials in t (deg <= NT) with Laurent coefficients in a variable (w or y): dict (a, b) -> Fraction, a = t-degree, b = 2*exponent
def mul(A, B):
    C = {}
    for (a1, b1), c1 in A.items():
        for (a2, b2), c2 in B.items():
            a = a1 + a2
            if a > NT:
                continue
            k = (a, b1 + b2)
            C[k] = C.get(k, 0) + c1 * c2
    return {k: v for k, v in C.items() if v != 0}


def add(A, B, s=1):
    C = dict(A)
    for k, v in B.items():
        C[k] = C.get(k, 0) + s * v
    return {k: v for k, v in C.items() if v != 0}


def scal(A, c):
    return {k: c * v for k, v in A.items() if c * v != 0}


ONE = {(0, 0): Fr(1)}


def lin(c, a, b):
    """1 - c t^a v^(b/2)   (b doubled exponent)"""
    return add(ONE, {(a, b): c}, -1)


def geom(c, a, b):
    """1/(1 - c t^a v^(b/2)), a >= 1, expanded in powers of t"""
    assert a >= 1
    out, term, n = dict(ONE), dict(ONE), 0
    while True:
        n += 1
        if n * a > NT:
            break
        term = mul(term, {(a, b): c})
        out = add(out, term)
    return out


def qp(q, n):
    r = Fr(1)
    for i in range(1, n + 1):
        r *= 1 - q**i
    return r


def poch_factors(q, c, a, b, n, literal=True):
    """(x;q)_n for x = c t^a v^(b/2): returns (list of numerator factors, list of denominator factors) as (c, a, b) triples
    meaning (1 - c t^a v^(b/2)). literal=True: convention (3.44); else the control reading for n < 0."""
    if n >= 0:
        return [(c * q**i, a, b) for i in range(n)], []
    if literal:
        # (x;q)_n = 1/(x q^n;q)_{-n}
        return [], [(c * q**(n + i), a, b) for i in range(-n)]
    return [(c * q**i, a, b) for i in range(-n)], []


def gppv_summand(q, p, m, literal=True):
    """(1/2) CT_y of the (3.43) integrand at monopole number m, y = z^2 (b = doubled y-exponent)."""
    P = p + 2
    num = {(0, 2 * P * m): q**(-m)}
    num = mul(num, lin(q**m, 0, 2))
    num = mul(num, lin(q**m, 0, -2))
    # denominators: (y t q^{1-m};q)_{2m-1}, (t q^{1+m}/y;q)_{-2m-1}, (tq;q)_{-1}
    for (c, a, b, n) in [(q**(1 - m), 1, 2, 2 * m - 1), (q**(1 + m), 1, -2, -2 * m - 1), (q, 1, 0, -1)]:
        nf, df = poch_factors(q, c, a, b, n, literal)
        # (x;q)_n in the denominator: its numerator factors are divided out, its denominator factors multiply
        for (cc, aa, bb) in nf:
            num = mul(num, geom(cc, aa, bb))
        for (cc, aa, bb) in df:
            num = mul(num, lin(cc, aa, bb))
    ct = {}
    for (a, b), v in num.items():
        if b == 0:
            ct[a] = ct.get(a, 0) + v
    return {a: v / 2 for a, v in ct.items() if v != 0}


def tpoly(D):
    return {a: v for a, v in D.items() if v != 0}


def tmul(A, B):
    C = {}
    for a1, c1 in A.items():
        for a2, c2 in B.items():
            if a1 + a2 <= NT:
                C[a1 + a2] = C.get(a1 + a2, 0) + c1 * c2
    return tpoly(C)


def tadd(A, B, s=1):
    C = dict(A)
    for a, v in B.items():
        C[a] = C.get(a, 0) + s * v
    return tpoly(C)


def T_def(q, p, k):
    """q^{-Pk^2} sum_r q^{2kr} alpha_r alpha^top_{r-Pk} through t^NT; indices r half-integers stored as R = 2r (odd)."""
    P = p + 2

    def g(l):
        l = abs(l)
        out = {}
        j = 0
        while 2 * j + l <= NT:
            out[2 * j + l] = out.get(2 * j + l, 0) + q**(2 * j + l) / (qp(q, j) * qp(q, j + l))
            j += 1
        return tpoly(out)

    def e(i):
        return (-1)**i * q**(i * (i - 1) // 2) / qp(q, i)

    def h(l):  # [w^l] (tw;q)(t/w;q) = sum_{i - i' = l} e_i e_i' t^{i+i'}
        out = {}
        for ip in range(0, NT + 1):
            i = ip + l
            if i < 0 or i + ip > NT:
                continue
            out[i + ip] = out.get(i + ip, 0) + e(i) * e(ip)
        return tpoly(out)

    def alpha(R):
        return tadd(g((R - 1) // 2), g((R + 1) // 2), -1)

    def alpha_top(S):
        return tadd(h((S - 1) // 2), h((S + 1) // 2), -1)

    tot = {}
    for R in range(-(2 * NT + 3), 2 * NT + 4, 2):
        S = R - 2 * P * k
        if abs(S) > 2 * NT + 3:
            continue
        a = alpha(R)
        if not a:
            continue
        b = alpha_top(S)
        if not b:
            continue
        fac = q**(-P * k * k) * q**(k * R)   # q^{2kr} = q^{kR}
        tot = tadd(tot, {d: fac * v for d, v in tmul(a, b).items()})
    return tot


def T_page(q, p, k):
    P = p + 2
    if k == 0:
        F = mul(mul(lin(1, 0, 2), lin(1, 0, -2)), mul(lin(1, 1, 2), lin(1, 1, -2)))
        return tpoly({a: v for (a, b), v in F.items() if b == 0})
    assert k >= 1
    pref = {(0, 2): q**k, (0, 0): -(q**k) - q**(-k), (0, -2): q**(-k)}
    F = pref
    for i in range(2 * k + 1):
        F = mul(F, lin(q**i, 1, 2))
    for i in range(2 * k - 1):
        F = mul(F, geom(q**(1 - 2 * k + i), 1, -2))
    return tpoly({a: -q**(-P * k * k) * v for (a, b), v in F.items() if b == 2 * P * k})


def page_values(q, p, k):
    if k == 0:
        return {0: Fr(2), 1: Fr(2), 2: Fr(2)}
    if p * abs(k) >= 3:
        return {}
    if p == 2 and abs(k) == 1:
        return {3: Fr(1)}
    if p == 1 and abs(k) == 2:
        return {5: Fr(1)}
    if p == 1 and abs(k) == 1:
        return tpoly({2: -(1 / q + 1 + q), 3: -(q + 1 / q), 4: Fr(1)})
    raise ValueError


def target(q, p):
    if p == 1:
        F = {0: Fr(1)}
        for i in range(3):
            F = tmul(F, {0: Fr(1), 2: -q**(i - 1)})
        return F
    if p == 2:
        return {0: Fr(1), 4: Fr(-1)}
    return {0: Fr(1), 3: Fr(-1)}


PROVES = {
    "DEF": "T^top_k computed from the series of B.8.5 equals the page's closed expression, and T^top_-k = T^top_k",
    "VAL": "the values T^top_0 = 2(1+t+t^2), T^top_1 = t^3 (p=2) or -t^2(1/q+1+q)-t^3(q+1/q)+t^4 (p=1), T^top_2 = t^5 and T^top_k = 0 for pk >= 3 hold",
    "GPPV": "the summand of [GPPV, (3.43)] read with (3.44) equals (1/2)(1-t)T^top_m for m = -3..3",
    "SUM": "the sum of the (3.43) summands equals (t^2/q;q)_3 (p=1), 1-t^4 (p=2) and 1-t^3 (p>=3)",
    "NC": "the control (x;q)_n for n < 0 read as a product) fails as required",
}
DOES_NOT = {
    "DEF": "p <= 4, k <= 3, three rational q, through t^10; not a proof of the closed expression",
    "VAL": "the same finite range; it checks the printed values, not their derivation",
    "GPPV": "a literal reading of (3.43) at finitely many p and q; the prefactor convention is the one stated on the page",
    "SUM": "p <= 4 and three rational q through t^10; not the general twisted sum",
    "NC": "a control only; it does not establish the positive statement",
}
import sys
from common import full
QS = QS[:3] if full(sys.argv) else QS[:2]
PMax = 4 if full(sys.argv) else 3


def report(tag, cond, msg):
    REP.check(bool(cond), "[%s] %s" % (tag, msg), PROVES[tag], DOES_NOT[tag])


REP = None


def main(rep):
    global REP
    REP = rep
    ok_def = ok_val = ok_g = ok_sum = True
    n_def = n_g = 0
    for q in QS:
        for p in range(1, PMax + 1):
            Td = {k: T_def(q, p, k) for k in range(-3, 4)}
            for k in range(0, 4):
                Tp = T_page(q, p, k)
                if Td[k] != Tp or Td[-k] != Td[k]:
                    ok_def = False
                n_def += 1
                if Tp != page_values(q, p, k):
                    ok_val = False
            tot = {}
            for m in range(-3, 4):
                G = gppv_summand(q, p, m)
                want = tpoly({a: v / 2 for a, v in tmul({0: Fr(1), 1: Fr(-1)}, Td[m]).items()})
                if G != want:
                    ok_g = False
                n_g += 1
                tot = tadd(tot, G)
            if tot != target(q, p):
                ok_sum = False
    report("DEF", ok_def, "T^top_k from the series of B.8.5 = the page's closed expression, T^top_-k = T^top_k: p = 1..%d, k = 0..3, %d values of q, through t^%d (%d cases)" % (PMax, len(QS), NT, n_def))
    report("VAL", ok_val, "the page's values T^top_0 = 2(1+t+t^2); p=2: T_1 = t^3; p=1: T_1 = -t^2(1/q+1+q) - t^3(q+1/q) + t^4, T_2 = t^5; T_k = 0 for pk >= 3")
    report("GPPV", ok_g, "(1/2) CT_y of the (3.43) integrand at m, with (3.44), expanded in t = (1/2)(1-t)T^top_m: m = -3..3, p = 1..%d (%d cases)" % (PMax, n_g))
    report("SUM", ok_sum, "(1/2) sum_{|m|<=3} of the (3.43) summands = (t^2/q;q)_3 (p=1), 1-t^4 (p=2), 1-t^3 (p=3), through t^%d" % NT)
    q = QS[0]
    G0 = gppv_summand(q, 3, 0, literal=False)
    report("NC", G0 != gppv_summand(q, 3, 0), "control: (x;q)_n for n<0 read as a product: the m = 0 summand becomes %s (not 1 - t^3)" % dict(sorted(G0.items())))
