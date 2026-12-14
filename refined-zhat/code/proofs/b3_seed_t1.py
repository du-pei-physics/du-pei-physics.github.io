"""The seed identity of the left-handed trefoil at t = 1 (details B.3.5 and B.3.6).

The left-handed trefoil is the open tree Gamma^- = [-2; -2, -2, (-3, -2)] of B.3.3, with the
open vertex at the end e of its third leg.  At t = 1 the open series Phi^-(Y) is computed from
the definition (the exact q-series of qseries.py, truncated at q^PREC and Y^MM) and compared with

  [CLOSED]  Phi^-(Y) = sum_{j>=0, e1,e2 in {0,1}} (-1)^{e1+e2} q^Q Y^{6j+3e1+2e2},
            Q = 30j^2+5j+e1(30j+10)+e2(20j+5)+10 e1 e2,
            = sum_{r in Z} (-1)^r q^{5r(3r+1)/2} Y^{nu(r)},  nu(r) = 3r (r>=0), -3r-1 (r<0);

  [SEED1]   the Harish-Chandra components c_n = [Y^n] Phi^- give the seed
            beta^(0)_m = B_m := sum_{n>=0} c_n q^{(n+1)m}, and the alpha side is
            alpha_n = q^{n^2+n} alpha^c_n with alpha^c the Bailey pair of B.3.2 relative to q;

  [MSZ]     the Mc Laughlin-Sills-Zimmer pair sgen35 relative to q and its limit e -> 0
            (the pair used to identify alpha^c), exactly.

Negative controls: the closed form with q^{r(3r+1)/2} in place of q^{5r(3r+1)/2}; c_1 != 0 at
t = 2/3 (the vanishing is special to t = 1); the limit without the factors (1-q^{6r+-1})/(1-q).

Quick mode: MM = 12, two rational q, no q-series modulo q^150.  Full mode: MM = 20 and the
q-series check modulo q^150 (about one minute).
"""

import sys
import time
from fractions import Fraction as Fr

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from common import Report, full
from qseries import Ser, Ctx, gamma_flat, open_series, hc_components, seed_from_c, claimed_minus_seed

FULL = full(sys.argv)
MM = 20 if FULL else 12
PREC = 150
REP = Report("Section B.3.5-B.3.6 (seed identity at t = 1)")
T0 = time.time()


def check(cond, name, proves, does_not):
    REP.check(cond, name, proves, does_not)


def control(failed, name, proves, does_not):
    REP.check(failed, name, "control fails as required: " + proves, does_not)


T, e = gamma_flat(2, 3, True)
Ci = [[int(x) for x in row] for row in T.Cinv]
c = 0
l1 = [u for u in T.nbr[c] if T.deg(u) == 1][0]
leg2 = [u for u in T.nbr[c] if T.deg(u) == 2 and any(T.deg(x) == 1 for x in T.nbr[u] if x != c)]
mid = [u for u in leg2 if Ci[e][[x for x in T.nbr[u] if x != c][0]] == 2][0]
l2 = [x for x in T.nbr[mid] if x != c][0]
dop = [T.deg(u) + (1 if u == e else 0) for u in range(T.n)]
dt = [d - 2 for d in dop]
Cdt = [sum(Ci[x][u] * dt[u] for u in range(T.n)) for x in range(T.n)]
vals = (Ci[c][c], Ci[c][l1], Ci[c][l2], Ci[l1][l1], Ci[l2][l2], Ci[l1][l2],
        Ci[e][c], Ci[e][l1], Ci[e][l2], Cdt[c], Cdt[l1], Cdt[l2])
check(vals == (30, 15, 10, 8, 4, 5, 6, 3, 2, 5, 2, 1),
      "[E8] inverse Cartan entries and (C^-1 dt)_c,l1,l2 = (30,15,10,8,4,5,6,3,2; 5,2,1)",
      "the inverse Cartan matrix and the t-exponents of the E8-shaped open tree are the integers used in the proof",
      "it identifies the tree, not the seed identity")
check([u for u in range(T.n) if dt[u] != 0] == sorted([c, l1, l2]) and dt[c] == 1
      and dt[l1] == dt[l2] == -1,
      "[E8] support of dt: +1 at the centre, -1 at the two other leaves, 0 elsewhere",
      "the t-exponent vector dt has the support stated in the proof",
      "nothing beyond this tree")


def closed_coeffs(qpow, Mmax, five=5):
    """sum_{r in Z} (-1)^r q^{five r(3r+1)/2} Y^nu(r), as Taylor coefficients."""
    out = [0] * (Mmax + 1)
    for r in range(-Mmax, Mmax + 1):
        n = 3 * r if r >= 0 else -3 * r - 1
        if n <= Mmax:
            out[n] = out[n] + (1 if r % 2 == 0 else -1) * qpow(five * r * (3 * r + 1) // 2)
    return out


def lattice_coeffs(qpow, Mmax):
    out = [0] * (Mmax + 1)
    for j in range(Mmax + 1):
        for e1 in (0, 1):
            for e2 in (0, 1):
                n = 6 * j + 3 * e1 + 2 * e2
                if n <= Mmax:
                    Q = 30 * j * j + 5 * j + e1 * (30 * j + 10) + e2 * (20 * j + 5) + 10 * e1 * e2
                    out[n] = out[n] + (-1) ** (e1 + e2) * qpow(Q)
    return out


# exact at rational q, t = 1
for q in (Fr(2, 11), Fr(-5, 13)):
    ctx = Ctx(q, Fr(1))
    t1 = time.time()
    Phi = open_series(ctx, T, e, MM)
    cl = closed_coeffs(lambda k: q ** k, MM)
    la = lattice_coeffs(lambda k: q ** k, MM)
    check(list(Phi) == la == cl,
          "[CLOSED] t = 1, q = %s: [Y^M]Phi^- = lattice form = pentagonal form, M <= %d" % (q, MM),
          "the open series of the tree at t = 1 equals both closed forms of B.3.6 through Y^%d" % MM,
          "a truncation at Y^%d and one rational q; not a proof of the closed form for all q" % MM)
    bad = closed_coeffs(lambda k: q ** k, MM, five=1)
    control(list(Phi) != bad,
            "[NC] closed form with q^{r(3r+1)/2} in place of q^{5r(3r+1)/2}, q = %s" % q,
            "the five in the exponent is needed",
            "a wrong exponent fails at this q, which only shows the check has discriminating power")

    A = ctx.Q(1)
    cc = hc_components(ctx, Phi, A)
    check(list(cc) == list(Phi),
          "[SEED1] t = 1, q = %s: c_n = [Y^n]Phi^- (F = 1 at t = 1), n <= %d" % (q, MM),
          "the Harish-Chandra components of the open series at t = 1 are its Taylor coefficients",
          "nothing beyond n = %d" % MM)
    al, be = seed_from_c(ctx, cc, A)
    B = claimed_minus_seed(ctx, MM)
    check(list(be) == list(B),
          "[SEED1] t = 1, q = %s: beta^(0)_m = B_m, m <= %d" % (q, MM),
          "the seed produced by the Bailey transform equals the claimed left-handed seed B_m through m = %d" % MM,
          "a truncation at m = %d and one rational q; not the general identity" % MM)

    def alc(n):
        r, k = divmod(n, 3)
        if k == 0:
            return q ** (3 * r * r - 2 * r) * (1 - q ** (6 * r + 1)) / (1 - q)
        if k == 1:
            return Fr(0)
        r = r + 1
        return -q ** (3 * r * r - 4 * r + 1) * (1 - q ** (6 * r - 1)) / (1 - q)

    check(all(al[n] == q ** (n * n + n) * alc(n) for n in range(MM + 1)),
          "[SEED1] t = 1, q = %s: alpha_n = q^{n^2+n} alpha^c_n, n <= %d" % (q, MM),
          "the alpha side at t = 1 is q^{n^2+n} times the alpha side of the Bailey pair of B.3.2",
          "nothing beyond n = %d" % MM)

if FULL:
    Ser.PREC = PREC
    qs = Ser.mono(1)
    ctx = Ctx(qs, Fr(1))
    t1 = time.time()
    Phi = open_series(ctx, T, e, 14, qcut=PREC)
    cl = closed_coeffs(lambda k: Ser.mono(k), 14)
    ok = all((Phi[n] - cl[n]).iszero() and Phi[n].prec >= PREC for n in range(15))
    check(ok,
          "[CLOSED] t = 1, q-series mod q^%d: [Y^M]Phi^- = sum (-1)^r q^{5r(3r+1)/2} [nu(r) = M], M <= 14" % PREC,
          "the closed form holds as an identity of q-series modulo q^%d, not merely at rational q" % PREC,
          "it is still truncated in q and in Y (M <= 14)")

# generic t control: c_1 != 0
ctx = Ctx(Fr(2, 11), Fr(2, 3))
Phi = open_series(ctx, T, e, 4)
cc = hc_components(ctx, Phi, ctx.Q(1))
control(cc[1] != 0,
        "[NC] at t = 2/3, q = 2/11: c_1 = 0 (vanishing only at t = 1)",
        "the coefficient c_1 does not vanish away from t = 1, so the t = 1 identity is not generic",
        "one point (q,t) only")


# the Mc Laughlin-Sills-Zimmer pair sgen35, relative to a = q
def poch(x, q, n, step=1):
    p = Fr(1)
    for i in range(n):
        p *= 1 - x * q ** (step * i)
    return p


ok = True
for (q, ee) in ((Fr(2, 7), Fr(3, 5)), (Fr(-3, 11), Fr(7, 2))):
    a = q

    def al(n):
        r, k = divmod(n, 3)
        if k == 0:
            return (-1) ** r * (1 - q ** (6 * r + 1)) / (1 - q) * q ** Fr(9 * r * r + r, 2) * poch(ee, q, r, 3) / (
                poch(q ** 4 / ee, q, r, 3) * ee ** r)
        if k == 1:
            return Fr(0)
        r = r + 1
        return (-1) ** (r + 1) * (1 - q ** (6 * r - 1)) / (1 - q) * q ** (Fr(9 * r * r - 5 * r, 2) + 1) * poch(ee / q, q, r, 3) / (
            poch(q ** 3 / ee, q, r, 3) * ee ** r)

    for n in range(15):
        lhs = sum(al(k) / (poch(q, q, n - k) * poch(a * q, q, n + k)) for k in range(n + 1))
        rhs = poch(q * q / ee, q, n, 3) / (poch(q, q, 2 * n) * poch(q * q / ee, q, n))
        if lhs != rhs:
            ok = False
check(ok,
      "[MSZ] the pair sgen35 relative to a = q at (q,e) = (2/7,3/5), (-3/11,7/2), n <= 14 (exact)",
      "the Mc Laughlin-Sills-Zimmer pair sgen35 is a Bailey pair relative to q at the two tested points",
      "two rational (q,e) and n <= 14; the citation of the pair is not re-derived")

ok = True
okNC = True
for q in (Fr(2, 7), Fr(-3, 11), Fr(5, 3)):
    def alc(n, fac=True):
        r, k = divmod(n, 3)
        if k == 0:
            return q ** (3 * r * r - 2 * r) * ((1 - q ** (6 * r + 1)) / (1 - q) if fac else 1)
        if k == 1:
            return Fr(0)
        r = r + 1
        return -q ** (3 * r * r - 4 * r + 1) * ((1 - q ** (6 * r - 1)) / (1 - q) if fac else 1)

    for n in range(31):
        rhs = q ** (n * n - n) / poch(q, q, 2 * n)
        lhs = sum(alc(k) / (poch(q, q, n - k) * poch(q * q, q, n + k)) for k in range(n + 1))
        if lhs != rhs:
            ok = False
        if n >= 2 and sum(alc(k, False) / (poch(q, q, n - k) * poch(q * q, q, n + k)) for k in range(n + 1)) != rhs:
            okNC = False
check(ok,
      "[MSZ] limit e -> 0: alpha^c relative to q has beta_n = q^{n^2-n}/(q;q)_{2n}, n <= 30, q = 2/7,-3/11,5/3",
      "the e -> 0 limit of sgen35 is the Bailey pair used for alpha^c, through n = 30 at three rational q",
      "a limit taken termwise and checked at three points; not a proof of the limit")
control(not okNC,
        "[NC] the limit without the factors (1-q^{6r+-1})/(1-q) is not a Bailey pair for this beta",
        "the factors (1-q^{6r+-1})/(1-q) are necessary",
        "a mismatch for some n in 2..30, not a structural statement")

print("")
sys.exit(0 if REP.finish() else 1)
