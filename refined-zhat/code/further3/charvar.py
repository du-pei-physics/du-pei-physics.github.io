"""Section 3.3: the classical curve against the SL(2,C) character variety
(further 3.3.1 and 3.3.2, and the factor c(t) of 3.3.4(a) at t = 1).

The characters are computed from the presentation

    pi_1 Sigma(a1,a2,a3) = <x1,x2,x3,h | h central, x_i^{a_i} h^{b_i} = 1,
                            x1 x2 x3 = h^b >,   b + sum_i b_i/a_i = +-1/(a1a2a3),

independently of the curves: an irreducible SL(2,C) representation sends h to
eps = +-1 and x_i to an element with eigenvalues exp(+-i pi l_i/a_i),
0 < l_i < a_i, (-1)^{l_i} = eps^{b_i}; the triple is fixed by
(eps, tr x1, tr x2, tr x1x2) and is irreducible iff
x^2 + y^2 + z^2 - xyz - 4 != 0.  The Chern-Simons value is
-e^2/(4P) mod 1 with e = sum_i l_i P/a_i, P = a1 a2 a3.

The curve side is the page's table of m_M (3.3.1) and, for the three spheres
whose classical limits are in data/operators/classical_limits.json, the
t = 1 fibre of that public curve after the rescaling Y = y/(1-t)^m that makes
it finite (3.3.1; for Sigma(2,3,13) the fibre is c(1) y m(Y) with
c(1) = -125 = t(t-2)(t^2+2t+2)(t^4+8t^3+14t^2+4t-2) at t = 1, which is the
factor of 3.3.4(a)).
"""
import itertools
import json
import os
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

mp.mp.dps = 60
Y, t, y = sp.symbols("Y t y")

HERE = os.path.dirname(os.path.abspath(__file__))
BUNDLE = os.path.dirname(os.path.dirname(HERE))          # folder containing code/ and data/

# the page's table of 3.3.1: sphere -> (m_M, labels m, n_M)
TABLE = {
    (2, 3, 5): (Y**2 + 3*Y + 1, (1, 7), 2),
    (2, 3, 7): (Y**3 - 4*Y**2 + 3*Y + 1, (1, 5, 11), 3),
    (2, 3, 11): (Y**5 - 3*Y**4 - 3*Y**3 + 15*Y**2 - 10*Y - 1, (1, 5, 7, 13, 19), 5),
    (2, 3, 13): (Y**6 - 3*Y**5 - 6*Y**4 + 17*Y**3 + 5*Y**2 - 14*Y - 1,
                 (1, 5, 7, 11, 17, 23), 6),
    (2, 5, 7): (Y**6 + 6*Y**5 + 4*Y**4 - 17*Y**3 - 6*Y**2 + 10*Y + 1,
                (1, 3, 9, 11, 13, 23), 6),
}
TABLE19 = ((2, 3, 19), Y**9 + 3*Y**8 - 15*Y**7 - 18*Y**6 + 86*Y**5 - 22*Y**4
           - 121*Y**3 + 113*Y**2 - 27*Y - 1, (1, 5, 7, 11, 13, 17, 23, 29, 35), 9)
# the page's discriminants of the trace field (3.3.1, paragraph after the table)
DISC = {(2, 3, 5): 5, (2, 3, 7): 49, (2, 3, 11): 11**4, (2, 3, 13): 13**5,
        (2, 5, 7): 5**3 * 7**4, (2, 3, 19): 19**8}
# the page's SU(2) counts (3.3.2(a))
SU2 = {(2, 3, 5): 2, (2, 3, 7): 2, (2, 3, 11): 4, (2, 3, 13): 4, (2, 5, 7): 4,
       (2, 3, 19): 6}


def seifert_choices(a):
    """all admissible (b, (b_i)) with b + sum b_i/a_i = +-1/(a1 a2 a3)"""
    P = a[0] * a[1] * a[2]
    out = []
    for bs in itertools.product(*[range(1, ai) for ai in a]):
        s = sum(Fr(bi, ai) for bi, ai in zip(bs, a))
        for sign in (1, -1):
            b = Fr(sign, P) - s
            if b.denominator == 1:
                out.append((int(b), bs))
    return out


def characters(a, b, bs):
    """the irreducible SL(2,C) characters for one choice of Seifert data"""
    P = a[0] * a[1] * a[2]
    chars = []
    for eps in (1, -1):
        for ls in itertools.product(*[range(1, ai) for ai in a]):
            if any((-1) ** li != eps ** bi for li, bi in zip(ls, bs)):
                continue
            x1 = 2 * mp.cos(mp.pi * ls[0] / a[0])
            x2 = 2 * mp.cos(mp.pi * ls[1] / a[1])
            x3 = 2 * mp.cos(mp.pi * ls[2] / a[2])
            z = (eps ** b) * x3
            kap = x1 ** 2 + x2 ** 2 + z ** 2 - x1 * x2 * z - 4
            if abs(kap) < mp.mpf(10) ** (-40):
                continue
            e = sum(li * (P // ai) for li, ai in zip(ls, a))
            chars.append(dict(eps=eps, l=ls, e=e, cs=Fr(-e * e, 4 * P) % 1,
                              su2=all(abs(v) < 2 for v in (x1, x2, z)) and kap < 0))
    return chars


def theta(a, ch):
    """the generator of the trace field on the character: tr x3, or tr x2 + tr x3
    for the compositum Q(zeta_5)^+ Q(zeta_7)^+"""
    l = ch["l"]
    if a == (2, 5, 7):
        return 2 * mp.cos(2 * mp.pi * l[1] / a[1]) + 2 * mp.cos(2 * mp.pi * l[2] / a[2])
    return 2 * mp.cos(2 * mp.pi * l[2] / a[2])


def rationalise(v, D=10 ** 4):
    f = Fr(str(mp.nstr(v, 50))).limit_denominator(D)
    return f, abs(mp.mpf(f.numerator) / f.denominator - v)


def interp_rational(xs, ys):
    """the interpolation polynomial through (xs, ys); both the coefficients and
    the worst residual after rationalising them"""
    n = len(xs)
    A = mp.matrix([[xx ** j for j in range(n)] for xx in xs])
    coef = mp.lu_solve(A, mp.matrix(ys))
    worst = mp.mpf(0)
    fr = []
    for cf in coef:
        f, res = rationalise(cf)
        fr.append(f)
        worst = max(worst, res)
    return fr, worst


def classical_limits():
    p = os.path.join(BUNDLE, "data", "operators", "classical_limits.json")
    d = json.load(open(p))
    out = {}
    for k, v in d["curves"].items():
        a = tuple(int(x) for x in k.replace("Sigma(", "").replace(")", "").split(","))
        out[a] = sum(c * t ** td * y ** yd for yd, td, c in v["C"])
    return out


def run(mode="full"):
    out = []
    curves = classical_limits() if os.path.exists(os.path.join(
        BUNDLE, "data", "operators", "classical_limits.json")) else {}
    sph = list(TABLE.items())
    if mode != "full":
        sph = [s for s in sph if s[0] in ((2, 3, 5), (2, 3, 7), (2, 3, 13))]
    # ---- 3.3.1 on the public classical curves (three spheres)
    for a, (m, labels, nM) in sph:
        if a not in curves:
            continue
        C = sp.expand(curves[a])
        found = None
        for k in (0, 1):
            P = sp.expand(sp.simplify((1 - t) ** k * C.subs(y, y / (1 - t) ** k)))
            if not P.is_polynomial(t, y):
                continue
            P1 = sp.expand(P.subs(t, 1))
            quo = sp.simplify(P1 / (y * m.subs(Y, y)))
            if quo.is_number and quo != 0:
                found = (k, sp.nsimplify(quo), sp.factor(P1))
                break
        out.append(dict(
            tag="3.3.1 %s" % ("Sigma" + str(a),),
            cond=bool(found),
            what="t = 1 fibre of the classical limit of "
                 "data/operators/classical_limits.json after the rescaling Y = y/(1-t)^%s: "
                 "%s = (%s) * Y * m_M(Y)" % (found[0] if found else "?", found[2] if found else "-",
                                             found[1] if found else "-"),
            proves="the page's m_M is the curve in (t,Y) at t = 1, up to the constant "
                   "factor shown (3.3.1, and the factor c(1) = -125 of 3.3.4(a) for "
                   "Sigma(2,3,13))",
            does_not="the t-dependence of the curve (only the t = 1 fibre is checked), "
                     "nor the rows of Sigma(2,3,11) and Sigma(2,5,7), whose classical "
                     "limits are not in the bundle"))
    # ---- 3.3.1/3.3.2 from the character variety
    for (a, mlab, labels, nM) in [(k, v[0], v[1], v[2]) for k, v in sph] + \
            ([TABLE19] if mode == "full" else []):
        m = mlab
        name = "Sigma(%d,%d,%d)" % a
        P = a[0] * a[1] * a[2]
        ok_irr = sp.Poly(m, Y).is_irreducible and sp.degree(m, Y) == nM
        disc = sp.discriminant(m, Y)
        idx2 = sp.Rational(disc, DISC[a])
        idx = sp.sqrt(idx2) if idx2.is_rational else None
        choices = seifert_choices(a)
        sets = [(b, bs, characters(a, b, bs)) for (b, bs) in choices]
        counts = set(len(ch) for _, _, ch in sets)
        nsu2 = sum(1 for x in sets[0][2] if x["su2"])
        cs_chars = sorted(set(x["cs"] for x in sets[0][2]))
        cs_labels = sorted(set(Fr(-mm * mm, 4 * P) % 1 for mm in labels))
        stable = all(sorted(set(x["cs"] for x in ch)) == cs_chars for _, _, ch in sets)
        out.append(dict(
            tag="3.3.1/2 %s counts" % name,
            cond=bool(ok_irr and counts == {nM} and nsu2 == SU2[a] and idx is not None
                      and idx.is_integer and cs_chars == cs_labels and stable),
            what="m_M irreducible of degree n_M = %d = (a1-1)(a2-1)(a3-1)/4; "
                 "characters over %d choices of Seifert invariants: %s; SU(2): %d "
                 "(page: %d); CS values %s = labels of the table (all choices agree: %s); "
                 "disc(m_M) = %s * (index)^2 with index %s"
                 % (nM, len(choices), sorted(counts), nsu2, SU2[a],
                    [str(v) for v in cs_chars], stable, DISC[a], idx),
            proves="3.3.1 (the degree and the irreducibility of m_M, the field "
                   "discriminant up to an index, the label set) and 3.3.2(a),(c) (the "
                   "number of irreducible SL(2,C) characters is n_M for every admissible "
                   "choice of Seifert data, the SU(2) count, and the Chern-Simons labels)",
            does_not="that the index is 1 (except where the printed factorisation "
                     "shows it), and it takes the irreducibility of m_M and the labels "
                     "as the page's claim, not as an input"))
        # ---- 3.3.2(d): a Galois-equivariant bijection
        roots = [mp.mpf(r) for r in sp.Poly(m, Y).nroots(n=60)]
        ch = sets[0][2]
        th = [theta(a, x) for x in ch]
        distinct = all(abs(th[i] - th[j]) > mp.mpf(10) ** (-20)
                       for i in range(len(th)) for j in range(i))
        if a == (2, 3, 19):
            # the page prints f for this sphere, so no search over bijections is needed
            f19 = -Y**7 + 6*Y**5 - Y**4 - 10*Y**3 + 3*Y**2 + 4*Y - 1
            coeffs = [int(cf) for cf in sp.Poly(f19, Y).all_coeffs()[::-1]]
            vals = [sum(cf * mp.mpf(x) ** j for j, cf in enumerate(coeffs)) for x in th]
            okd = distinct and len(set(mp.nstr(v, 40) for v in vals)) == nM and \
                all(min(abs(v - r) for r in roots) < mp.mpf(10) ** (-25) for v in vals)
            out.append(dict(
                tag="3.3.1 %s interpolation" % name,
                cond=bool(okd),
                what="the page's f = -theta^7+6theta^5-theta^4-10theta^3+3theta^2+4theta-1 "
                     "on the %d characters: nine distinct values, each a root of m_M" % nM,
                proves="the paragraph after the table for Sigma(2,3,19): the nine values "
                       "are distinct, so the labels, read off the characters, meet each "
                       "sheet once",
                does_not="the periods (the last column of the row, not determined on the "
                         "page)"))
        else:
            # the page's root formulas for the five spheres (3.3.1)
            def rootval(a, k):
                c1 = lambda n, j: 2 * sp.cos(2 * sp.pi * j / n)
                if a == (2, 3, 5):
                    return c1(5, k) - 1
                if a == (2, 3, 7):
                    return 1 - c1(7, k)
                if a == (2, 3, 11):
                    return -sum(c1(11, 4 * j * k) for j in (1, 2, 3))
                if a == (2, 3, 13):
                    return -(c1(13, k) + c1(13, 2 * k) + c1(13, 4 * k))
            okr = True
            if a == (2, 5, 7):
                c5 = lambda j: 2 * sp.cos(2 * sp.pi * j / 5)
                c7 = lambda j: 2 * sp.cos(2 * sp.pi * j / 7)
                vals = [-2 - c5(k) - c7(l) - c7(2 * l) - c5(k) * c7(l)
                        for k in (1, 2) for l in (1, 2, 3)]
                okr = len(set(sp.simplify(v) for v in vals)) == nM
                for v in vals:
                    okr = okr and sp.Poly(sp.minimal_polynomial(v, Y), Y).monic() == \
                        sp.Poly(m, Y).monic()
            else:
                for k in range(1, nM + 1):
                    okr = okr and sp.Poly(sp.minimal_polynomial(rootval(a, k), Y), Y).monic() == \
                        sp.Poly(m, Y).monic()
            out.append(dict(
                tag="3.3.1 %s roots" % name,
                cond=bool(okr and sp.Poly(m, Y).is_irreducible),
                what="the explicit cyclotomic values of the page have minimal polynomial "
                     "m_M (degree %d), for every root index" % nM,
                proves="the trace field is the cyclotomic field of the table, so the "
                       "discriminants printed there are its discriminants",
                does_not="the Galois equivariance of the labelling (the next check)"))
            # only the Galois check needs the label-to-root pairing; search all
            npass = 0
            for perm in itertools.permutations(range(len(labels))):
                fr, worst = interp_rational(th, [roots[i] for i in perm])
                npass += worst < mp.mpf(10) ** (-40)
            out.append(dict(
                tag="3.3.2 %s Galois" % name,
                cond=bool(distinct and npass == nM),
                what="theta values of the %d characters distinct: %s; of the %d bijections "
                     "onto the roots of m_M, exactly %d give a polynomial f with rational "
                     "coefficients (= the order of the Galois group of the trace field)"
                     % (nM, distinct, sp.factorial(nM), npass),
                proves="3.3.2(d) for this sphere: the sheet <-> label bijection is "
                       "Galois-equivariant, i.e. a single f in Q[theta]",
                does_not="that the bijection used by the periods is the one found here; the "
                         "existence of f does not identify the label of each sheet"))
    return out
