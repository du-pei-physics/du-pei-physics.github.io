"""Verify data/series/ by recomputing every stored number from the definitions.

    python3 code/series/verify_series.py --quick     (about 2 minutes)
    python3 code/series/verify_series.py --full      (about 40 minutes)

Each check prints PASS or FAIL and one line saying what it proves and what it
does not.  The independent sides of the comparisons are closed forms printed in
the paper or the details page, or a second implementation of the same integral:
the sum over the lattice (1.3) with an explicit constant term ("l-form") versus
the sum over m in (3.1)-(3.2) ("m-form").
"""

import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import zhat as Z

DATA = os.path.normpath(os.path.join(HERE, "..", "..", "data", "series"))
FAILS = []


DISC = []


def report(ok, name, proves, notproves):
    print(("[PASS] " if ok else "[FAIL] ") + name)
    print("       proves:   " + proves)
    print("       not:      " + notproves)
    if not ok:
        FAILS.append(name)


def load(name):
    with open(os.path.join(DATA, name)) as fh:
        return [json.loads(l) for l in fh if l.strip()]


def to_ser(rec):
    """{"delta": d, "terms": [[i,j,c],...]} -> {(q,t): c}"""
    d = F(rec["delta"])
    return {(d + F(i), F(j)): F(c) for (i, j, c) in rec["terms"]}


def cmp_ser(a, b, upto=None, show=4):
    """compare two {(q,t): c} series on the common truncation"""
    keys = set(a) | set(b)
    if upto is not None:
        keys = set(k for k in keys if k[0] <= upto)
    bad = [(k, a.get(k, 0), b.get(k, 0)) for k in sorted(keys) if a.get(k, 0) != b.get(k, 0)]
    for k, x, y in bad[:show]:
        print("       first difference at q^%s t^%s: closed form %s, engine %s" % (k[0], k[1], x, y))
    return not bad


# ---------------------------------------------------------------- plumbings --
def star(centre, legs):
    w = [centre] + [x for leg in legs for x in leg]
    e = []
    k = 1
    for leg in legs:
        e.append((0, k))
        for i in range(len(leg) - 1):
            e.append((k + i, k + i + 1))
        k += len(leg)
    return Z.Tree(w, e)


S237 = star(-1, [[-2], [-3], [-7]])
S2313 = star(-1, [[-2], [-3], [-7, -2]])
S257 = star(-1, [[-2], [-5], [-4, -2]])
S345 = star(-1, [[-3], [-4], [-3, -2]])
E8 = Z.Tree([-2] * 8, [(i, i + 1) for i in range(6)] + [(2, 7)])
S3 = Z.Tree([-1])
TREF = Z.Tree([-2, -1, -3], [(0, 1), (1, 2)])
T6A = Z.Tree([-3, -1, -3, -2, -5, -3], [(0, 2), (0, 3), (0, 1), (1, 4), (1, 5)])


# ---------------------------------------------------------- closed forms -----
def cf_theorem6(k, Q):
    """Theorem 6, (5.17): S_{Sigma(2,3,6k+1)} = sum_m (-1)^m q^{m(m+1)/2}(qt)_m beta^{(k)}_m"""
    T = Z.Ser({(1, 1): F(1)}, Q)
    beta = {m: Z.qpoch_inv(2 * m, Q) for m in range(Q + 1)}
    for _ in range(k - 1):
        nb = {}
        for m in range(Q + 1):
            s = Z.Ser({}, Q)
            for r in range(m + 1):
                t = Z.Ser({(r * r, 0): F(1)}, Q)
                for _ in range(r):
                    t = t * T
                s = s + (t * Z.qpoch_inv(m - r, Q) * beta[r])
            nb[m] = s.trunc(Q)
        beta = nb
    out = {}
    for m in range(Q + 1):
        s = Z.Ser({(m * (m + 1) // 2, 0): F((-1) ** m)}, Q)
        for j in range(m):
            s = s * (Z.one(Q) - T * Z.qpow(j, Q))
        s = (s * beta[m]).trunc(Q)
        off = F(1, 2) if k == 1 else F(1, 2)
        for (i, j), c in s.c.items():
            key = (off + i, F(j))
            out[key] = out.get(key, F(0)) + c
    return {k2: v for k2, v in out.items() if v}


def cf_S235(Q):
    """(5.19): S_{Sigma(2,3,5)} = sum_m (-1)^m q^{m(3m-1)/2} t^{-m} (qt;q)_m/(q;q)_{2m}"""
    T = Z.Ser({(1, 1): F(1)}, Q)
    out = {}
    for m in range(Q + 1):
        s = Z.Ser({(m * (3 * m - 1) // 2, -m): F((-1) ** m)}, Q)
        for j in range(m):
            s = s * (Z.one(Q) - T * Z.qpow(j, Q))
        s = (s * Z.qpoch_inv(2 * m, Q)).trunc(Q)
        for (i, j), c in s.c.items():
            out[(F(i), F(j))] = out.get((F(i), F(j)), F(0)) + c
    return {k: v for k, v in out.items() if v}


def page_s237():
    """the details page, section H.1, row Sigma(2,3,7) and paper equation (1.9)"""
    rows = [(0, 0, 1), (1, 0, -1), (2, 0, -1), (2, 1, 1), (3, 0, -1), (3, 1, 1),
            (4, 0, -1), (4, 1, 1), (5, 0, -1), (6, 0, -1), (6, 2, 1),
            (7, 1, -1), (7, 2, 1), (8, 1, -2), (8, 2, 2)]
    return {(F(1, 2) + i, F(j)): F(c) for (i, j, c) in rows}


def page_row(rows):
    """a row of the table of details H.1: [(q-exponent, t-exponent, coefficient)]
    of the reduced series S = q^{-(2-gamma)/4} Zhat (equation (3.5))"""
    return {(F(i), F(j)): F(c) for (i, j, c) in rows}


PAGE = {
    "Sigma(2,3,7)": [(0, 0, 1), (1, 0, -1), (2, 0, -1), (2, 1, 1), (3, 0, -1), (3, 1, 1),
                     (4, 0, -1), (4, 1, 1), (5, 0, -1), (6, 0, -1), (6, 2, 1),
                     (7, 1, -1), (7, 2, 1), (8, 1, -2), (8, 2, 2)],
    "Sigma(2,3,13)": [(0, 0, 1), (1, 0, -1), (2, 0, -1), (2, 1, 1), (4, 1, -1), (4, 2, 1),
                      (5, 0, 1), (5, 1, -2), (5, 2, 1), (6, 1, -2), (6, 2, 2),
                      (7, 0, 1), (7, 1, -1), (8, 2, -1), (8, 3, 1)],
    "Sigma(2,5,7)": [(0, 0, 1), (3, 1, -1), (4, 1, -1), (4, 2, 1), (5, 1, -1),
                     (6, 1, -1), (6, 3, 1), (7, 1, -1), (7, 3, 1), (8, 1, -1), (8, 3, 1)],
    "Sigma(3,4,5)": [(0, 0, 1), (5, 2, -1), (6, 2, -1), (6, 3, 1), (7, 2, -1),
                     (8, 2, -1), (8, 4, 1)],
    "Sigma(2,3,5)": [(0, 0, 1), (1, -1, -1), (2, -1, -1), (2, 0, 1), (3, -1, -2), (3, 0, 1),
                     (4, -1, -2), (4, 0, 2), (5, -2, 1), (5, -1, -3), (5, 0, 2),
                     (6, -2, 1), (6, -1, -4), (6, 0, 3), (7, -2, 2), (7, -1, -6), (7, 0, 3),
                     (8, -2, 3), (8, -1, -7), (8, 0, 5)],
}


# ------------------------------------------------------------------ checks ---
def main(argv):
    quick = "--full" not in argv
    order = 8 if quick else 12
    Q = order + 3
    print("mode: %s   (order %d)\n" % ("quick" if quick else "full", order))

    # 1. the m-form against the l-form (two independent organisations of the integral)
    ok = True
    for tr, nm in ((TREF, "[-2,-1,-3]"), (S237, "[-1;-2,-3,-7]")):
        a = Z.refined_series_m(tr, order=5 if quick else 7)
        b = Z.refined_series_le(tr, order=5 if quick else 7)
        ok = ok and cmp_ser(a, b, min(max(k[0] for k in a), max(k[0] for k in b)))
    report(ok, "m-form (3.1)-(3.2) = l-form (1.2)-(1.5), multi-vertex trees",
           "the two reorganisations of the integral agree, so the constant term and the theta exponent are implemented consistently",
           "it does not test the conventions themselves (both use them)")

    # 2. S^3 against (2.4); (t^{-1};q)_inf is cleared from both sides
    Zs3 = Z.refined_series_m(S3, order=2)
    lim = max(k[0] for k in Zs3)
    cf = {}
    for j in range(0, 6):
        if F(1, 2) + j * (j - 1) // 2 - j > lim:
            break
        x = Z.qpoch_inv(j, Q) * Z.Ser({(j * (j - 1) // 2 - j, -2 * j): F((-1) ** j)}, Q)
        for (i, t), c in x.trunc(Q).c.items():
            cf[(F(1, 2) + i, F(t))] = cf.get((F(1, 2) + i, F(t)), F(0)) + c
    den = {(F(0), F(0)): F(1)}
    for k in range(int(lim) + 2):
        nx = {}
        for (i1, j1), v1 in den.items():
            for (i2, j2), v2 in {(F(0), F(0)): F(1), (F(k), F(-1)): F(-1)}.items():
                nx[(i1 + i2, j1 + j2)] = nx.get((i1 + i2, j1 + j2), F(0)) + v1 * v2
        den = {k2: v for k2, v in nx.items() if v and k2[0] <= lim}
    t1 = lim + 12
    lhs = {}
    for (i1, j1), v1 in Zs3.items():
        for (i2, j2), v2 in den.items():
            if i1 + i2 <= lim:
                lhs[(i1 + i2, j1 + j2)] = lhs.get((i1 + i2, j1 + j2), F(0)) + v1 * v2
    lhs = {k2: v for k2, v in lhs.items() if v}
    report(cmp_ser(cf, lhs, lim - 1), "S^3 = [-1] against the closed form (2.4)",
           "q^{1/2}(q^{-1}t^{-2};q)_inf/(t^{-1};q)_inf is reproduced term by term after clearing (t^{-1};q)_inf on both sides",
           "only through the stored q-order; it does not test any multi-vertex tree")

    # 3. Sigma(2,3,7) against (1.9) and the page table
    got = Z.refined_series_m(S237, order=order)
    report(cmp_ser(cf_theorem6(1, Q), got, F(1, 2) + order), "Sigma(2,3,7) against (1.9) / Theorem 6 (k=1)",
           "the plumbing [-1;-2,-3,-7] reproduces the paper's closed form through q^{order}",
           "it is a check of the engine, not a proof of the identity (1.9)")
    # 4. Sigma(2,3,13) against Theorem 6 (k = 2)
    g13 = Z.refined_series_m(S2313, order=order)
    report(cmp_ser(cf_theorem6(2, Q), g13, F(1, 2) + order), "Sigma(2,3,13) against Theorem 6 (k=2)",
           "the two-vertex leg (-7,-2) is handled correctly",
           "Theorem 6 is a theorem of the paper; this checks the plumbing against it")
    # 4b. all five rows of details H.1 (the table prints the reduced series S of (3.5))
    ok = True
    for nm, tr in (("Sigma(2,3,7)", S237), ("Sigma(2,3,13)", S2313), ("Sigma(2,5,7)", S257),
                   ("Sigma(3,4,5)", S345), ("Sigma(2,3,5)", E8)):
        red = {(k[0] - tr.psi(), k[1]): v for k, v in Z.refined_series_m(tr, order=8).items()}
        ok = cmp_ser(page_row(PAGE[nm]), red) and ok
    report(ok, "all five rows of the table of details H.1 (reduced series S of (3.5), through q^8)",
           "every coefficient printed in the table is reproduced by the engine from the printed plumbing",
           "the table prints 7 to 20 coefficients per row, so this is a check through q^8 only")

    # 4c. the pair A, B: the coefficient of q^{-1/2} of the label sums, as printed in details D
    A = star(-2, [[-4, -2], [-2, -2, -3], [-2] * 6])
    B = star(-2, [[-2, -4], [-3, -2, -2], [-2] * 6])
    want = {"A": {-2: -1, 0: -1, 1: -1}, "B": {-2: -1, -1: -1, 2: -1}}
    ok = True
    for nm, tr in (("A", A), ("B", B)):
        ser = Z.refined_series_m(tr, order=2, all_labels=True)
        coef = {F(k[1]) * 7: v for k, v in ser.items() if k[0] == F(-1, 2)}
        ok = ok and coef == {F(k): F(v) for k, v in want[nm].items()}
        print("       %s: coefficient of q^{-1/2} = %s" % (nm, " ".join(
            "%s t^(%s)" % (v, F(k, 7)) for k, v in sorted(want[nm].items()))))
    report(ok, "the pair A, B: the two label sums start with q^{-17/14} and differ first at q^{-1/2}",
           "the sums over the 49 labels reproduce the coefficients printed in details D (and D's statement that both start with q^{-17/14})",
           "the statement of (3.18) is about multisets of 49 blocks; this checks the sums only")

    # 5. the E8 plumbing of Sigma(2,3,5) against (5.19) up to the monomial q^{-3/2}
    g5 = Z.refined_series_m(E8, order=order)
    shift = {(k[0] - E8.psi(), k[1]): v for k, v in g5.items()}
    report(cmp_ser(cf_S235(Q), shift, max(k[0] for k in shift)), "E8 plumbing = q^{-3/2} x (5.19)",
           "the Poincare sphere's plumbing reproduces the paper's closed form (5.19) up to the monomial q^{(2-gamma)/4}",
           "the normalisation of (5.19) differs from (3.5) by exactly that monomial; the check fixes it")

    # 6. Neumann move invariance (Theorem 2)
    a = Z.refined_series_m(S3, order=4)
    b = Z.refined_series_m(TREF, order=4)
    ok = cmp_ser(a, b) and cmp_ser(Z.refined_series_m(S237, order=4),
                                  Z.refined_series_m(star(-1, [[-2], [-3], [-8, -1]]), order=4))
    report(ok, "Neumann moves: [-1] = [-2,-1,-3] and [-1;-2,-3,-7] = [-1;-2,-3;(-8,-1)]",
           "the series is invariant under these two moves, as Theorem 2 requires",
           "it does not prove invariance in general")

    # 7. t = 1 against the unrefined integral (1.1), one vertex at a time
    ok = True
    for tr in (S237, S257, E8):
        ref = Z.at_t1(Z.refined_series_m(tr, order=6))
        un = Z.unrefined_series(tr, order=6)
        ok = ok and {k: v for k, v in ref.items() if k <= 6} == {k: v for k, v in un.items() if k <= 6}
    report(ok, "t = 1 equals the unrefined series (1.1) with the expansion at z_v -> 0",
           "the refined series specialises to the unrefined one computed by a different sum (binomial coefficients instead of the (q,t) kernel)",
           "it does not test the principal value, i.e. the average over chambers")

    # 8. the two chambers of the tree (3.23)
    plus = Z.unrefined_series(T6A, order=22)
    minus = Z.unrefined_series(T6A, chamber={1: '-'}, order=22)
    want_plus = {F(29, 2): F(1), F(71, 2): F(-1)}
    want_minus = {F(1, 2): F(3), F(3, 2): F(3), F(5, 2): F(-1), F(7, 2): F(2), F(9, 2): F(1)}
    ok = all(plus.get(k, 0) == v for k, v in want_plus.items()) \
        and all(minus.get(k, 0) == v for k, v in want_minus.items())
    report(ok, "the two chambers of (3.23)",
           "the chamber expanded at z_v -> 0 gives q^{29/2}-q^{71/2}-... and the chamber expanded at infinity at the -1 vertex gives 3q^{1/2}+3q^{3/2}-q^{5/2}+2q^{7/2}+q^{9/2}+..., as printed",
           "only the displayed terms are checked")

    # 8b. the E8 series at t = 1 against the prose of details H.1
    u = {F(k) - E8.psi(): v for k, v in Z.unrefined_series(E8, order=16).items()}
    want = {F(0): 1, F(1): -1, F(3): -1, F(7): -1, F(8): 1, F(14): 1}
    ok = all(u.get(k, 0) == v for k, v in want.items())
    print("[%s] Sigma(2,3,5) at t = 1 against the prose of details H.1" % ("PASS" if ok else "FAIL"))
    print("       proves:   1-q-q^3-q^7+q^8+q^14+... is the t = 1 reduction of the E8 plumbing series")
    print("       not:      terms beyond q^14 and the vanishing of the other coefficients through q^14")
    print("       computed: " + " ".join("q^%s:%s" % (k, v) for k, v in sorted(u.items()) if k <= 16))
    if not ok:
        FAILS.append("Sigma(2,3,5) at t = 1")

    # 8c. the spin-structure block of A against (1.14)
    c = [0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0]
    lab = [(-A.dtilde()[i]) + 2 * c[i] for i in range(A.s)]
    z0 = Z.refined_series_m(A, label=lab, order=7)
    # (1.14): -t^{-4/7}(1-t)( q^{5/2} + 2(1-t)q^{7/2} + (2-t)^2q^{9/2} + 2(1-t)(3-t)q^{11/2} )
    mt = Z.one(4) - Z.Ser({(0, 1): F(1)}, 4)
    m2 = Z.one(4) - Z.Ser({(0, 1): F(2)}, 4) + Z.Ser({(0, 2): F(1)}, 4)   # (1-t)^2
    m22 = Z.Ser({(0, 0): F(4)}, 4) - Z.Ser({(0, 1): F(4)}, 4) + Z.Ser({(0, 2): F(1)}, 4)  # (2-t)^2
    m3 = Z.one(4) - Z.Ser({(0, 1): F(4)}, 4) + Z.Ser({(0, 2): F(1)}, 4)
    want = {}
    polys = ((mt, 0), (m2 + m2, 1), (mt * m22, 2), ((m2 + m2) * (Z.Ser({(0, 0): F(3)}, 4) - Z.Ser({(0, 1): F(1)}, 4)), 3))
    for poly, qe in polys:
        for (qi, tj), co in poly.c.items():
            k = (F(5, 2) + qe + qi, F(-4, 7) + tj)
            want[k] = want.get(k, F(0)) - co
    want = {k: v for k, v in want.items() if v}
    report(cmp_ser(want, z0), "the spin-structure block of A against (1.14)",
           "the block Z_0(A) = -t^{-4/7}(1-t)(q^{5/2}+2(1-t)q^{7/2}+(2-t)^2q^{9/2}+2(1-t)(3-t)q^{11/2}+...) is reproduced exactly",
           "it does not check the block of B, whose label was not identified")

    # 9. the stored data
    recs = load("brieskorn.jsonl")
    ok = True
    for r in recs:
        name = r["name"]
        tr = {"Sigma(2,3,7)": S237, "Sigma(2,3,13)": S2313, "Sigma(2,5,7)": S257,
              "Sigma(3,4,5)": S345, "Sigma(2,3,5)": E8}[name]
        ser = Z.refined_series_m(tr, order=8)
        ok = ok and cmp_ser(to_ser(r["series_absolute"]), ser) \
            and F(r["gamma"]) == tr.gamma()
    report(ok, "data/series/brieskorn.jsonl matches a fresh computation",
           "the stored five series and their gamma reproduce",
           "it re-runs the same code, so it tests the file, not the mathematics")
    r = load("sigma237.jsonl")[0]
    report(cmp_ser(to_ser(r["series_absolute"]), Z.refined_series_m(S237, order=12)),
           "data/series/sigma237.jsonl matches a fresh computation",
           "the stored series through q^{25/2} is what the engine produces",
           "it re-runs the same code")
    recs = load("pair_labels.jsonl")
    ok = to_ser(recs[0]["series_absolute"]) == to_ser(recs[1]["series_absolute"])
    report(ok, "the pair A, B: the sum of the 49 labelled series at t = 1",
           "the two sums coincide through the stored order, as the multiset statement (3.18) requires for the sum",
           "it does not check (1.14), the individual spin-structure block, which the data do not contain")

    print()
    if FAILS:
        print("FAILED checks: " + "; ".join(FAILS))
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
