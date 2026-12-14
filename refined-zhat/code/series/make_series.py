"""Regenerate data/series/: refined and unrefined series of plumbed 3-manifolds.

Every number is computed by code/zhat.py from the definitions of the paper
"(1.2)-(1.5)" (the integral) and "(3.1)-(3.2)" (the explicit series); nothing is
read from a table.

    python3 code/series/make_series.py            (about 3 minutes)

Files written (in data/series/):
    brieskorn.jsonl   the five Brieskorn spheres of the details page, section H.1
    sigma237.jsonl    Sigma(2,3,7) through q^{25/2}
    chambers.jsonl    the tree of paper equation (3.23): its two chambers at t = 1
    pair_labels.jsonl the pair A, B of paper equations (1.12)-(1.13): the sum of
                      the 49 labelled series, at t = 1
"""

import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import zhat as Z


# ---------------------------------------------------------------- plumbing ---
def star(centre, legs):
    """the star plumbing [e0; leg1, leg2, ...]; a leg is a list of weights"""
    w = [centre] + [x for leg in legs for x in leg]
    e = []
    k = 1
    for leg in legs:
        e.append((0, k))
        for i in range(len(leg) - 1):
            e.append((k + i, k + i + 1))
        k += len(leg)
    return Z.Tree(w, e)


BRIESKORN = [
    ("Sigma(2,3,7)", star(-1, [[-2], [-3], [-7]]), "(1.9)"),
    ("Sigma(2,3,13)", star(-1, [[-2], [-3], [-7, -2]]), "Theorem 6, k=2"),
    ("Sigma(2,5,7)", star(-1, [[-2], [-5], [-4, -2]]), None),
    ("Sigma(3,4,5)", star(-1, [[-3], [-4], [-3, -2]]), None),
    ("Sigma(2,3,5)", Z.Tree([-2] * 8, [(i, i + 1) for i in range(6)] + [(2, 7)]), "(5.19)"),
]


# ---------------------------------------------------------------- helpers ----
def fr(x):
    """a Fraction as a JSON string "p/q" (or "p" when integral)"""
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else "%d/%d" % (x.numerator, x.denominator)


def manifold(tr):
    fac = Z.invariant_factors(tr.M)
    return {
        "vertices": [str(x) for x in tr.a],
        "edges": [[u, v] for (u, v) in tr.edges],
        "degrees": list(tr.deg),
        "determinant": str(int(tr.det())),
        "H1_order": tr.h1_order(),
        "H1_invariant_factors": fac,
    }


def terms(ser, delta=None, qmax=None, sorted_out=True):
    """{(q,t): c} -> (delta, [[i, j, c], ...]) meaning  c q^{delta+i} t^j

    A series whose keys are plain numbers is treated as a series in q (j = 0).
    """
    ser = {k if isinstance(k, tuple) else (k, F(0)): v for k, v in ser.items()}
    if not ser:
        return fr(delta if delta is not None else 0), []
    if delta is None:
        delta = min(k[0] for k in ser)
    items = [(k[0] - F(delta), k[1], v) for k, v in ser.items() if v]
    if qmax is not None:
        items = [x for x in items if F(delta) + x[0] <= qmax]
    if sorted_out:
        items.sort(key=lambda x: (x[0], x[1]))
    return fr(delta), [[fr(i), fr(j), fr(c)] for (i, j, c) in items]


def write(name, recs):
    path = os.path.join(HERE, "..", "..", "data", "series", name)
    path = os.path.normpath(path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        for r in recs:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
    print("wrote %s (%d records, %d bytes)" % (path, len(recs), os.path.getsize(path)))


# ------------------------------------------------------------------- main ----
def main():
    # --- the five Brieskorn spheres (details page, section H.1)
    recs = []
    for name, tr, external in BRIESKORN:
        ser = Z.refined_series_m(tr, order=8)
        red = {(k[0] - tr.psi(), k[1]): v for k, v in ser.items()}
        d_abs, t_abs = terms(ser)
        d_red, t_red = terms(red)
        recs.append({
            "name": name,
            "model": "plumbing",
            "manifold": manifold(tr),
            "label": "dtilde (the unique label of an integral homology sphere)",
            "gamma": fr(tr.gamma()),
            "prefactor_q": fr(tr.psi()),
            "external_check": external,
            "series_absolute": {"delta": d_abs, "terms": t_abs},
            "series_reduced": {"delta": d_red, "terms": t_red},
            "note": "series_reduced = q^{-(2-gamma)/4} * series_absolute, equation (3.5)",
        })
        print("  %-14s gamma %-5s terms %d" % (name, fr(tr.gamma()), len(t_abs)))
    write("brieskorn.jsonl", recs)

    # --- Sigma(2,3,7) to a higher order
    tr = BRIESKORN[0][1]
    ser = Z.refined_series_m(tr, order=12)
    d, t = terms(ser)
    write("sigma237.jsonl", [{
        "name": "Sigma(2,3,7)",
        "manifold": manifold(tr),
        "gamma": fr(tr.gamma()),
        "prefactor_q": fr(tr.psi()),
        "external_check": "(1.9) and the closed form of Theorem 6 with k = 1",
        "series_absolute": {"delta": d, "terms": t},
        "truncation": "all terms with q-exponent <= 1/2 + 12",
    }])
    print("  Sigma(2,3,7): %d terms" % len(t))

    # --- the two chambers of the tree (3.23)
    tr = Z.Tree([-3, -1, -3, -2, -5, -3], [(0, 2), (0, 3), (0, 1), (1, 4), (1, 5)])
    ref = Z.refined_series_m(tr, order=8)
    ch_plus = Z.unrefined_series(tr, order=22)
    ch_minus = Z.unrefined_series(tr, chamber={1: '-'}, order=22)
    recs = [{
        "name": "(3.23)",
        "manifold": manifold(tr),
        "gamma": fr(tr.gamma()),
        "prefactor_q": fr(tr.psi()),
        "series_absolute": {"delta": d, "terms": t},
        "note": "the refined series (1.2) at t = 1, i.e. the expansion at z_v -> 0 at every vertex",
    } for (d, t) in [terms(ref)]]
    recs[0]["chamber"] = "0 at every vertex"
    for nm, ch in (("0 at every vertex", ch_plus), ("infinity at the vertex of weight -1", ch_minus)):
        d, t = terms({(F(k), F(0)): v for k, v in ch.items()})
        recs.append({"name": "(3.23)", "manifold": manifold(tr),
                     "gamma": fr(tr.gamma()),
                     "unrefined_chamber": nm, "model": "unrefined (1.1), chamber = the choice of expansion of (z-1/z)^{2-d_v} at each vertex",
                     "series_absolute": {"delta": d, "terms": t},
                     "truncation": "all terms with q-exponent <= 29/2 + 22"})
    write("chambers.jsonl", recs)
    print("  chambers:", [len(r["series_absolute"]["terms"]) for r in recs])

    # --- the pair A, B: the sum over the 49 labels
    A = star(-2, [[-4, -2], [-2, -2, -3], [-2] * 6])
    B = star(-2, [[-2, -4], [-3, -2, -2], [-2] * 6])
    recs = []
    for nm, tr in (("A", A), ("B", B)):
        ser = Z.refined_series_m(tr, order=5, all_labels=True)
        t1 = {F(k): v for k, v in Z.at_t1(ser).items()}
        d, t = terms(t1)
        recs.append({"name": nm, "manifold": manifold(tr),
                     "gamma": fr(tr.gamma()), "prefactor_q": fr(tr.psi()),
                     "series": "sum of the 49 labelled series, at t = 1",
                     "series_absolute": {"delta": d, "terms": t},
                     "truncation": "all terms with q-exponent <= (2-gamma)/4 + 5"})
        print("  pair %s: %d terms at t = 1" % (nm, len(t)))
    write("pair_labels.jsonl", recs)

    # --- the spin-structure block of A, equation (1.14)
    # The label is fixed by the 49 classes of Z^s/MZ^s: a = -dtilde + 2c, and the
    # class c below is the one whose block is (1.14).
    c = [0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0]
    lab = [(-A.dtilde()[i]) + 2 * c[i] for i in range(A.s)]
    z0 = Z.refined_series_m(A, label=lab, order=7)
    d, t = terms(z0)
    write("pair_spin_block.jsonl", [{
        "name": "A",
        "manifold": manifold(A),
        "gamma": fr(A.gamma()),
        "label": "a = -dtilde + 2c with c = %s" % c,
        "spin_block": True,
        "external_check": "(1.14), through q^{11/2}",
        "series_absolute": {"delta": d, "terms": t},
        "truncation": "all terms with q-exponent <= (2-gamma)/4 + 7"}])
    print("  spin block of A: %d terms" % len(t))



if __name__ == "__main__":
    main()
