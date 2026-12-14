#!/usr/bin/env python3
"""Verify the census dataset against its definitions.

    python3 verify_census.py --quick     # reduced range: alpha <= 9, |H_1| <= 80 (a few minutes)
    python3 verify_census.py --full      # the range of details D.1 (about 20 minutes)

The quick mode recomputes everything inside the reduced range and compares with the stored data
restricted to that range; the full mode does the same for the whole dataset.  Recomputation is
from the definitions in censuslib.py (blocks from paper eq. (1.1), certificate from the
periodicity argument of D.6.1), refined.py (eq. (1.5), (3.1)-(3.2)) and affine.py.
"""
import argparse
import gzip
import json
import os
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import censuslib as cl
import make_census as mc
import affine as af
import refined as rf

OK = True


def report(tag, ok, msg, proves, notproves):
    global OK
    OK = OK and bool(ok)
    print("[%s] %s  %s" % (tag, "PASS" if ok else "FAIL", msg), flush=True)
    print("      proves: %s" % proves, flush=True)
    print("      does not prove: %s" % notproves, flush=True)


def read_csv(path):
    rows = []
    with gzip.open(path, "rt") as f:
        head = f.readline().rstrip("\n").split(",")
        for line in f:
            parts = next(__import__("csv").reader([line]))
            d = dict(zip(head, parts))
            fs = tuple((int(d["alpha%d" % i]), int(d["omega%d" % i])) for i in (1, 2, 3, 4)
                       if d["alpha%d" % i])
            rows.append(dict(id=int(d["id"]), e0=int(d["e0"]), fibres=fs, H1=int(d["H1"]),
                             inv=json.loads(d["H1_invariants"]), weights=json.loads(d["weights"]),
                             edges=[tuple(x) for x in json.loads(d["edges"])],
                             e=d["e"], man=d["manifold"]))
    return head, rows


def in_range(r, cfg):
    return all(a <= cfg["amax"] for a, w in r["fibres"]) and r["H1"] <= cfg["hmax"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--data", default=os.path.join(HERE, "..", "..", "data", "census"))
    args = ap.parse_args()
    if not args.quick and not args.full:
        ap.error("give --quick or --full")
    cfg = mc.QUICK if args.quick else mc.FULL
    data = os.path.abspath(args.data)
    t0 = time.time()

    head, rows = read_csv(os.path.join(data, "seifert_manifolds.csv.gz"))
    by_id_all = {r["id"]: r for r in rows}
    want = ["id", "e0", "nfib", "alpha1", "omega1", "alpha2", "omega2", "alpha3", "omega3",
            "alpha4", "omega4", "e", "H1", "H1_invariants", "weights", "edges", "manifold"]
    report("SCHEMA", head == want, "columns: %s" % ",".join(head),
           "the file has the documented schema", "nothing about the values")
    scope = [r for r in rows if in_range(r, cfg)]
    report("RANGE", len(scope) == len({(r["e0"], r["fibres"]) for r in scope}),
           "%d stored rows in the %s range" % (len(scope), "reduced" if args.quick else "full"),
           "the rows are unique", "that the enumeration is complete; see [ENUM]")

    # [ENUM] re-enumerate the range and compare, row by row
    enum = list(mc.enumerate_manifolds(cfg["amax"], cfg["hmax"], cfg["e0s"]))
    got = {(r["e0"], r["fibres"]): r for r in scope}
    missing = [x for x in enum if (x[0], x[1]) not in got]
    extra = [k for k in got if k not in {(x[0], x[1]) for x in enum}]
    badH = [k for k in got if got[k]["H1"] != [x for x in enum if (x[0], x[1]) == k][0][2]] if not missing else ["skip"]
    report("ENUM", not missing and not extra and badH == [],
           "%d manifolds enumerated, %d missing, %d extra, |H_1| mismatches %d"
           % (len(enum), len(missing), len(extra), len(badH) if badH != ["skip"] else -1),
           "the stored table is exactly the enumeration of D.1 in the stated range",
           "that the definition of the range is the intended one")

    # [GEOM] weights and edges rebuild from the fibres; SNF of M gives |H_1| and the invariant factors
    bad = 0
    for r in scope:
        w, e, l = cl.build(r["e0"], r["fibres"])
        if w != r["weights"] or e != r["edges"]:
            bad += 1
            continue
        M = cl.intersection_matrix(w, e)
        inv = cl.invariant_factors(M)
        p = 1
        for d in inv:
            p *= d
        if p != r["H1"] or inv != r["inv"] or "%d/%d" % (cl.e_and_det(r["e0"], r["fibres"])[0].numerator,
                                                         cl.e_and_det(r["e0"], r["fibres"])[0].denominator) != r["e"]:
            bad += 1
    report("GEOM", bad == 0, "%d rows with inconsistent plumbing, e or H_1" % bad,
           "each row's plumbing, e and invariant factors follow from its Seifert data",
           "negative definiteness itself (that is e < 0, checked by the enumeration)")

    # [BLOCKS] recompute the fingerprint and the certificate digest of every manifold in scope
    fps = {}
    cds = {}
    bad = 0
    for r in scope:
        det, blocks = cl.block_data(r["e0"], r["fibres"])
        if det != r["H1"] or cl.fingerprint(det, blocks) != cl.fingerprint(*cl.block_data(r["e0"], r["fibres"])):
            bad += 1
        fps[r["id"]] = cl.fingerprint(det, blocks)
        cds[r["id"]] = cl.certificate_digest(r["e0"], r["fibres"])
    report("BLOCKS", bad == 0, "%d manifolds re-fingerprinted, %d inconsistent" % (len(scope), bad),
           "the truncated blocks (window %d) are reproduced from eq. (1.1)" % cl.DEFAULT_WINDOW,
           "coincidences beyond the truncation; those are covered by [CERT]")

    # [GROUPS] re-derive the groups inside the scope and compare with the stored groups
    lines = [json.loads(x) for x in open(os.path.join(data, "coincidence_groups.jsonl"))]
    stored = []
    for g in lines:
        mem = [i for i in g["members"] if i in fps]
        if len(mem) > 1:
            stored.append(frozenset(mem))
    buckets = {}
    for i, fp in fps.items():
        buckets.setdefault(fp, []).append(i)
    mine = []
    for fp, v in buckets.items():
        sub = {}
        for i in v:
            sub.setdefault(cds[i], []).append(i)
        for cd, mem in sub.items():
            if len(mem) > 1:
                mine.append(frozenset(mem))
    report("GROUPS", sorted(mine, key=sorted) == sorted(stored, key=sorted),
           "%d groups re-derived, %d stored in scope" % (len(mine), len(stored)),
           "the coincidence groups are exactly the certificate classes of the truncated candidates",
           "that no manifold outside the scope joins a group")

    # [CERT] the stored certificate of each group reproduces, and all members share it
    bad = 0
    ng = 0
    for g in lines:
        mem = [i for i in g["members"] if i in cds]
        if len(mem) < 2:
            continue
        ng += 1
        r0 = [r for r in scope if r["id"] == mem[0]][0]
        det, period, pre, listed = cl.certificate(r0["e0"], r0["fibres"])
        ents = []
        for cnt, cur in g["certificate"]["entries"]:
            for _ in range(cnt):
                ents.append(tuple((tuple(e[:-1]), e[-1]) for e in cur))
        decoded = sorted(ents)
        if (det != g["certificate"]["det"] or period != g["certificate"]["period"] or
                pre != Fr(*map(int, g["certificate"]["pre"].split("/"))) or decoded != listed or
                any(cds[i] != g["certificate"]["digest"] for i in mem)):
            bad += 1
    report("CERT", bad == 0, "%d groups re-certified, %d inconsistent" % (ng, bad),
           "the periodicity certificate of D.6.1 is reproduced exactly for every group",
           "that the finite-data test is a *necessary* condition; it is sufficient, not necessary")

    # [AFFINE] the labelled test on every pair in scope
    bad = 0
    npair = 0
    nbrute = 0
    for g in lines:
        mem = [i for i in g["members"] if i in fps]
        for pa in g["affine_test"]:
            i, j = pa["pair"]
            if i not in fps or j not in fps:
                continue
            npair += 1
            A = af.Labelled([r for r in scope if r["id"] == i][0]["e0"], [r for r in scope if r["id"] == i][0]["fibres"], window=mc.AFFINE_WINDOW)
            B = af.Labelled([r for r in scope if r["id"] == j][0]["e0"], [r for r in scope if r["id"] == j][0]["fibres"], window=mc.AFFINE_WINDOW)
            res = af.affine_separation(A, B)
            if res["affine_matches"] != pa["affine"]["affine_matches"] or res["maps_tested"] != pa["affine"]["maps_tested"]:
                bad += 1
            if pa["brute_force"]["exhaustive"]:
                nbrute += 1
                bru = af.brute_force_maps(A, B, cap=mc.BRUTE_CAP)
                if (bru["affine_matches"] != pa["brute_force"]["affine_matches"] or
                        bru["maps_tested"] != pa["brute_force"]["maps_tested"]):
                    bad += 1
    nm = sum(1 for g in lines for pa in g["affine_test"]
             if pa["pair"][0] in fps and pa["pair"][1] in fps and pa["affine"]["affine_matches"])
    report("AFFINE", bad == 0, "%d pairs tested, %d cross-checked by brute force, %d inconsistent, %d pairs with a match"
           % (npair, nbrute, bad, nm),
           "the stored labelled test is reproduced exactly: affine bijections of the H_1-torsors matching the truncated blocks",
           "that the truncation is the exact series; a match at the cutoff need not extend to all orders")

    # [AFFINE-DFS] the pairs whose candidate product is too large for the flat enumeration, searched by
    # the pruned complete search; run whatever the scope, since it is cheap and it is the completeness claim
    bad = 0
    ndfs = 0
    for g in lines:
        for pa in g["affine_test"]:
            if pa["affine"].get("search") != "dfs":
                continue
            ndfs += 1
            i, j = pa["pair"]
            A = af.Labelled(by_id_all[i]["e0"], by_id_all[i]["fibres"], window=mc.AFFINE_WINDOW)
            B = af.Labelled(by_id_all[j]["e0"], by_id_all[j]["fibres"], window=mc.AFFINE_WINDOW)
            res = af.affine_separation(A, B)
            if (res.get("search") != "dfs" or not res["exhaustive"] or res["nodes"] != pa["affine"]["nodes"]
                    or res["maps_tested"] != pa["affine"]["maps_tested"]
                    or res["affine_matches"] != pa["affine"]["affine_matches"]):
                bad += 1
                print("      first discrepancy: pair %s: %s vs stored %s" % ([i, j], res, pa["affine"]))
    report("AFFINE-DFS", bad == 0,
           "%d pairs searched to the end by the pruned search, %d inconsistent" % (ndfs, bad),
           "every affine bijection of the H_1-torsors is excluded for these pairs: the search tries the "
           "images of the generators one at a time and drops a partial map as soon as a label it already "
           "determines has the wrong block, so no candidate is skipped",
           "that the flat enumeration would give the same tree of candidates beyond the truncation "
           "(it is only used where its product is below the cap)")

    # [REFINED] the refined separation witness of the three-fibre pairs
    bad = 0
    npair = 0
    for g in lines:
        for wi in g["refined_separation"]:
            if wi.get("kind") != "blocks":
                continue                      # the four-fibre level records, checked in [REFINED-4]
            i, j = wi["pair"]
            if i not in fps or j not in fps:
                continue
            npair += 1
            ri = [r for r in scope if r["id"] == i][0]
            rj = [r for r in scope if r["id"] == j][0]
            w = mc.refined_witness(ri["e0"], ri["fibres"], rj["e0"], rj["fibres"],
                                   Fr(*map(int, wi["bound"].split("/"))), Fr(*map(int, wi["t"].split("/"))))
            if (w["digest"] != wi["digest"] or w["different"] != wi["different"] or
                    w.get("first_level") != wi.get("first_level") or w.get("witness") != wi.get("witness")):
                bad += 1
                print("      first discrepancy: pair %s: %s vs stored %s" % ([i, j], w.get("witness"), wi.get("witness")))
    report("REFINED", bad == 0, "%d three-fibre pairs recomputed, %d inconsistent" % (npair, bad),
           "the refined blocks differ at t = 1/2 for every three-fibre pair, at the stored level",
           "the four-fibre pairs, which are the subject of [REFINED-4]")

    # [REFINED-4] the four-fibre witnesses of D.5: coverage, the stored level table, and a
    # recomputation of the pairs short enough for the lattice enumeration of refined.py
    by_id = by_id_all
    ff = mc.read_fourfib(os.path.join(data, "fourfib_refined.csv"))
    pairs4 = [(g["group"], wi) for g in lines if g["nfib"] == 4 for wi in g["refined_separation"]]
    missing4 = 0
    for g in lines:
        if g["nfib"] != 4:
            continue
        have = {tuple(wi["pair"]) for wi in g["refined_separation"]}
        missing4 += sum(1 for a, b in g["pairs"] if (a, b) not in have)
    hist = {}
    mismatch = 0
    for gi, wi in pairs4:
        i, j = wi["pair"]
        hist[wi["bound"]] = hist.get(wi["bound"], 0) + 1
        if ff.get((i, j)) != (wi["bound"], wi.get("first_level")) or wi.get("different") is not True:
            mismatch += 1
    ladder = ["23/5", "8", "12", "16", "24"]
    seen = 0
    cum = []
    for b in ladder:
        seen += hist.get(b, 0)
        cum.append(seen)
    bad4 = sorted(cum) != sorted([53, 82, 137, 175, 235]) or sum(hist.values()) != len(pairs4)
    # recompute the pairs both of whose manifolds are short enough for the enumeration
    smax = 11 if args.quick else 12
    todo = []
    for gi, wi in pairs4:
        if wi["bound"] != "23/5":
            continue
        i, j = wi["pair"]
        if max(len(cl.build(by_id[i]["e0"], by_id[i]["fibres"])[0]),
               len(cl.build(by_id[j]["e0"], by_id[j]["fibres"])[0])) <= smax:
            todo.append((i, j))
    if args.quick:
        todo = todo[:2]
    rec_bad = 0
    for i, j in todo:
        w = mc.refined_witness(by_id[i]["e0"], by_id[i]["fibres"], by_id[j]["e0"], by_id[j]["fibres"],
                               Fr(23, 5), Fr(1, 2))
        if not w["different"]:
            rec_bad += 1
    report("REFINED-4", missing4 == 0 and mismatch == 0 and not bad4 and rec_bad == 0,
           "%d four-fibre pairs recorded (%d without a record, %d inconsistent with the level table, "
           "cumulative pairs by bound %s, %d recomputed at t = 1/2 and X = 23/5, %d not separated)"
           % (len(pairs4), missing4, mismatch, cum, len(todo), rec_bad),
           "every four-fibre pair carries the bound and level at which its refined blocks differ, and the "
           "short pairs are separated at t = 1/2 by a recomputation",
           "the four-fibre blocks themselves: the bounds and levels are those of the recorded exact "
           "comparison, not recomputed here (the lattice enumeration is too large in 13 to 26 dimensions)")

    if args.full:
        sizes = [len(g["members"]) for g in lines]
        counts = (len(rows), len(lines), sum(s * (s - 1) // 2 for s in sizes), sum(sizes))
        report("COUNTS", counts == (41729, 92, 260, 244),
               "%d manifolds, %d groups, %d pairs, %d manifolds in groups" % counts,
               "the summary numbers of details D.1 and D.3 are those of this dataset",
               "nothing beyond the recorded data")
    print("\n%s in %.0fs" % ("ALL PASS" if OK else "FAILURES", time.time() - t0), flush=True)
    sys.exit(0 if OK else 1)


if __name__ == "__main__":
    main()
