#!/usr/bin/env python3
"""Build the census dataset of the online notes: the negative-definite Seifert plumbings in
the range of details D.1, their blocks (paper eq. (1.1)) and the coincidence groups (D.3).

    python3 make_census.py --full     # writes seifert_manifolds.csv.gz and coincidence_groups.jsonl
    python3 make_census.py --quick    # the reduced range of verify_census.py --quick

Output (relative to the data folder given by --out, default ../data/census):
  seifert_manifolds.csv.gz   one row per manifold
  coincidence_groups.jsonl   one line per group of manifolds with equal multisets of blocks

Exact integer arithmetic throughout (see censuslib.py); no floating point is used.
"""
import argparse
import csv
import gzip
import io
import json
import os
import sys
import time
from itertools import combinations_with_replacement

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import censuslib as cl

AFFINE_WINDOW = 60
BRUTE_CAP = 200000

FULL = dict(amax=13, hmax=200, e0s=(-1, -2, -3))
QUICK = dict(amax=9, hmax=80, e0s=(-1, -2, -3))


def enumerate_manifolds(amax, hmax, e0s=(-1, -2, -3)):
    """Normalised Seifert data (e0; (alpha_i, omega_i)), 3 or 4 fibres, e < 0, |H_1| <= hmax.

    Fibres are unordered (sorted), 2 <= alpha <= amax, 1 <= omega < alpha, gcd(alpha, omega) = 1.
    The star plumbing is negative definite iff e < 0, and then |H_1| = -e prod alpha_i.
    """
    fib = [(a, w) for a in range(2, amax + 1) for w in range(1, a) if cl.gcd(a, w) == 1]
    for n in (3, 4):
        for combo in combinations_with_replacement(fib, n):
            P = 1
            for a, w in combo:
                P *= a
            S = sum(w * (P // a) for a, w in combo)
            for e0 in e0s:
                H = -(e0 * P + S)
                if 1 <= H <= hmax:
                    yield e0, combo, H


def manifold_json(e0, fibres):
    return json.dumps([e0, [[a, w] for a, w in fibres]], separators=(",", ":"))


def records(amax, hmax, e0s=FULL["e0s"], window=cl.DEFAULT_WINDOW, progress=False):
    """One record per manifold: geometry, H_1, blocks fingerprint and certificate digest."""
    out = []
    t0 = time.time()
    for i, (e0, fibres, H) in enumerate(enumerate_manifolds(amax, hmax, e0s)):
        weights, edges, leaves, M, Mi, Ci, det = cl.scaled_matrices(e0, fibres)
        assert det == H
        inv = cl.invariant_factors(M)
        p = 1
        for d in inv:
            p *= d
        assert p == det
        det_b, blocks = cl.block_data(e0, fibres, window)
        assert det_b == H
        e, _ = cl.e_and_det(e0, fibres)
        out.append(dict(id=i, e0=e0, fibres=fibres, H1=H, inv=inv, weights=weights, edges=edges,
                        e=e, nt=sum(len(b) for b in blocks.values()),
                        fp=cl.fingerprint(det, blocks),
                        cd=cl.certificate_digest(e0, fibres)))
        if progress and i and i % 5000 == 0:
            print("  %d manifolds, %.0fs" % (i, time.time() - t0), flush=True)
    return out


def write_csv(recs, path):
    # mtime = 0: the archive carries no date and the same table gives the same bytes
    with io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "e0", "nfib", "alpha1", "omega1", "alpha2", "omega2", "alpha3", "omega3",
                    "alpha4", "omega4", "e", "H1", "H1_invariants", "weights", "edges", "manifold"])
        for r in recs:
            fs = list(r["fibres"]) + [(None, None)] * (4 - len(r["fibres"]))
            row = [r["id"], r["e0"], len(r["fibres"])]
            for a, b in fs:
                row += ["" if a is None else a, "" if b is None else b]
            row += ["%d/%d" % (r["e"].numerator, r["e"].denominator), r["H1"],
                    json.dumps(r["inv"], separators=(",", ":")),
                    json.dumps(r["weights"], separators=(",", ":")),
                    json.dumps([list(x) for x in r["edges"]], separators=(",", ":")),
                    manifold_json(r["e0"], r["fibres"])]
            w.writerow(row)




import collections
import hashlib
from fractions import Fraction as Fr

import refined as rf
import affine as af


# ---------------------------------------------------------------- coincidence groups
def build_groups(recs):
    """Group the manifolds by the multiset of their blocks (fingerprint digest), then accept a
    candidate group only when all its members share the all-order certificate (digest)."""
    buckets = {}
    for r in recs:
        buckets.setdefault(r["fp"], []).append(r["id"])
    cand = [(k, v) for k, v in buckets.items() if len(v) > 1]
    groups = []
    rejected = 0
    for k, v in cand:
        sub = {}
        for i in v:
            sub.setdefault(recs[i]["cd"], []).append(i)
        for cd, mem in sub.items():
            if len(mem) > 1:
                groups.append(sorted(mem))
            else:
                rejected += 1
    groups.sort(key=lambda g: (len(recs[g[0]]["fibres"]), recs[g[0]]["e0"], recs[g[0]]["fibres"]))
    return groups, len(cand), rejected


def rle(listed):
    """run-length encoding of the certificate data (a multiset over the labels)."""
    out = []
    for ent in listed:
        cur = [[int(x) for x in e] + [int(v)] for e, v in ent]
        if out and out[-1][1] == cur:
            out[-1][0] += 1
        else:
            out.append([1, cur])
    return out


def refined_digest(blocks):
    items = sorted((g, d, tuple(sorted(c.items()))) for g, d, c in blocks.values())
    h = hashlib.sha256()
    for g, d, c in items:
        h.update(("%s|%s|" % (g, d)).encode())
        h.update(";".join("%s:%s" % (k, v) for k, v in c).encode())
        h.update(b"\n")
    return h.hexdigest()


def levels(blocks):
    lv = {}
    for g, d, c in blocks.values():
        for k, v in c.items():
            lv.setdefault(d + k, []).append((g, v))
    return lv


def refined_witness(e0A, fsA, e0B, fsB, X=Fr(23, 5), t=Fr(1, 2)):
    """Exact comparison of the two refined block multisets at t; the first level at which they
    differ, with a block of the first manifold that has no partner at that level."""
    wA, eA, _ = cl.build(e0A, fsA)
    wB, eB, _ = cl.build(e0B, fsB)
    blA, bA, fA = rf.refined_blocks(wA, eA, t, X)
    blB, bB, fB = rf.refined_blocks(wB, eB, t, X)
    lA, lB = levels(blA), levels(blB)
    out = {"t": str(t), "bound": str(X), "digest": [refined_digest(blA), refined_digest(blB)],
           "lowest_exponent": [str(fA), str(fB)], "different": False}
    for L in sorted(set(lA) | set(lB)):
        a = collections.Counter(lA.get(L, []))
        b = collections.Counter(lB.get(L, []))
        if a != b:
            only = sorted((a - b).items())
            out["different"] = True
            out["first_level"] = str(L)
            if only:
                g, v = only[0][0]
                out["witness"] = {"manifold": "first", "gamma": str(g), "level": str(L),
                                  "coefficient": str(v)}
            break
    return out


# ---------------------------------------------------------------- output
def read_fourfib(path):
    """{(id_a, id_b): (smallest bound at which the refined blocks differ, first differing level)}.

    The four-fibre refined blocks are not recomputed here: the lattice sum of a four-fibre block runs
    over 13 to 26 coordinates, and its truncation is out of reach of the enumeration of refined.py
    (see the README).  The bounds and levels are the ones of the exact comparison recorded with the
    paper, loaded from fourfib_refined.csv next to the group file; verify_census.py checks them.
    """
    if not os.path.exists(path):
        return {}
    out = {}
    with open(path) as f:
        for d in csv.DictReader(f):
            out[(int(d["id_a"]), int(d["id_b"]))] = (d["separates_at"], d["first_level"] or None)
    return out


def write_groups(recs, groups, path, X=Fr(23, 5), t=Fr(1, 2)):
    fourfib = read_fourfib(os.path.join(os.path.dirname(os.path.abspath(path)), "fourfib_refined.csv"))
    with open(path, "w") as f:
        for gi, mem in enumerate(groups):
            r0 = recs[mem[0]]
            det, period, pre, listed = cl.certificate(r0["e0"], r0["fibres"])
            lab = {i: af.Labelled(recs[i]["e0"], recs[i]["fibres"], window=AFFINE_WINDOW) for i in mem}
            pairs = []
            for a in range(len(mem)):
                for b in range(a + 1, len(mem)):
                    i, j = mem[a], mem[b]
                    sep = af.affine_separation(lab[i], lab[j])
                    bru = af.brute_force_maps(lab[i], lab[j], cap=BRUTE_CAP)
                    pairs.append({"pair": [i, j], "affine": sep, "brute_force": bru})
            ref = []
            if len(r0["fibres"]) == 3:
                for pa in pairs:
                    i, j = pa["pair"]
                    wit = refined_witness(recs[i]["e0"], recs[i]["fibres"], recs[j]["e0"], recs[j]["fibres"], X, t)
                    wit["pair"] = [i, j]
                    wit["kind"] = "blocks"
                    ref.append(wit)
            else:
                for pa in pairs:
                    i, j = pa["pair"]
                    hit = fourfib.get((i, j))
                    if hit is None:
                        continue
                    rec = {"pair": [i, j], "t": str(t), "bound": hit[0], "different": True,
                           "kind": "level", "source": "earlier exact comparison"}
                    if hit[1]:
                        rec["first_level"] = hit[1]
                    ref.append(rec)
            line = {
                "group": gi,
                "nfib": len(r0["fibres"]),
                "H1": r0["H1"],
                "H1_invariants": r0["inv"],
                "members": mem,
                "manifolds": [manifold_json(recs[i]["e0"], recs[i]["fibres"]) for i in mem],
                "pairs": [[mem[a], mem[b]] for a in range(len(mem)) for b in range(a + 1, len(mem))],
                "certificate": {"det": det, "period": period, "pre": "%d/%d" % (pre.numerator, pre.denominator),
                                "digest": r0["cd"],
                                "member_digests": [recs[i]["cd"] for i in mem],
                                "labels": r0["H1"], "entries": rle(listed)},
                "affine_test": pairs,
                "refined_separation": ref,
            }
            f.write(json.dumps(line, separators=(",", ":")) + "\n")
            if gi % 10 == 0:
                print("  group", gi, flush=True)



def groups_from_csv(csv_path, out_path, progress=False):
    """Rebuild coincidence_groups.jsonl from the table alone (blocks and certificates recomputed)."""
    recs = []
    with gzip.open(csv_path, "rt") as f:
        head = f.readline()
        import csv as _csv
        for d in _csv.DictReader(f, fieldnames=head.rstrip("\n").split(",")):
            fs = tuple((int(d["alpha%d" % i]), int(d["omega%d" % i])) for i in (1, 2, 3, 4)
                       if d["alpha%d" % i])
            recs.append(dict(id=int(d["id"]), e0=int(d["e0"]), fibres=fs, H1=int(d["H1"]),
                             inv=json.loads(d["H1_invariants"]), e=d["e"], cd=None, fp=None))
    t0 = time.time()
    for r in recs:
        det, blocks = cl.block_data(r["e0"], r["fibres"])
        assert det == r["H1"]
        r["fp"] = cl.fingerprint(det, blocks)
        r["cd"] = cl.certificate_digest(r["e0"], r["fibres"])
        if progress and r["id"] and r["id"] % 5000 == 0:
            print("  %d manifolds, %.0fs" % (r["id"], time.time() - t0), flush=True)
    groups, ncand, rejected = build_groups(recs)
    print("candidate buckets", ncand, "groups", len(groups),
          "pairs", sum(len(g) * (len(g) - 1) // 2 for g in groups),
          "manifolds", sum(len(g) for g in groups), "rejected", rejected, flush=True)
    write_groups(recs, groups, out_path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="reduced range (alpha <= 9, |H_1| <= 80)")
    ap.add_argument("--full", action="store_true", help="range of details D.1")
    ap.add_argument("--groups-only", action="store_true", help="rebuild the group file from the table")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "..", "data", "census"))
    args = ap.parse_args()
    if not args.quick and not args.full:
        ap.error("give --quick or --full")
    cfg = QUICK if args.quick else FULL
    out = os.path.abspath(args.out)
    os.makedirs(out, exist_ok=True)
    if args.groups_only:
        groups_from_csv(os.path.join(out, "seifert_manifolds.csv.gz"),
                        os.path.join(out, "coincidence_groups.jsonl"), progress=True)
        print("done", flush=True)
        return
    t0 = time.time()
    recs = records(cfg["amax"], cfg["hmax"], cfg["e0s"], progress=True)
    print("manifolds", len(recs), "%.0fs" % (time.time() - t0), flush=True)
    write_csv(recs, os.path.join(out, "seifert_manifolds.csv.gz"))
    print("csv written %.0fs" % (time.time() - t0), flush=True)
    groups, ncand, rejected = build_groups(recs)
    print("candidate buckets", ncand, "groups", len(groups),
          "pairs", sum(len(g) * (len(g) - 1) // 2 for g in groups),
          "manifolds", sum(len(g) for g in groups), "rejected", rejected, flush=True)
    write_groups(recs, groups, os.path.join(out, "coincidence_groups.jsonl"))
    print("done %.0fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
