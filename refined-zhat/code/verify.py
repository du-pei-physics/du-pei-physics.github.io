#!/usr/bin/env python3
"""Verification of the published data and code: one entry point.

    python3 code/verify.py --selftest     check the installation: files, hashes, engine, imports (a few seconds)
    python3 code/verify.py --quick        every dataset, at the truncations of a laptop run (about 15 minutes)
    python3 code/verify.py --full         every dataset, at full truncation (about 95 minutes; see the table)

    python3 code/verify.py --list         the datasets, their verifiers and runtimes
    python3 code/verify.py --only census --quick

Each dataset keeps its own verifier (code/<dataset>/verify_<dataset>.py); this script runs them in
turn, streams their output, and prints for each dataset one line on what the checks prove and one on
what they leave open.  It does not replace the per-check lines: those are printed by the verifiers
themselves, with the same two statements per check.

Exit status: 0 if every check passed, 1 otherwise.  A failing check is a finding, not a crash: the
run continues with the other datasets and the failure is repeated in the summary.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import time

# no __pycache__ in the published tree: the selftest hashes every file under code/ and data/
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

DATASETS = [
    dict(
        name="series",
        verifier="series/verify_series.py",
        proves="the stored series of the five Brieskorn spheres, the two chambers of the tree of "
               "paper (3.23), the two sums over 49 labels of the pair A, B and the spin block of A "
               "are recomputed from (1.2)-(1.5) and (3.1)-(3.2) and agree; on multi-vertex trees the "
               "two routes of the engine (the m-sum and the lattice sum) agree, and t = 1 is the "
               "unrefined series (1.1); the closed forms (1.9), (2.4), (5.19) and Theorem 6 are met",
        does_not="the identities at all orders (every check is a truncation); the block of B in the "
                 "pair statement is not reproduced",
        quick="about 5 minutes",
        full="about 5 minutes",
    ),
    dict(
        name="further3",
        verifier="further3/verify_further3.py",
        proves="the q-series identities of further 3.1.1, 3.1.3, 3.1.5-3.1.8 on the one-line "
               "sum (eq:S235) at the page's truncations, the one-chamber series of the E8 "
               "plumbing and of [-1;-2;-3;-7] computed from the definition against the paper's "
               "closed forms (3.1.2), the level-one product of SU(2)-SU(5) and the large and "
               "boundary levels from the strata sum in two implementations (3.2.2, 3.2.3), the "
               "character variety against the classical curves at t = 1 and the Galois "
               "interpolation (3.3.1, 3.3.2), and the divergence of the termwise mirror image "
               "at k = 2 (3.4.1) with the three quadratic fields (3.4.2)",
        does_not="every check is a truncation; the q-series identities are checked modulo two "
                 "primes rather than exactly; the Wilson-line cases c = 1, 2 of 3.1.9 are not "
                 "compared with the coloured plumbing series (only c = 0 is), the periods of "
                 "3.3.2 are not recomputed, and 3.3.3, 3.3.4 (except c(1) = -125) and the "
                 "general conjecture of 3.3 are not checked",
        quick="about 3 minutes",
        full="about 11 minutes (measured)",
    ),
    dict(
        name="census",
        verifier="census/verify_census.py",
        proves="in the stated range the table is exactly the enumeration of details D.1, every row's "
               "plumbing, e and |H_1| follow from its Seifert data, the truncated blocks (window 24) "
               "are reproduced from (1.1), the coincidence groups are the certificate classes, the "
               "periodicity certificate of D.6.1 holds, and every one of the 260 labelled tests is "
               "recomputed, including the four pairs searched to the end by the pruned complete search",
        does_not="that no coincidence appears beyond the block cutoff; the four-fibre refined blocks "
                 "themselves are not recomputed (the stored level table is checked, and 14 pairs are "
                 "recomputed); that the search range is the intended one",
        quick="about 1 minute (reduced range alpha <= 9, |H_1| <= 80)",
        full="about 33 minutes",
    ),
    dict(
        name="operators+certificates",
        verifier="operators/verify_operators.py",
        proves="the stored difference equations annihilate the series of Sigma(2,3,7) and "
               "Sigma(2,3,13) to the stated orders, the order-7 relation of Sigma(2,5,7) is applied "
               "to the stored coefficients, the q->1 limits factor as printed, the q-Gosper and "
               "row certificates are exact Laurent-polynomial identities, the q-Gosper certificate of "
               "the order-7 equation of Sigma(2,3,13) is an exact Laurent-polynomial identity "
               "(2313-cert-exact, 2313-cert-stored, 2313-initial-exact), and the "
               "manifold records are the plumbings of details H.1",
        does_not="the equations at all orders except through the certificates; the relation of "
                 "Sigma(2,5,7) over Z[q,t]; the minimality of the order beyond the irreducibility "
                 "of the classical curve",
        quick="about 40 seconds",
        full="about 21 minutes",
    ),
    dict(
        name="roots_of_unity",
        verifier="roots_of_unity/verify_roots_of_unity.py",
        proves="the constant terms CT_g, the Gauss reciprocity of E.3.2, the dictionary of E.4.2, the "
               "split into refined Chern-Simons and wall terms, the frozen values of E.5.1 inside the "
               "hypothesis (H) and the counterexamples outside it are recomputed from the definitions",
        does_not="the finite part of the radial expansion; the limits of the wall ratio printed on the "
                 "page (the stored values, up to K = 482, approach them); the series behind "
                 "the frozen value (one route)",
        quick="2 seconds (the tables are read)",
        full="about 70 seconds",
    ),
    dict(
        name="asymptotics",
        verifier="asymptotics/verify_asymptotics.py",
        proves="the stored refined invariants agree with the star formula at sampled levels, the "
               "amplitudes are reproduced by an independent fit of the same levels, the support at "
               "b = 1 and |a_theta| = 1, the magnitude law |a(b)/a(1)| with the paper's Y, and "
               "Y_alpha(1) = 24 pi^2 a_alpha(2)/a_alpha(1) against the fibre over t = 1",
        does_not="the fit model itself (exponents, labels, CS) is an input; the phases only where "
                 "beta <= 1/2 determines them; the periods of eq. (5.35)",
        quick="1 second (the tables are read)",
        full="3 seconds",
    ),
    dict(
        name="proofs",
        verifier="proofs/verify_proofs.py",
        proves="the checks behind the statements of B.0.1, B.3.3, B.3.5-B.3.6, B.5, B.6, B.7, B.8 "
               "and C.1-C.6 of the details page: the stable limits, the Bailey form, the seed "
               "identity, the uniqueness, the star identity, the recursion of Sigma(2,3,7), the "
               "twisted and untwisted sphere tests and the classical identities, each exactly or at "
               "a stated truncation",
        does_not="eq. (3.29) for all k (checked for k <= 60); the torus-knot cases outside the listed "
                 "ones; the generic-t form of the conjecture; the non-simply-laced analogue of B.8",
        quick="about 4 minutes, 146 checks",
        full="about 17 minutes (B.8 alone about 14)",
    ),
]

OK = True


def files_of(folder):
    out = []
    for root, dirs, fs in os.walk(folder):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in fs:
            if f.endswith((".pyc", ".pyo")):
                continue
            p = os.path.join(root, f)
            out.append(os.path.relpath(p, ROOT))
    return sorted(out)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def report(ok, tag, msg, proves=None, notproves=None):
    global OK
    OK = OK and bool(ok)
    print("[%s] %-18s %s" % ("PASS" if ok else "FAIL", tag, msg), flush=True)
    if proves:
        print("      proves: %s" % proves, flush=True)
    if notproves:
        print("      does not prove: %s" % notproves, flush=True)


# ------------------------------------------------------------------ selftest
def selftest():
    print("Python %s at %s" % (sys.version.split()[0], sys.executable), flush=True)
    for mod in ("sympy", "mpmath", "numpy"):
        try:
            m = __import__(mod)
            report(True, "import", "%s %s" % (mod, getattr(m, "__version__", "?")),
                   "the library the numerical datasets need is available", None)
        except Exception as exc:
            report(False, "import", "%s not importable: %s" % (mod, exc), None, None)

    # the manifest: every published file, its size and its hash
    man = json.load(open(os.path.join(ROOT, "data", "MANIFEST.json")))
    bad = []
    listed = set(man["files"])
    for rel, rec in man["files"].items():
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p):
            bad.append("%s missing" % rel)
        elif os.path.getsize(p) != rec["size"] or sha256(p) != rec["sha256"]:
            bad.append("%s differs" % rel)
    on_disk = set(files_of(os.path.join(ROOT, "data")) + files_of(os.path.join(ROOT, "code")))
    extra = sorted(on_disk - listed - {"data/MANIFEST.json"})
    report(not bad and not extra, "manifest",
           "%d files hashed, %d wrong, %d not listed%s"
           % (len(listed), len(bad), len(extra), (": " + "; ".join((bad + extra)[:4])) if (bad or extra) else ""),
           "every published file is present and unchanged", "that the files are correct, only that they are the ones hashed")

    # the index: every dataset of index.json has its data folder and its verifier
    idx = json.load(open(os.path.join(ROOT, "data", "index.json")))
    miss = []
    for name, d in idx["datasets"].items():
        rels = [d.get("data_folder"), d.get("script")]
        for cmd in d.get("verify", {}).values():
            if isinstance(cmd, str):
                rels += [t for t in cmd.split() if t.endswith(".py")]
        for rel in rels:
            if rel and not os.path.exists(os.path.join(ROOT, rel)):
                miss.append("%s: %s" % (name, rel))
    report(not miss, "index", "%d datasets indexed, %d missing paths%s"
           % (len(idx["datasets"]), len(miss), (": " + "; ".join(miss[:4])) if miss else ""),
           "the machine-readable index points at files that exist", "nothing about their content")

    # the engine: the two routes of zhat.py and the unrefined limit
    sys.path.insert(0, HERE)
    import zhat as Z
    from fractions import Fraction as F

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

    tr = star(-1, [[-2], [-3], [-7]])
    m = Z.refined_series_m(tr, order=4)
    le = Z.refined_series_le(tr, order=4)
    report(m == le, "engine: routes", "Sigma(2,3,7): the m-sum (3.1) and the lattice sum (1.2) agree to order 4",
           "the two implementations of the engine agree on this tree",
           "the equality at higher order (the dataset verifier checks more trees and orders)")
    report(Z.at_t1(m) == Z.unrefined_series(tr, order=4), "engine: t=1",
           "Sigma(2,3,7): setting t = 1 in the refined series gives the unrefined series (1.1) to order 4",
           "the refined and the unrefined route agree on this tree", "the principal value (the average over chambers)")
    tr2 = Z.Tree([-3, -1, -3, -2, -5, -3], [(0, 2), (0, 3), (0, 1), (1, 4), (1, 5)])
    report(Z.refined_series_m(tr2, order=3) == Z.refined_series_le(tr2, order=3), "engine: 6 vertices",
           "the tree of paper (3.23): the two routes agree to order 3",
           "the m-sum and the lattice sum agree beyond the three-vertex case", "higher order")
    tr3 = Z.Tree([-2] * 4, [(0, 1), (1, 2), (2, 3)])
    report(tr3.det() == 5 and tr3.h1_order() == 5 and Z.invariant_factors(tr3.M) == [5], "engine: H_1",
           "the chain [-2,-2,-2,-2]: det M = -5, |H_1| = 5, invariant factors [5]",
           "the linking matrix, the determinant and the Smith normal form agree", "H_1 for other trees")

    # the census machinery: determinism of the blocks and the two searches agree on a small pair
    sys.path.insert(0, os.path.join(HERE, "census"))
    import censuslib as cl
    import affine as af
    b1 = cl.block_data(-2, ((5, 1), (5, 1), (5, 3)), 12)
    b2 = cl.block_data(-2, ((5, 1), (5, 1), (5, 3)), 12)
    report(b1 == b2, "census: blocks", "the block table of one manifold is deterministic (window 12)",
           "the integer block computation is reproducible", "that the blocks are correct (that is [BLOCKS] in the dataset verifier)")
    A = af.Labelled(-2, ((5, 1), (5, 1), (5, 3)), window=40)
    B = af.Labelled(-2, ((5, 1), (5, 2), (5, 3)), window=40)
    flat = af.affine_separation(A, B)
    dfs = af.affine_dfs(A, B)
    report(flat["affine_matches"] == dfs["affine_matches"] and dfs["exhaustive"], "census: searches",
           "one pair of manifolds: the flat enumeration and the pruned search find the same matches",
           "the pruned search (used where the flat one is too large) does not lose a candidate",
           "the same for the four large pairs (checked in the dataset verifier, [AFFINE-DFS])")

    print("\nSELFTEST %s" % ("PASS" if OK else "FAIL"), flush=True)
    return OK


# ---------------------------------------------------------------------- run
def run_one(d, mode, stream=True):
    path = os.path.join(HERE, d["verifier"])
    cmd = [sys.executable, "-B", path, "--" + mode]
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    t0 = time.time()
    print("\n" + "=" * 78)
    print("== %s   (%s --%s)" % (d["name"], d["verifier"], mode))
    print("=" * 78, flush=True)
    passed = failed = 0
    fails = []
    proc = subprocess.Popen(cmd, cwd=os.path.dirname(path), stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, bufsize=1, env=env)
    for line in proc.stdout:
        if stream:
            sys.stdout.write(line)
        s = line.strip()
        if re.match(r"^\[?PASS\b", s) or re.match(r"^\[[A-Za-z0-9.\-]+\]\s+PASS\b", s):
            passed += 1
        elif re.match(r"^\[?FAIL\b", s) or re.match(r"^\[[A-Za-z0-9.\-]+\]\s+FAIL\b", s):
            failed += 1
            fails.append(s[:120])
    proc.wait()
    dt = time.time() - t0
    ok = proc.returncode == 0 and failed == 0
    print("\n-- %s: %s  %d checks passed, %d failed, %.0f s"
          % (d["name"], "PASS" if ok else "FAIL", passed, failed, dt), flush=True)
    if fails:
        print("   first failing checks: %s" % "; ".join(fails[:3]), flush=True)
    print("   proves: %s" % d["proves"], flush=True)
    print("   does not prove: %s" % d["does_not"], flush=True)
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", action="store_true")
    g.add_argument("--quick", action="store_true")
    g.add_argument("--full", action="store_true")
    g.add_argument("--list", action="store_true")
    ap.add_argument("--only", action="append", default=None,
                    help="restrict --quick/--full to these datasets (repeatable)")
    args = ap.parse_args()

    if args.list:
        print("%-22s %-32s %-14s %s" % ("dataset", "verifier", "--quick", "--full"))
        for d in DATASETS:
            print("%-22s %-32s %-14s %s" % (d["name"], d["verifier"], d["quick"], d["full"]))
        return 0
    if args.selftest:
        return 0 if selftest() else 1

    mode = "quick" if args.quick else "full"
    print("Verification of data/ and code/: %s mode.  Python %s" % (mode, sys.version.split()[0]))
    print("Each dataset has its own verifier; every check prints PASS or FAIL and one line on what "
          "it proves and what it does not.")
    t0 = time.time()
    results = []
    for d in DATASETS:
        if args.only and d["name"] not in args.only and d["name"].split("+")[0] not in args.only:
            continue
        results.append((d["name"], run_one(d, mode)))
    print("\n" + "=" * 78)
    print("SUMMARY (%s mode, %.0f s)" % (mode, time.time() - t0))
    for name, ok in results:
        print("  %-22s %s" % (name, "PASS" if ok else "FAIL"))
    bad = [n for n, ok in results if not ok]
    if bad:
        print("\nFAILED: %s" % ", ".join(bad))
        print("A failed check is a finding about the data or the page; it is not suppressed here.")
    print("\nALL PASS" if not bad else "")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
