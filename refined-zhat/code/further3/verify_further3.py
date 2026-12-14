#!/usr/bin/env python3
"""The checks of further section 3 (q-series and modularity), one entry point.

    python3 code/further3/verify_further3.py --quick     every check at a laptop truncation (about 3 minutes)
    python3 code/further3/verify_further3.py --full      every check at the truncations of the page (about 20 minutes)
    python3 code/further3/verify_further3.py --list      the checks and the statements they support
    python3 code/further3/verify_further3.py --only 3.1.7 --full

Each module of this folder computes one group of statements of the page
`further/3_qser.html` (3.1.1-3.1.9, 3.2.2-3.2.3, 3.3.1-3.3.2, 3.4.1-3.4.2) and
names the statement in every check.  Exit status 0 iff every check passed.

The printed format is the one of code/verify.py: one block per check,

    PASS   <tag>   <what was checked>
           proves: <what it establishes>
           does not prove: <what it leaves open>

and a failing check prints FAIL instead of PASS (a finding, not a crash: the
run continues).
"""
import argparse
import os
import platform
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

MODULES = [
    ("poincare", "3.1.1, 3.1.3, 3.1.5, 3.1.6, 3.1.7, 3.1.8: the q-series identities of "
                 "the one-line sum of the Poincare sphere"),
    ("e8ind", "3.1.2: the one-chamber series of the E8 plumbing and of [-1;-2;-3;-7], "
              "computed from the definition, against the paper's closed forms"),
    ("s237", "3.1.9: Sigma(2,3,7) with Wilson lines on the fibre of order seven"),
    ("level_one", "3.2.2, 3.2.3: the strata sum of the twisted index of SU(N) (field-theory"
                  " side), the level-one product formula, the large and boundary levels"),
    ("level_one_ind", "3.2.2, 3.2.3: a second implementation of the same sum, in exact "
                      "rational arithmetic"),
    ("charvar", "3.3.1, 3.3.2: the classical curve against the SL(2,C) character variety"),
    ("k2mock", "3.4.1, 3.4.2: the divergence of the termwise mirror image at k = 2 and the "
               "three real quadratic fields"),
]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="laptop truncations (about 3 minutes)")
    ap.add_argument("--full", action="store_true", help="the truncations of the page (about 20 minutes)")
    ap.add_argument("--only", default=None, help="only the modules whose name contains this")
    ap.add_argument("--list", action="store_true", help="print the modules and exit")
    a = ap.parse_args(argv)
    if a.list:
        for name, what in MODULES:
            print("%-14s %s" % (name, what))
        return 0
    mode = "full" if a.full else "quick"
    print("python %s | further section 3 | mode %s" % (platform.python_version(), mode))
    t0 = time.time()
    npass = nfail = 0
    failures = []
    for name, what in MODULES:
        if a.only and a.only not in name:
            continue
        mod = __import__(name)
        t1 = time.time()
        try:
            res = mod.run(mode)
        except Exception as exc:                     # a crash is a finding too
            print("FAIL   %s   module raised %r" % (name, exc))
            print("       proves: nothing")
            print("       does not prove: anything")
            nfail += 1
            failures.append(name)
            continue
        for d in res:
            ok = bool(d["cond"])
            npass += ok
            nfail += not ok
            print("%s   %s   %s" % ("PASS" if ok else "FAIL", d["tag"], d["what"]))
            print("       proves: %s" % d["proves"])
            print("       does not prove: %s" % d["does_not"])
            if not ok:
                failures.append(d["tag"])
        print("       [%s: %.1f s]" % (name, time.time() - t1))
        sys.stdout.flush()
    print("%d passed, %d failed, %.1f s" % (npass, nfail, time.time() - t0))
    if failures:
        print("FAILED: %s" % ", ".join(failures))
    return 0 if nfail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
