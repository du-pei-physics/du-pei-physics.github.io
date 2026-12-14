"""Run every proof-check script of this folder and summarise the result.

    python3 verify_proofs.py --quick      # a few minutes on a laptop
    python3 verify_proofs.py --full       # the same checks at larger truncation
    python3 verify_proofs.py --table      # print the check inventory as CSV

Each script prints, per check, PASS/FAIL and one line on what the check proves
and what it does not; this driver adds a summary, the runtime of each script,
and the exit code (non-zero if any check fails).

The child processes are started with this interpreter and inherit its sys.path,
so the same Python that runs this file must be able to import mpmath.
"""

import csv
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

SCRIPTS = [
    ("b0_stable_limit.py", "B.0.1", "stable limits of the coloured invariants"),
    ("b3_baileyform.py", "B.3.3", "plumbings, eigenvalue equation, T_delta and the Bailey form"),
    ("b3_seed_t1.py", "B.3.5-B.3.6", "seed identity of the left-handed trefoil at t = 1"),
    ("b5_unique.py", "B.5", "uniqueness of the kernel equations (Proposition prop:unique)"),
    ("b6_star.py", "B.6", "radial limit at t = q and the comparison eq:star"),
    ("b7_rec237.py", "B.7", "difference equation of Sigma(2,3,7) (eq:rec237)"),
    ("b8_sphere.py", "B.8", "sphere identity and the twisted sum"),
    ("classical_identities.py", "C.1", "classical identities, DLMF locators, Bailey pairs and (BL)"),
    ("kernel_series.py", "C.2-C.6", "kernel, Taylor coefficients, product formula, kernel form, Rogers"),
]


def run(script, mode):
    path = os.path.join(HERE, script)
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(p for p in sys.path if p)
    t0 = time.time()
    res = subprocess.run([sys.executable, path, mode], capture_output=True, text=True, env=env)
    return res, time.time() - t0


def parse(text):
    """[(status, name, proves, does_not)] from the output of one script."""
    out = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(("PASS ", "FAIL ")):
            status, name = line.split(" ", 1)
            proves = does = ""
            if i + 1 < len(lines) and lines[i + 1].strip().startswith("proves: "):
                proves = lines[i + 1].strip()[len("proves: "):]
            if i + 2 < len(lines) and lines[i + 2].strip().startswith("does not: "):
                does = lines[i + 2].strip()[len("does not: "):]
            out.append((status, name, proves, does))
            i += 3
        else:
            i += 1
    return out


def main(argv):
    if "--table" in argv:
        print("section,script,status,check,proves,does_not")
        for script, section, what in SCRIPTS:
            res, _ = run(script, "--quick")
            for status, name, proves, does in parse(res.stdout):
                q = lambda s: '"' + s.replace('"', "'") + '"'
                print("%s,%s,%s,%s,%s,%s" % (q(section), q(script), q(status), q(name), q(proves), q(does)))
        return 0

    mode = "--full" if "--full" in argv else "--quick"
    print("proof checks, mode %s" % mode)
    print("")
    total_pass = total_fail = 0
    rows = []
    all_checks = []
    for script, section, what in SCRIPTS:
        print("=" * 78)
        print("%s  (%s: %s)" % (script, section, what))
        print("=" * 78)
        res, dt = run(script, mode)
        sys.stdout.write(res.stdout)
        if res.returncode not in (0, 1):
            sys.stdout.write(res.stderr)
        checks = parse(res.stdout)
        npass = sum(1 for c in checks if c[0] == "PASS")
        nfail = sum(1 for c in checks if c[0] == "FAIL")
        total_pass += npass
        total_fail += nfail
        rows.append((script, section, npass, nfail, dt))
        all_checks.extend((section, script, c[0], c[1]) for c in checks)
        print("--> %s: %d passed, %d failed, %.1f s" % (script, npass, nfail, dt))
        print("")
    print("=" * 78)
    print("%-32s %-10s %6s %6s %8s" % ("script", "section", "pass", "fail", "seconds"))
    for script, section, npass, nfail, dt in rows:
        print("%-32s %-10s %6d %6d %8.1f" % (script, section, npass, nfail, dt))
    print("%-32s %-10s %6d %6d %8.1f" % ("total", "", total_pass, total_fail,
                                         sum(r[4] for r in rows)))
    print("")
    inv = os.path.join(HERE, "..", "..", "data", "proofs", "checks.csv")
    if mode == "--full":
        print("INFO the stored inventory checks.csv records the --quick truncations; it is compared in --quick mode only")
        print("")
        print("RESULT: %s" % ("all checks passed" if total_fail == 0 else "%d checks FAILED" % total_fail))
        return 0 if total_fail == 0 else 1
    try:
        with open(inv, newline="") as fh:
            stored = [(r["section"], r["script"], r["status"], r["check"]) for r in csv.DictReader(fh)]
        same = sorted(stored) == sorted(all_checks)
        print(("PASS " if same else "FAIL ") + "the stored inventory data/proofs/checks.csv matches a fresh run")
        print("      proves: every row of the published inventory is a check of a fresh run, with the same section, script and status")
        print("      does not: it does not re-derive the mathematical content of the checks, only that the inventory is current")
        if same:
            total_pass += 1
        else:
            total_fail += 1
    except OSError as exc:
        print("FAIL the stored inventory data/proofs/checks.csv could not be read: %s" % exc)
        print("      proves: nothing")
        print("      does not: the inventory is not verified")
        total_fail += 1
    print("")
    print("RESULT: %s" % ("all checks passed" if total_fail == 0 else "%d checks FAILED" % total_fail))
    return 0 if total_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
