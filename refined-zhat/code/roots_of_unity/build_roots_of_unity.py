"""Build the roots-of-unity dataset (details E.3, E.4, E.5).

usage:  python build_roots_of_unity.py [--quick] [--out DIR]

Writes CSV / JSONL tables into DIR (default: ../../data/roots_of_unity relative to
this file).  --quick builds a small subset for testing (the full build is the default).

Precision: exact rational arithmetic (fractions / sympy) wherever the quantity is
rational; mpmath at the precision stated per file for the complex numbers.
"""
import argparse
import csv
import json
import os
import sys
import time
from fractions import Fraction

import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rtu_core as C                      # noqa: E402
import rtu_state_sum as SS                # noqa: E402


# ---------------------------------------------------------------- helpers

def frac_str(fr):
    return "%d/%d" % (fr.numerator, fr.denominator)


def cplx(x, digits=20):
    """(re, im) as strings with `digits` significant digits."""
    return mp.nstr(mp.re(x), digits), mp.nstr(mp.im(x), digits)


def rel_dev(a, b):
    return abs(a - b) / max(abs(a), abs(b), mp.mpf(1) ** 0)


# ---------------------------------------------------------------- E.3: the constant terms

def ct_exact(g):
    """CT_y (2 i sin(pi y))^{2-2g}, exactly.

    (2i sin(pi y))^{2-2g} = (-1)^{g-1} 4^{1-g} (sin u / u)^{-2(g-1)} with u = pi y, so the
    constant term in y is (-1)^{g-1}4^{1-g} [u^0](sin u/u)^{-2(g-1)}."""
    n = 2 * (g - 1)
    u = sp.symbols('u')
    S = sp.series(sp.sin(u) / u, u, 0, n + 1).removeO()
    ser = sp.series(S ** (-n), u, 0, n + 1).removeO()
    c0 = sp.expand(ser).coeff(u, n)
    return sp.Rational((-1) ** (g - 1), 4 ** (g - 1)) * sp.nsimplify(c0)


def ct_laurent_numeric(g):
    """The same constant term by an independent numerical Laurent expansion in y:
    c_0 = (2 i pi)^{2-2g} [y^{2g-2}] (sin(pi y)/(pi y))^{2-2g}."""
    old = mp.mp.dps
    mp.mp.dps = 30
    try:
        N = 2 * g - 2
        sk = [(-1) ** k * mp.pi ** (2 * k) / mp.factorial(2 * k + 1) for k in range(N + 1)]
        coefs = []
        for c in sk:
            coefs += [c, mp.mpf(0)]
        r = C.Laurent(0, coefs[:-1]) ** (-N)
        c0 = r.coefs[N] if N < len(r.coefs) else mp.mpc(0)
        return (2j * mp.pi) ** (2 - 2 * g) * c0
    finally:
        mp.mp.dps = old
        C.clear_caches()


def build_e3(outdir, quick):
    """The Gauss reciprocity table of E.3.2 and the constant terms CT_g."""
    # --- the constant terms, exactly and by a second route
    rows = []
    gmax = 4 if quick else 6
    for g in range(2, gmax + 1):
        ex = ct_exact(g)
        num = ct_laurent_numeric(g)
        rows.append(dict(g=g, ct_exact=frac_str(Fraction(int(ex.p), int(ex.q))),
                         ct_numeric=mp.nstr(num, 20),
                         ct_float=repr(float(ex))))
    write_csv(os.path.join(outdir, 'ct_values.csv'), rows,
              ['g', 'ct_exact', 'ct_numeric', 'ct_float'])

    # --- the table
    mp.mp.dps = 30
    CT = {g: mp.mpf(int(ct_exact(g).p)) / mp.mpf(int(ct_exact(g).q)) for g in range(2, gmax + 1)}
    rows = []
    glist = [2, 3] if quick else [2, 3, 4]
    plist = [1, 2] if quick else [1, 2, 3, 4, 5, 6, 7]
    Klist = [3, 5] if quick else list(range(3, 14))
    for g in glist:
        x = sp.Symbol('x')
        P = sp.Poly(sp.expand_func(sp.binomial(x + g - 2, 2 * g - 3)), x)
        Pk = [sp.Rational(c) for c in P.all_coeffs()][::-1]      # Pk[k] = coefficient of x^k
        for p in plist:
            T = p * Klist[0]  # placeholder; T depends on K below
            for K in Klist:
                T = p * K
                # exact Hurwitz-regularised weights G_r = sum_k P_k (-T^k B_{k+1}(r/T)/(k+1))
                Gr = []
                for r in range(1, T + 1):
                    ssum = sp.Rational(0)
                    for k, Pc in enumerate(Pk):
                        if Pc == 0:
                            continue
                        ssum += Pc * (-T ** k) * sp.bernoulli(k + 1, sp.Rational(r, T)) / (k + 1)
                    Gr.append(ssum)
                Fb = []
                for b in range(p):
                    tot = mp.mpc(0)
                    for r in range(1, T + 1):
                        c = (1 if r % p == b else 0) + (1 if (-r) % p == b else 0)
                        if c == 0:
                            continue
                        gr = Gr[r - 1]
                        tot += c * C.e(mp.mpf(r * r) / T) * (mp.mpf(int(gr.p)) / mp.mpf(int(gr.q)))
                    Fb.append(tot / 2)
                left = mp.mpc(0)
                leftreg = mp.mpc(0)
                for n in range(2 * K):
                    ph = C.e(-mp.mpf(p * n * n) / (4 * K))
                    if n % K == 0:
                        left += CT[g] * ph
                    else:
                        left += (2j * mp.sin(mp.pi * n / K)) ** (2 - 2 * g) * ph
                        leftreg += (2j * mp.sin(mp.pi * n / K)) ** (2 - 2 * g) * ph
                rhs = (mp.sqrt(mp.mpf(2 * K) / p) * C.e(-mp.mpf(1) / 8)
                       * mp.fsum([C.e(mp.mpf(K * j * j) / p) *
                                  mp.fsum([C.e(mp.mpf(2 * b * j) / p) * Fb[b] for b in range(p)])
                                  for j in range(p)]))
                omit = CT[g] * (1 + C.e(-mp.mpf(p * K) / 4))
                rec = dict(g=g, p=p, K=K)
                rec['left_re'], rec['left_im'] = cplx(left)
                rec['right_re'], rec['right_im'] = cplx(rhs)
                rec['rel_dev'] = mp.nstr(rel_dev(left, rhs), 3)
                rec['omitted_re'], rec['omitted_im'] = cplx(omit)
                rec['regular_only_re'], rec['regular_only_im'] = cplx(leftreg)
                rec['dev_regular'] = mp.nstr(rel_dev(leftreg, rhs - omit), 3)
                rows.append(rec)
    write_csv(os.path.join(outdir, 'e3_gauss_reciprocity.csv'), rows,
              ['g', 'p', 'K', 'left_re', 'left_im', 'right_re', 'right_im', 'rel_dev',
               'omitted_re', 'omitted_im', 'regular_only_re', 'regular_only_im', 'dev_regular'])
    return rows


def build_e4(outdir, quick):
    """E.4: the dictionary (exact), the split into refined CS + wall terms, the wall ratio."""
    # ---- the dictionary, exactly in q^{1/2}
    Q = sp.symbols('Q')
    br = lambda n: (Q ** n - Q ** (-n)) / (Q - Q ** (-1))     # [n], q = Q^2
    rows = []
    bs = [1, 2] if quick else [1, 2, 3, 4]
    lams = range(0, 5) if quick else range(0, 10)
    for b in bs:
        for lam in lams:
            M = sp.prod([br(lam + b + m) / br(b + m) for m in range(b)])
            g = sp.prod([br(lam + b + m) / br(lam + b - m) for m in range(b)])
            pre = sp.prod([Q ** (-(b + m)) - Q ** (b + m) for m in range(b)])
            Shat = sp.cancel(pre * M)
            Delta = sp.prod([(1 - Q ** (2 * (lam + b + j))) * (1 - Q ** (2 * (j - lam - b)))
                             for j in range(b)])
            c = (-1) ** b * Q ** (-b * (b - 1))
            dic = sp.simplify(sp.cancel(Shat ** 2 / g - c * Delta)) == 0
            # Rogers form: M_lambda(t^rho) = q^{-lambda b/2} (t^2;q)_lambda/(t;q)_lambda, t = q^b
            lhs = sp.prod([br(lam + b + m) / br(b + m) for m in range(b)])
            rhs = Q ** (-lam * b) * sp.prod([(1 - Q ** (2 * (2 * b + i))) for i in range(lam)]) / \
                sp.prod([(1 - Q ** (2 * (b + i))) for i in range(lam)])
            rob = sp.simplify(sp.cancel(lhs - rhs)) == 0
            rows.append(dict(b=b, lam=lam, dictionary_exact=bool(dic), rogers_exact=bool(rob)))
    write_csv(os.path.join(outdir, 'e4_dictionary.csv'), rows,
              ['b', 'lam', 'dictionary_exact', 'rogers_exact'])

    # ---- the statement at 40 digits
    old = mp.mp.dps
    mp.mp.dps = 40
    C.clear_caches()
    try:
        rows = []
        betas = [1] if quick else [1, 2, 3]
        for beta in betas:
            Ks = [2 * beta + 2] if quick else list(range(2 * beta + 2, 2 * beta + 12))
            gs = [2] if quick else [0, 1, 2, 3]
            ps = [1] if quick else [1, 2, 3, 4]
            for K in Ks:
                D = C.cs_data(beta, K)
                for g in gs:
                    for p in ps:
                        nonwall, wall, rhs, Wg = C.split_sides(beta, K, g, p, D)
                        rec = dict(beta=beta, K=K, g=g, p=p)
                        rec['nonwall_re'], rec['nonwall_im'] = cplx(nonwall)
                        rec['rhs_re'], rec['rhs_im'] = cplx(rhs)
                        rec['dev_split'] = mp.nstr(rel_dev(nonwall, rhs), 3)
                        rec['wall_re'], rec['wall_im'] = cplx(wall)
                        rec['Wg_re'], rec['Wg_im'] = cplx(Wg)
                        rec['dev_wall'] = mp.nstr(rel_dev(wall, Wg), 3)
                        rows.append(rec)
        write_csv(os.path.join(outdir, 'e4_refined_cs.csv'), rows,
                  ['beta', 'K', 'g', 'p', 'nonwall_re', 'nonwall_im', 'rhs_re', 'rhs_im',
                   'dev_split', 'wall_re', 'wall_im', 'Wg_re', 'Wg_im', 'dev_wall'])
    finally:
        mp.mp.dps = old
        C.clear_caches()

    # ---- the size of the wall term (beta = 1, g = 2, p = 1)
    old = mp.mp.dps
    mp.mp.dps = 30
    try:
        rows = []
        Ks = list(range(5, 21)) if quick else (list(range(5, 41)) + [60, 80, 120, 160, 200,
                                                                    240, 320, 400, 480, 481,
                                                                    62, 82, 122, 162, 242, 322, 402, 482])
        for K in Ks:
            nonwall, wall, rhs, Wg = C.split_sides(1, K, 2, 1)
            rows.append(dict(K=K, K_mod_4=K % 4,
                             ratio_abs=mp.nstr(abs(Wg / rhs), 12)))
        write_csv(os.path.join(outdir, 'e4_wall_ratio.csv'), rows,
                  ['K', 'K_mod_4', 'ratio_abs'])
    finally:
        mp.mp.dps = old
        C.clear_caches()


def build_e5(outdir, quick):
    """E.5: frozen values against the prediction of E.5.1."""
    old = mp.mp.dps
    mp.mp.dps = 25
    C.clear_caches()
    try:
        trees = [
            # (name, weights, edges, genera, satisfies (H) for beta >= 1, K >= 2 beta + 2)
            ('single vertex [1] genus 0', [-1], [], [0], True),
            ('chain [2][1]', [-2, -1], [(0, 1)], [0, 0], True),
            ('chain [2][1] genus 1 on leaf 2', [-2, -1], [(0, 1)], [1, 0], True),
            ('edge blow-up [3][1][2]', [-3, -1, -2], [(0, 1), (1, 2)], [0, 0, 0], True),
            ('leaf blow-up [2][2][1]', [-2, -2, -1], [(0, 1), (1, 2)], [0, 0, 0], True),
            ('star (2,3,7) centre genus 0', [-1, -2, -3, -7], [(0, 1), (0, 2), (0, 3)],
             [0, 0, 0, 0], True),
            ('single vertex [1] genus 1', [-1], [], [1], False),
            ('single vertex [1] genus 2', [-1], [], [2], False),
            ('chain [2] genus 1 [1][3] genus 1', [-2, -1, -3], [(0, 1), (1, 2)], [1, 0, 1], False),
            ('star (2,3,7) genus 1 on the legs 2 and 3', [-1, -2, -3, -7],
             [(0, 1), (0, 2), (0, 3)], [0, 1, 1, 0], False),
        ]
        levels = [(1, 9), (2, 11)] if quick else [(1, 7), (1, 8), (1, 9), (2, 9), (2, 10),
                                                  (2, 11), (3, 10), (3, 11), (4, 12)]
        rows = []
        for name, w, ed, ge, inH in trees:
            T = SS.tree_data(w, ed, ge)
            if T['det'] not in (1, -1):
                continue
            for (beta, K) in levels:
                if K < 2 * beta + 2:
                    continue
                V = SS.as_vectors(beta, K)
                Sh = SS.Shat_matrix(beta, K, V)
                Mz = SS.M_zeta(beta, K, w, ed, ge, T=T)
                Z = SS.Z_AS_tree(beta, K, w, ed, ge, T=T, V=V, Sh=Sh)
                pred = SS.prediction(beta, K, T, Z, V)
                rec = dict(tree=name, weights=w, edges=[list(x) for x in ed], genera=ge,
                           beta=beta, K=K, s=T['s'], genus=T['genus'], det=int(T['det']),
                           X=int(T['X']), satisfies_H=bool(inH))
                rec['M_re'], rec['M_im'] = cplx(Mz)
                rec['pred_re'], rec['pred_im'] = cplx(pred)
                rec['ratio_re'], rec['ratio_im'] = cplx(Mz / pred)
                rows.append(rec)
        write_jsonl(os.path.join(outdir, 'e5_frozen.jsonl'), rows)
    finally:
        mp.mp.dps = old
        C.clear_caches()


def write_csv(path, rows, fields):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in fields})
    print('wrote', os.path.basename(path), len(rows), 'rows')


def write_jsonl(path, rows):
    with open(path, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, sort_keys=True) + '\n')
    print('wrote', os.path.basename(path), len(rows), 'records')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--out', default=os.path.join(HERE, '..', '..', 'data', 'roots_of_unity'))
    ap.add_argument('--only', default='')
    a = ap.parse_args()
    outdir = os.path.abspath(a.out)
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    only = set(a.only.split(',')) if a.only else None
    if only is None or 'e3' in only:
        build_e3(outdir, a.quick)
    if only is None or 'e4' in only:
        build_e4(outdir, a.quick)
    if only is None or 'e5' in only:
        build_e5(outdir, a.quick)
    print('done in %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
