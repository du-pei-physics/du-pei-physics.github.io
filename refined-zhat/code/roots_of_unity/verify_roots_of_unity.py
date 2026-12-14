"""Verification of the roots-of-unity dataset (details sections E.3, E.4, E.5).

usage:  python verify_roots_of_unity.py --quick     (a few minutes on a laptop)
        python verify_roots_of_unity.py --full      (about 3 minutes)

Each check recomputes a quantity from the definitions and compares it with the stored
table; PASS/FAIL is printed together with what the check proves and what it does not.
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
import rtu_core as C          # noqa: E402
import rtu_state_sum as SS    # noqa: E402
import build_roots_of_unity as B   # noqa: E402  (only for ct_exact / ct_laurent_numeric)

DATA = os.path.abspath(os.path.join(HERE, '..', '..', 'data', 'roots_of_unity'))
FAILS = []


def report(tag, ok, text):
    print(('PASS ' if ok else 'FAIL ') + tag + ' ' + text)
    if not ok:
        FAILS.append(tag)


def cplx(re, im):
    return mp.mpc(mp.mpf(re), mp.mpf(im))


def read_csv(name):
    with open(os.path.join(DATA, name)) as f:
        return list(csv.DictReader(f))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--full', action='store_true')
    a = ap.parse_args()
    t0 = time.time()

    # ---------------------------------------------------------------- E.3 constant terms
    rows = read_csv('ct_values.csv')
    ok = True
    for r in rows:
        g = int(r['g'])
        ex = B.ct_exact(g)
        num = B.ct_laurent_numeric(g)
        ok &= (r['ct_exact'] == '%d/%d' % (ex.p, ex.q))
        ok &= abs(mp.mpc(num) - mp.mpc((int(ex.p), 0)) / int(ex.q)) < 10 ** -25
    report('[CT]', ok, 'the Laurent constant terms CT_g of (2i sin pi y)^{2-2g} agree with the '
                       'stored exact fractions and with an independent numerical expansion '
                       '(%d values); it does not check the identity of E.3.2.' % len(rows))

    # ---------------------------------------------------------------- E.3.2 table
    rows = read_csv('e3_gauss_reciprocity.csv')
    mp.mp.dps = 30
    C.clear_caches()
    sel = rows[:6] if a.quick else rows
    worst, bad = mp.mpf(0), 0
    for r in sel:
        g, p, K = int(r['g']), int(r['p']), int(r['K'])
        x = sp.Symbol('x')
        P = sp.Poly(sp.expand_func(sp.binomial(x + g - 2, 2 * g - 3)), x)
        Pk = [sp.Rational(c) for c in P.all_coeffs()][::-1]
        T = p * K
        Gu = [sum(Pk[k] * (-T) ** k * sp.bernoulli(k + 1, sp.Rational(t, T)) / (k + 1)
                  for k in range(len(Pk))) for t in range(1, T + 1)]
        Fb = []
        for b in range(p):
            tot = mp.mpc(0)
            for t in range(1, T + 1):
                c = (1 if t % p == b else 0) + (1 if (-t) % p == b else 0)
                if c:
                    tot += c * C.e(mp.mpf(t * t) / T) * (mp.mpf(int(Gu[t - 1].p)) / mp.mpf(int(Gu[t - 1].q)))
            Fb.append(tot / 2)
        left = mp.mpc(0)
        for n in range(2 * K):
            ph = C.e(-mp.mpf(p * n * n) / (4 * K))
            if n % K == 0:
                cg = B.ct_exact(g)
                left += mp.mpf(int(cg.p)) / mp.mpf(int(cg.q)) * ph
            else:
                left += (2j * mp.sin(mp.pi * n / K)) ** (2 - 2 * g) * ph
        right = (mp.sqrt(mp.mpf(2 * K) / p) * C.e(-mp.mpf(1) / 8)
                 * mp.fsum([C.e(mp.mpf(K * j * j) / p) *
                            mp.fsum([C.e(mp.mpf(2 * b * j) / p) * Fb[b] for b in range(p)])
                            for j in range(p)]))
        dev = abs(left - right) / max(abs(left), abs(right), mp.mpf(1))
        worst = max(worst, dev)
        bad += dev > mp.mpf(10) ** -20
        bad += abs(left - cplx(r['left_re'], r['left_im'])) > 10 ** -15 * max(1, abs(left))
    report('[E3.2]', bad == 0, 'the Gauss reciprocity of E.3.2 (Hurwitz-regularised blocks against the '
                               '2K-label sum) holds on %d cases, worst relative deviation %.1e; it does '
                               'not check the Mellin input cited for E.3.1.' % (len(sel), float(worst)))

    # ---------------------------------------------------------------- E.4 dictionary (exact)
    rows = read_csv('e4_dictionary.csv')
    Q = sp.symbols('Q')
    br = lambda n: (Q ** n - Q ** (-n)) / (Q - Q ** (-1))
    sel = [r for r in rows if int(r['b']) <= 2 and int(r['lam']) <= 4] if a.quick else rows
    ok = True
    for r in sel:
        b, lam = int(r['b']), int(r['lam'])
        M = sp.prod([br(lam + b + m) / br(b + m) for m in range(b)])
        g = sp.prod([br(lam + b + m) / br(lam + b - m) for m in range(b)])
        pre = sp.prod([Q ** (-(b + m)) - Q ** (b + m) for m in range(b)])
        Shat = sp.cancel(pre * M)
        Dl = sp.prod([(1 - Q ** (2 * (lam + b + j))) * (1 - Q ** (2 * (j - lam - b))) for j in range(b)])
        cc = (-1) ** b * Q ** (-b * (b - 1))
        ok &= sp.simplify(sp.cancel(Shat ** 2 / g - cc * Dl)) == 0
        ok &= (r['dictionary_exact'] == 'True')
    report('[DICT]', ok, 'Shat_lambda^2/g_lambda = (-1)^b q^{-b(b-1)/2} Delta_b(q^{lambda+b}) holds '
                         'exactly in q^{1/2} on %d stored (b, lambda) pairs; exact algebra, so it '
                         'proves the dictionary and nothing about the numerics at q = zeta.' % len(sel))

    # ---------------------------------------------------------------- E.4 split at q = zeta
    mp.mp.dps = 40
    C.clear_caches()
    rows = read_csv('e4_refined_cs.csv')
    sel = [r for r in rows if int(r['beta']) == 1 and int(r['K']) == 4] if a.quick else rows
    worst_s, worst_w = mp.mpf(0), mp.mpf(0)
    for r in sel:
        beta, K, g, p = int(r['beta']), int(r['K']), int(r['g']), int(r['p'])
        nw, wl, rhs, Wg = C.split_sides(beta, K, g, p)
        worst_s = max(worst_s, abs(nw - rhs) / max(abs(nw), abs(rhs), mp.mpf(1)))
        worst_w = max(worst_w, abs(wl - Wg) / max(abs(wl), abs(Wg), mp.mpf(1)))
    report('[E4.2]', worst_s < mp.mpf(10) ** -30 and worst_w < mp.mpf(10) ** -30,
           'on %d cases the non-wall part equals 2(-1)^{g-1}c_K^{g-1}Z_AS(g,p) (worst %.1e) and the '
           'wall part equals the printed W_g(p) (worst %.1e); it does not check the arithmetic of the '
           'series the two sides come from.' % (len(sel), float(worst_s), float(worst_w)))

    # ---------------------------------------------------------------- E.4 wall constant terms, second route
    # c_n(g) = CT_y[(-1)^{g-1} Delta_{beta+1}(zeta^n e(y))^{1-g}] as the mean of the function over a small
    # circle |y| = r around y = 0 (trapezoid rule; the other poles are at distance >= 1/K, so it converges
    # geometrically). Independent of the series expansion in rtu_core.ct_wall.
    mp.mp.dps = 40
    C.clear_caches()
    worst = mp.mpf(0)
    cases = [(b, K, g, n) for b in (1, 2) for K in ((7, 11) if a.quick else (7, 11, 16, 21))
             for g in (2, 3) for n in range(-b, b + 1)]
    for b, K, g, n in cases:
        zeta = mp.exp(2j * mp.pi / K)
        def f(y):
            w = zeta ** n * mp.exp(2j * mp.pi * y)
            D = mp.mpf(1)
            for j in range(b + 1):
                D *= (1 - zeta ** j * w) * (1 - zeta ** j / w)
            return (-1) ** (g - 1) * D ** (1 - g)
        r, N = mp.mpf(1) / (5 * K), 160
        ct = sum(f(r * mp.exp(2j * mp.pi * (m + mp.mpf(1) / 2) / N)) for m in range(N)) / N
        worst = max(worst, abs(ct - C.ct_wall(b, g, n, K)) / max(abs(ct), mp.mpf(1)))
    report('[E4-CT]', worst < mp.mpf(10) ** -25,
           'the wall constant terms c_n(g) of E.4 agree with a contour-integral evaluation on %d cases '
           '(beta = 1, 2; g = 2, 3; worst relative difference %.1e); it checks c_n(g), not the size of W_g.'
           % (len(cases), float(worst)))

    # ---------------------------------------------------------------- E.4 wall ratio
    rows = read_csv('e4_wall_ratio.csv')
    sel = [r for r in rows if int(r['K']) in (7, 9, 481)] if a.quick else rows
    worst = mp.mpf(0)
    for r in sel:
        K = int(r['K'])
        nw, wl, rhs, Wg = C.split_sides(1, K, 2, 1)
        worst = max(worst, abs(abs(Wg / rhs) - mp.mpf(r['ratio_abs'])))
    report('[WALL-RATIO]', worst < mp.mpf(10) ** -8,
           'the stored moduli |W_g(p)/(2(-1)^{g-1}c_K^{g-1}Z_AS(g,p))| at beta=1,g=2,p=1 are '
           'reproduced on %d levels (worst difference %.1e); the stored values approach the limits '
           'printed on the page (14.917 for odd K, 5.633 for K = 0 and 76.690 for K = 2 mod 4), which '
           'are not computed here.' % (len(sel), float(worst)))

    # ---------------------------------------------------------------- E.5 frozen values
    mp.mp.dps = 25
    C.clear_caches()
    rows = [json.loads(l) for l in open(os.path.join(DATA, 'e5_frozen.jsonl'))]
    sel = rows[:4] if a.quick else rows
    worst_in, worst_out = mp.mpf(0), 0
    for r in sel:
        w, ed, ge = r['weights'], [tuple(e_) for e_ in r['edges']], r['genera']
        beta, K = int(r['beta']), int(r['K'])
        T = SS.tree_data(w, ed, ge)
        V = SS.as_vectors(beta, K)
        Sh = SS.Shat_matrix(beta, K, V)
        Mz = SS.M_zeta(beta, K, w, ed, ge, T=T)
        Z = SS.Z_AS_tree(beta, K, w, ed, ge, T=T, V=V, Sh=Sh)
        pred = SS.prediction(beta, K, T, Z, V)
        ratio = Mz / pred
        if r['satisfies_H']:
            worst_in = max(worst_in, abs(ratio - 1))
        else:
            worst_out = max(worst_out, abs(ratio - cplx(r['ratio_re'], r['ratio_im'])))
    report('[E.5.1]', worst_in < mp.mpf(10) ** -18,
           'for the %d stored presentations satisfying (H) the frozen value equals the right side of '
           'E.5.1 (worst deviation %.1e); it checks neither the series behind the frozen value (one '
           'route is used) nor the exclusion of the wall labels.' % (sum(r['satisfies_H'] for r in sel), float(worst_in)))
    report('[E.5.1-OUT]', float(worst_out) < 1e-12,
           'outside (H) the stored ratios (0.75+0.89i, -12.645-2.179i, -19.50+24.25i, ...) are '
           'reproduced (worst %.1e); these are counterexamples to (H), not evidence for the theorem.'
           % float(worst_out))

    # ---------------------------------------------------------------- the refined CS matrix
    ok = True
    worst = 0
    for beta in (1, 2, 3):
        for K in (2 * beta + 2, 2 * beta + 5):
            V = SS.as_vectors(beta, K)
            Sh = SS.Shat_matrix(beta, K, V)
            n = V['k'] + 1
            Sh2 = Sh * Sh
            worst = max(worst, max(abs(Sh[i, j] - Sh[j, i]) for i in range(n) for j in range(n)))
            worst = max(worst, max(abs(Sh2[i, j] - ((-1) ** beta if i == j else 0))
                                   for i in range(n) for j in range(n)))
    report('[S-MATRIX]', worst < 1e-20,
           'the refined S matrix used in Z_AS is symmetric and satisfies Shat^2 = (-1)^beta '
           '(worst deviation %.1e); it does not test the normalisation of the off-diagonal entries '
           'against Aganagic-Shakirov beyond the (H) cases above.' % worst)

    print('time %.1f s' % (time.time() - t0))
    print('OVERALL: %s' % ('PASS' if not FAILS else 'FAIL ' + ' '.join(FAILS)))
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
