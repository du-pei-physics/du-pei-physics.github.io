"""Build the refined-Witten-asymptotics dataset (details section G).

usage:  python build_asymptotics.py [--quick] [--out DIR]

Computes the refined Aganagic-Shakirov invariants tau_inv of the five Brieskorn
spheres over a level window, fits the asymptotic expansion
    tau_inv(N) = sum_alpha e^{2 pi i N CS(alpha)} N^{s_alpha} sum_{k<nk} a_{alpha,k} N^{-k}
and writes the tables behind G.1-G.5.  The intermediate tau values are cached in a
.npz file in the work folder so that the tables can be rebuilt without recomputing.
"""
import argparse
import csv
import math
import json
import os
import sys
import time

import numpy as np
import warnings
warnings.filterwarnings('ignore')
np.seterr(all='ignore')

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import as_core as A                       # noqa: E402

# beta -> b = beta + 1 : the refinement parameters of the tables
BETAS_MAIN = ['0', '1/4', '1/3', '1/2', '2/3', '1', '2']
SPHERES_MAIN = ['Sigma(2,3,5)', 'Sigma(2,3,7)', 'Sigma(2,3,11)']
SPHERES_EXTRA = ['Sigma(2,3,13)', 'Sigma(2,5,7)']

# fibres over t = 1: theta^0 * (Y^deg + ...), as printed in the paper (5.32), (5.33)
# and on the details page (G.5).
FIBRES = {
    'Sigma(2,3,5)': [1, 3, 1],                                    # paper (5.33)
    'Sigma(2,3,7)': [1, -4, 3, 1],                                # paper (5.32)
    'Sigma(2,3,13)': [1, -3, -6, 17, 5, -14, -1],                 # G.5
    'Sigma(2,5,7)': [1, 6, 4, -17, -6, 10, 1],                    # G.5
}

# the amplitudes a_theta printed in G.1 (as complex numbers)
TRIVIAL_PRINTED = {'Sigma(2,3,5)': 1.0, 'Sigma(2,3,7)': -1.0,
                   'Sigma(2,3,11)': complex(np.cos(-3 * np.pi / 4), np.sin(-3 * np.pi / 4))}
PRESENT = {'Sigma(2,3,5)': [1, 7], 'Sigma(2,3,7)': [5, 11],
           'Sigma(2,3,11)': [1, 7, 13, 19], 'Sigma(2,3,13)': [5, 11, 17, 23],
           'Sigma(2,5,7)': [3, 9, 13, 23]}
NPK = 4          # number of 1/N terms per component


def design(N, comps, nk):
    cols = []
    for name, cs, s in comps:
        ph = np.exp(2j * np.pi * N * cs)
        for k in range(nk):
            cols.append(ph * N ** (s - k))
    return np.array(cols).T


def fit(N, z, name, beta, nk=NPK):
    comps = A.components(name, 1.5 + 2 * beta, 0.0)
    M = design(N, comps, nk)
    c, *_ = np.linalg.lstsq(M, z, rcond=None)
    res = np.linalg.norm(M @ c - z) / np.linalg.norm(z)
    rel = np.linalg.norm((M @ c - z) / np.abs(z)) / np.linalg.norm(np.abs(z) / np.abs(z))
    return comps, c, res, rel, nk


def fit_amplitudes(N, z, name, beta, nk=NPK):
    comps, c, res, rel, nk = fit(N, z, name, beta, nk)
    out = {}
    for i, (nm, cs, s) in enumerate(comps):
        out[nm] = c[i * nk]
    return out, res, rel


def roots_of(poly):
    """Roots of Y^deg + poly[1] Y^{deg-1} + ... (numeric, then polished by Newton)."""
    r = np.roots(poly)
    for _ in range(3):
        p = np.polyval(poly, r)
        dp = np.polyval(np.polyder(poly), r)
        r = r - p / dp
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--out', default=os.path.join(HERE, '..', '..', 'data', 'asymptotics'))
    ap.add_argument('--cache', default=os.path.join(HERE, '..', '..', '..', 'cache_invariants.npz'))
    a = ap.parse_args()
    outdir = os.path.abspath(a.out)
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()

    Ks = list(range(300, 340)) if a.quick else list(range(300, 600))
    jobs = [(s, b) for s in SPHERES_MAIN for b in BETAS_MAIN] + \
           [(s, b) for s in SPHERES_EXTRA for b in ('0', '1')]
    if a.quick:
        jobs = [('Sigma(2,3,5)', '1'), ('Sigma(2,3,7)', '1')]

    # ---- the invariants (cached)
    cache = {}
    if os.path.exists(a.cache):
        d = np.load(a.cache)
        cache = {k: d[k] for k in d.files}
    inv = {}
    for (name, bs) in jobs:
        key = '%s|%s|%d|%d' % (name, bs, Ks[0], Ks[-1])
        if key in cache:
            inv[(name, bs)] = cache[key]
            continue
        beta = eval(bs)
        b = beta + 1.0
        Sp = A.SPHERES[name]
        vals = np.array([A.tau_inv(K, b, Sp['e0'], Sp['legs']) for K in Ks])
        inv[(name, bs)] = vals
        print('computed', name, 'beta=', bs, 'levels', len(Ks), '%.1f s' % (time.time() - t0))
    np.savez(a.cache, **{'%s|%s|%d|%d' % (n, b, Ks[0], Ks[-1]): v for (n, b), v in inv.items()})

    N = np.array(Ks, dtype=float)
    # ---- raw table
    rows = []
    for (name, bs), vals in inv.items():
        beta = eval(bs)
        for K, z in zip(Ks, vals):
            rows.append(dict(sphere=name, beta=bs, K=K, N=K + 2 * (beta + 1.0),
                             tau_re=repr(float(z.real)), tau_im=repr(float(z.imag))))
    write_csv(os.path.join(outdir, 'invariants.csv'), rows,
              ['sphere', 'beta', 'K', 'N', 'tau_re', 'tau_im'])

    # ---- the fits
    fits = {}
    rows = []
    for (name, bs), vals in inv.items():
        beta = eval(bs)
        Nw = N + 2 * (beta + 1.0)
        comps, c, res, rel, nk = fit(Nw, vals, name, beta)
        fits[(name, bs)] = {nm: c[i * nk] for i, (nm, _, _) in enumerate(comps)}
        for i, (nm, cs, s) in enumerate(comps):
            v = c[i * nk]
            rows.append(dict(sphere=name, beta=bs, label=nm, CS=repr(cs), power=s,
                             a_re=repr(float(v.real)), a_im=repr(float(v.imag)),
                             a_abs=repr(float(abs(v))), a_arg=repr(float(np.angle(v))),
                             residual=repr(float(res)), residual_relative=repr(float(rel))))
    write_csv(os.path.join(outdir, 'fits.csv'), rows,
              ['sphere', 'beta', 'label', 'CS', 'power', 'a_re', 'a_im', 'a_abs', 'a_arg',
               'residual', 'residual_relative'])

    # ---- G.1: which connections contribute at b = 1
    rows = []
    for name in A.SPHERES:
        if (name, '0') not in fits:
            continue
        f = fits[(name, '0')]
        scale = abs(f[0])
        for m in A.LABELS[name]:
            amp = f[m]
            rows.append(dict(sphere=name, label=m, a_abs=repr(float(abs(amp) / scale)),
                             a_arg=repr(float(np.angle(amp))),
                             present=bool(abs(amp) / scale > 1e-3),
                             printed_present=bool(m in PRESENT[name])))
        t = f[0] / scale
        rows.append(dict(sphere=name, label=0, a_abs=repr(float(abs(t))), a_arg=repr(float(np.angle(t))),
                         present=True, printed_present=True))
    write_csv(os.path.join(outdir, 'g1_amplitudes.csv'), rows,
              ['sphere', 'label', 'a_abs', 'a_arg', 'present', 'printed_present'])

    # ---- G.2 the magnitude law and G.5 the fibres
    g2rows, g5rows, g3rows = [], [], []
    for name, poly in FIBRES.items():
        if (name, '0') not in fits or (name, '1') not in fits:
            continue
        rt = roots_of(poly)
        rts = sorted(rt, key=lambda x: (abs(x), x.real))
        f1, f2 = fits[(name, '0')], fits[(name, '1')]
        Yest = {}
        scale0 = abs(f1[0])
        for m in A.LABELS[name]:
            if abs(f1[m]) / scale0 < 1e-3:      # the component is not present at b = 1
                continue
            Y = 24 * np.pi ** 2 * f2[m] / f1[m]
            Yest[m] = Y
            near = min(rts, key=lambda r: abs(r - Y))
            g5rows.append(dict(sphere=name, label=m, Y_re=repr(float(Y.real)),
                               Y_im=repr(float(Y.imag)), Y_abs=repr(float(abs(Y))),
                               root_re=repr(float(near.real)), root_im=repr(float(near.imag)),
                               root_abs=repr(float(abs(near))),
                               dev=repr(float(abs(Y - near)))))
        # assign |Y| to labels by the nearest root of the printed fibre
        for bs in BETAS_MAIN:
            if (name, bs) not in fits:
                continue
            beta = eval(bs)
            fb = fits[(name, bs)]
            for m in A.LABELS[name]:
                if abs(f1[m]) / scale0 < 1e-3:
                    continue
                Y = min(rts, key=lambda r: abs(r - Yest[m]))
                law = (2 * np.pi) ** (-2 * beta) / math.gamma(2 * beta + 2) * abs(Y) ** beta
                got = abs(fb[m] / f1[m])
                g2rows.append(dict(sphere=name, beta=bs, label=m, ratio=repr(float(got)),
                                   law=repr(float(law)), rel_dev=repr(float(abs(got / law - 1)))))
                th = np.angle(fb[m] / f1[m]) / (np.pi * beta)
                g3rows.append(dict(sphere=name, beta=bs, label=m,
                                   theta=repr(float(th)), Y_neg=bool(Y.real < 0)))
    write_csv(os.path.join(outdir, 'g2_magnitude.csv'), g2rows,
              ['sphere', 'beta', 'label', 'ratio', 'law', 'rel_dev'])
    write_csv(os.path.join(outdir, 'g5_fibres.csv'), g5rows,
              ['sphere', 'label', 'Y_re', 'Y_im', 'Y_abs', 'root_re', 'root_im', 'root_abs', 'dev'])
    write_csv(os.path.join(outdir, 'g3_phases.csv'), g3rows,
              ['sphere', 'beta', 'label', 'theta', 'Y_neg'])
    print('done in %.1f s' % (time.time() - t0))


def write_csv(path, rows, fields):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in fields})
    print('wrote', os.path.basename(path), len(rows), 'rows')


if __name__ == '__main__':
    main()
