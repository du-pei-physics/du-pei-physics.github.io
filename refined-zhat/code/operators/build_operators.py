#!/usr/bin/env python3
"""Write the operator and certificate datasets.

    python3 build_operators.py            (from this folder; writes ../../data/)

Two of the files written here are primary tables and are *read* by this script
before anything is written:

  data/operators/sigma2313_order7.json   the order-7 operator of Sigma(2,3,13)
  data/operators/sigma257_order7.json    the order-7 relation of Sigma(2,5,7),
                                         a modular specialisation q = q0 at two primes
Everything else -- the two operators printed in the paper, the q -> 1 limits, the
certificates -- is recomputed here from those tables and from the closed forms of
the paper.  See README.md in the two data folders.

Conventions: q and t are the refinement variables; sigma: t -> q t; series are
written as exact polynomials in Z[q, q^-1, t] truncated to stated degrees; a
rational number is written "p/q"; a coefficient polynomial b_j(q,t) =
sum_{t-deg d} q^q0 * (c_0 + c_1 q + ...) is written as a list of records
{"j":..,"t":d,"q0":..,"c":[...]}.
"""
import json
import os
from fractions import Fraction

import qlib as Q

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.normpath(os.path.join(HERE, '..', '..', 'data'))
OPS = os.path.join(DATA, 'operators')
CERTS = os.path.join(DATA, 'certificates')

# --------------------------------------------------------------------------
# manifolds (normalised Seifert invariants [e0, [[a1,b1],...]], |H1| and its
# invariant factors from the standard formula |H1| = |e0*a1*a2*a3 + sum b_i a_j a_k|)
# --------------------------------------------------------------------------


def h1(e0, fibres):
    """|H1| and its elementary divisors for the Seifert manifold [e0, [[a,b],...]].

    |H1| = |e0*a1*a2*a3 + sum_i b_i * (a1a2a3/a_i)|; the list returned is the prime powers
    of |H1|, which are the elementary divisors when H1 is cyclic (here |H1| = 1)."""
    A = 1
    for a, b in fibres:
        A *= a
    num = e0 * A + sum(b * (A // a) for a, b in fibres)
    m = abs(num)
    if m in (0, 1):
        return m, []
    fac, d, p = [], m, 2
    while p * p <= d:
        while d % p == 0:
            fac.append(p)
            d //= p
        p += 1
    if d > 1:
        fac.append(d)
    from collections import Counter
    c = Counter(fac)
    return m, sorted(pp ** k for pp, k in c.items())


# the plumbings of details H.1, oriented as there (negative definite, e < 0, |H1| = 1)
MANIFOLDS = {
    'Sigma(2,3,7)': [-1, [[2, 1], [3, 1], [7, 1]]],       # [-1; -2, -3, -7]
    'Sigma(2,3,5)': [-2, [[2, 1], [3, 2], [5, 4]]],       # the negative E_8 plumbing
    'Sigma(2,3,13)': [-1, [[2, 1], [3, 1], [13, 2]]],     # [-1; -2, -3, (-7, -2)]
    'Sigma(2,5,7)': [-1, [[2, 1], [5, 1], [7, 2]]],       # [-1; -2, -5, (-4, -2)]
}


def manifold_record(name):
    sf = MANIFOLDS[name]
    m, invf = h1(sf[0], sf[1])
    return {'name': name, 'seifert': sf, 'h1_order': m, 'h1_invariants': invf,
            'convention': 'normalised: 0 <= b_i < a_i; |H1| = |e0 a1a2a3 + sum_i b_i a_j a_k|'}


# --------------------------------------------------------------------------
# closed forms of the series (paper eq. (5.17)-(5.19), (5.27) and Theorem 6)
# --------------------------------------------------------------------------

SERIES = {
    'Sigma(2,3,7)': {
        'expression': 'S(q,t) = sum_{n>=0} (-1)^n q^(n(n+1)/2) (q*t;q)_n / (q;q)_{2n}',
        't_degrees': 'nonnegative', 'source': 'paper, sum of eq. (5.17) at k=1'},
    'Sigma(2,3,5)': {
        'expression': 'S(q,t) = sum_{m>=0} (-1)^m q^(m(3m-1)/2) t^(-m) (q*t;q)_m / (q;q)_{2m}',
        't_degrees': 'nonpositive', 'source': 'paper eq. (5.19)'},
    'Sigma(2,3,13)': {
        'expression': 'S(q,t) = sum_{m>=r>=0} (-1)^m q^(m(m+1)/2) (q*t;q)_m t^r q^(r(r+1)) / ((q;q)_{m-r} (q;q)_{2r})',
        't_degrees': 'nonnegative', 'source': 'paper, Theorem 6'},
}


def series_237(QMAX, NMAX):
    """S_{Sigma(2,3,7)} as {(q-exp, t-exp): int} truncated to q^QMAX, t^NMAX."""
    invp = Q.inv_pochhammer(2 * NMAX, QMAX + 1)
    out = {}
    for n in range(NMAX + 1):
        P = {(0, 0): 1}
        for i in range(1, n + 1):
            P = Q.mul(P, {(0, 0): 1, (i, 1): -1})
        sgn = (-1) ** n
        for (dq, dt), v in P.items():
            base = n * (n + 1) // 2 + dq
            if base > QMAX:
                continue
            ser = invp[2 * n]
            for e in range(min(len(ser), QMAX - base + 1)):
                if ser[e]:
                    k = (base + e, dt)
                    out[k] = out.get(k, 0) + sgn * v * ser[e]
    return {k: v for k, v in out.items() if v}


def series_235(QMAX, NMAX):
    """S_{Sigma(2,3,5)}: t-exponents are <= 0."""
    invp = Q.inv_pochhammer(2 * NMAX, QMAX + 1)
    out = {}
    for m in range(NMAX + 1):
        P = {(0, 0): 1}
        for i in range(1, m + 1):
            P = Q.mul(P, {(0, 0): 1, (i, 1): -1})
        sgn = (-1) ** m
        for (dq, dt), v in P.items():
            base = m * (3 * m - 1) // 2 + dq
            if base > QMAX or base < 0:
                continue
            ser = invp[2 * m]
            for e in range(min(len(ser), QMAX - base + 1)):
                if ser[e]:
                    k = (base + e, dt - m)
                    out[k] = out.get(k, 0) + sgn * v * ser[e]
    return {k: v for k, v in out.items() if v}


def psi_2313(M, QMAX):
    """[t^M] S/((qt;q)_inf (q;q)_inf) for Sigma(2,3,13), as an integer q-series.

    psi_M = q^M/(q;q)_M * sum_{r=0}^{M} (-1)^r q^(r(r+1)/2+rM)/((q;q)_{2r}(q;q)_{M-r}),
    the coefficient of the closed form after the Euler step (details, F.3.2)."""
    n = QMAX + 1
    invp = Q.inv_pochhammer(2 * M + 2, QMAX + 1 + M)
    out = [0] * (QMAX + 1 + M)
    for r in range(M + 1):
        base = M + r * (r + 1) // 2 + r * M
        ser = Q.ps_mul(invp[2 * r], invp[M - r], len(out) - base)
        for e in range(len(ser)):
            out[e + base] += (-1) ** r * ser[e]
    full = Q.ps_mul(out, invp[M], len(out))
    return full[:n]


def apply_operator(coeffs, ser, jmax, qmax, tmax, tsign=1):
    """sum_j b_j(q,t) * S(q, q^{tsign*j} t), truncated; coefficients are records."""
    out = {}
    for rec in coeffs:
        j, d, q0, cs = rec['j'], rec['t'], rec['q0'], rec['c']
        for k, c in enumerate(cs):
            if not c:
                continue
            dq = q0 + k
            for (sq, st), v in ser.items():
                qq = sq + dq + tsign * j * st
                tt = st + d
                if qq > qmax or tt > tmax:
                    continue
                out[(qq, tt)] = out.get((qq, tt), 0) + c * v
    return {k: v for k, v in out.items() if v}


def records_from_polys(polys, var_split=None):
    """[{j:.., d:.., q0:.., c:[...]}] from a list of dicts {(qexp,texp): coeff}."""
    recs = []
    for j, p in enumerate(polys):
        byt = {}
        for (dq, dt), c in p.items():
            byt.setdefault(dt, {})[dq] = c
        for d in sorted(byt):
            exps = sorted(byt[d])
            q0 = exps[0]
            cs = [0] * (exps[-1] - q0 + 1)
            for e in exps:
                cs[e - q0] = byt[d][e]
            recs.append({'j': j, 't': d, 'q0': q0, 'c': cs})
    return sorted(recs, key=lambda r: (r['j'], r['t']))


# --------------------------------------------------------------------------
# the operators printed in the paper
# --------------------------------------------------------------------------

def lin(c, e, d):
    """1 + c q^e t^d as {(qexp, texp): c}"""
    return {(0, 0): 1, (e, d): c}


def paper_operator_237():
    """Theorem 7 (paper eq. (5.27))."""
    a4 = Q.prod([{(0, 0): -1}, lin(-1, 2, 1), lin(-1, 3, 1), lin(-1, 4, 1)])
    a3 = Q.prod([{(0, 0): 1, (1, 0): 1}, {(0, 0): 1, (2, 0): 1}, lin(-1, 2, 1), lin(-1, 3, 1)])
    a2 = Q.prod([{(1, 0): -1}, lin(-1, 2, 1),
                 {(0, 0): 1, (1, 0): 1, (2, 0): 2, (3, 0): 1, (4, 0): 1,
                  (6, 2): -1, (7, 2): -1, (9, 3): -1}])
    a1 = Q.prod([{(3, 0): 1},
                 {(0, 0): 1, (1, 0): 1, (2, 0): 1, (3, 0): 1,
                  (4, 2): -1, (5, 2): -2, (6, 2): -1, (7, 3): -1}])
    a0 = Q.prod([{(6, 0): -1}, lin(1, 1, 1), lin(-1, 3, 2)])
    return [a0, a1, a2, a3, a4]


def paper_operator_235():
    """The order-3 equation of the Poincare sphere (paper eq. (5.29))."""
    a0 = Q.prod([lin(1, 1, 1), lin(-1, 3, 2)])   # (1+qt)(1-q^3t^2)
    a1 = Q.scale(Q.prod([{(1, 1): -1}, {(0, 0): 1, (1, 0): 1, (3, 2): -1, (4, 2): -1, (5, 2): -1}]), 1)
    a2 = Q.prod([{(3, 2): 1}, {(0, 0): 1, (1, 0): 1, (2, 0): 1}, lin(-1, 2, 1)])
    a3 = Q.prod([{(2, 1): 1}, lin(-1, 2, 1), lin(-1, 3, 1)])
    return [a0, a1, a2, a3]

# --------------------------------------------------------------------------
# exact division of t-polynomials with coefficients in Q[q, q^-1]
# --------------------------------------------------------------------------

def tdiv(p, d):
    """Exact division of {(q-exp, t-exp): coeff} by another such polynomial."""
    num = dict(p)
    den = dict(d)
    dt = max(k[1] for k in den)
    ldc = [(k[0], v) for k, v in den.items() if k[1] == dt]
    assert len(ldc) == 1
    qe, lc = ldc[0]
    out = {}
    while num:
        dmax = max(k[1] for k in num)
        if dmax < dt:
            break
        top = {k[0]: Fraction(v) for k, v in num.items() if k[1] == dmax}
        coef = {e - qe: v / lc for e, v in top.items()}
        for e, v in coef.items():
            out[(e, dmax - dt)] = out.get((e, dmax - dt), 0) + v
            for (ed, vdt), vd in den.items():
                k = (e + ed, dmax - dt + vdt)
                num[k] = num.get(k, 0) - v * vd
                if num[k] == 0:
                    del num[k]
    assert not num, 'division not exact'
    return out


def beta(polys):
    """beta_j = (1-qt) a_j / (qt;q)_j as a polynomial in t with coefficients in Z[q].

    (details B.7, statement [POLY]: these quotients are polynomials.)"""
    import sympy as sp
    qq, tt = sp.symbols('q t')
    out = []
    tot = sp.Integer(1)
    for j, a in enumerate(polys):
        if j > 0:
            tot = sp.expand(tot * (1 - qq ** j * tt))
        A = sum(sp.Integer(int(c)) * qq ** e * tt ** d for (e, d), c in a.items())
        Bp = sp.Poly(sp.cancel(sp.expand((1 - qq * tt) * A / tot)), tt)
        d = {}
        for (k,), c in Bp.terms():
            for (e,), v in sp.Poly(sp.expand(c), qq).terms():
                d[(int(e), int(k))] = int(v)
        out.append(d)
    return out


def row_coeffs(bs):
    """c_d(q,z): coefficient of e_{N-d}/(q;q)_{N-d} in [t^N] L_T, z = q^N."""
    cd = {}
    for j, b in enumerate(bs):
        for (dq, dt), c in b.items():
            k = (dq - j * dt, j)
            cd.setdefault(dt, {})
            cd[dt][k] = cd[dt].get(k, 0) + c
    return {d: {k: v for k, v in p.items() if v} for d, p in cd.items()}


# --------------------------------------------------------------------------
# the eight coefficient polynomials of details F.3.2 (Sigma(2,3,13) insertions)
# --------------------------------------------------------------------------

def c_2313():
    P = Q.from_terms
    c = {}
    c[0] = P([(6, 3, 1)])
    c[1] = Q.mul({(3, 2): 1}, {(6, 0): 1, (5, 0): 1, (4, 1): 1, (3, 1): 1,
                               (2, 0): -1, (1, 0): -1, (0, 0): -1})
    c[2] = Q.mul({(1, 1): -1}, {(7, 0): 1, (6, 0): 2, (5, 1): 2, (5, 0): 1, (4, 1): 3,
                                (3, 1): 2, (2, 1): 1, (2, 0): -1, (1, 0): -1, (0, 0): -1})
    c[3] = Q.scale(P([(11, 0, 1), (10, 1, 1), (9, 1, 2), (8, 2, 1), (8, 1, 1), (7, 2, 2),
                      (6, 2, 1), (5, 2, 1), (6, 0, -1), (5, 1, -1), (5, 0, -1), (4, 1, -3),
                      (3, 1, -3), (2, 1, -2), (1, 1, -1), (0, 0, 1)]), -1)
    c[4] = P([(9, 0, 1), (8, 0, 2), (7, 1, 2), (7, 0, 1), (6, 1, 3), (5, 1, 3), (4, 1, 2),
              (3, 1, 1), (3, 0, -1), (2, 0, -1), (1, 0, -1), (0, 0, -1)])
    c[5] = Q.mul({(2, 0): 1}, {(10, 0): 1, (9, 0): 1, (8, 1): 1, (7, 1): 1, (6, 1): 1,
                               (5, 1): 1, (4, 0): -1, (3, 0): -1, (2, 0): -2, (1, 0): -1, (0, 0): -1})
    c[6] = Q.scale(Q.mul({(1, 0): 1, (0, 0): 1}, {(8, 0): 1, (6, 0): 1}), -1)
    c[7] = P([(12, 0, -1)])
    return c


# --------------------------------------------------------------------------
# writer
# --------------------------------------------------------------------------

def w(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
        f.write('\n')
    print('wrote %-42s %8d bytes' % (os.path.relpath(path, os.path.join(HERE, '..', '..')),
                                     os.path.getsize(path)))


def main():
    os.makedirs(OPS, exist_ok=True)
    os.makedirs(CERTS, exist_ok=True)
    import sympy as sp

    # ---------------- the two operators printed in the paper -------------
    op237 = paper_operator_237()
    record237 = {
        'dataset': 'operators',
        'kind': 'q-difference equation in t',
        'manifold': manifold_record('Sigma(2,3,7)'),
        'series': SERIES['Sigma(2,3,7)'],
        'operator': {
            'form': 'sum_{j=0}^{4} b_j(q,t) S(q, q^j t) = 0',
            'order': 4,
            'shift': 'sigma: t -> q t',
            'max_t_degree': max(k[1] for p in op237 for k in p),
            'max_q_degree': max(k[0] for p in op237 for k in p),
            'min_q_degree': min(k[0] for p in op237 for k in p),
            'normalisation': 'as printed: integers, no common factor',
            'coefficients': records_from_polys(op237),
            'source': 'paper Theorem 7, eq. (5.27)',
        },
        'row_certificate': 'sigma237_row.json',
        'classical_limit': 'classical_limits.json',
        'supports': ['details B.7', 'details B.0 (table of statements)', 'further 3.3',
                     'paper Theorem 7, eq. (5.27)'],
    }
    w(os.path.join(OPS, 'sigma237_order4.json'), record237)

    op235 = paper_operator_235()
    record235 = {
        'dataset': 'operators',
        'kind': 'q-difference equation in t',
        'manifold': manifold_record('Sigma(2,3,5)'),
        'series': SERIES['Sigma(2,3,5)'],
        'operator': {
            'form': 'sum_{j=0}^{3} b_j(q,t) S(q, q^j t) = 0',
            'order': 3,
            'shift': 'sigma: t -> q t',
            'max_t_degree': max(k[1] for p in op235 for k in p),
            'max_q_degree': max(k[0] for p in op235 for k in p),
            'min_q_degree': min(k[0] for p in op235 for k in p),
            'normalisation': 'as printed: integers, carries explicit powers of t',
            'coefficients': records_from_polys(op235),
            'source': 'paper eq. (5.29)',
        },
        'classical_limit': 'classical_limits.json',
        'supports': ['further 3.3', 'paper eq. (5.29)'],
    }
    w(os.path.join(OPS, 'sigma235_order3.json'), record235)

    # ---------------- q -> 1 limits and their factorisation --------------
    tt, y = sp.symbols('t y')

    def q1(polys):
        C = sp.Integer(0)
        for j, p in enumerate(polys):
            s = sp.Integer(0)
            for (e, d), c in p.items():
                s += sp.Integer(int(c)) * tt ** d
            C += sp.expand(s) * y ** j
        return sp.expand(C)

    curves = {'note': 'q -> 1 limit of each operator: sum_j b_j(1,t) y^j.  The operator '
                      'annihilates S, so the limit vanishes on the maximal curve: the limit is '
                      'c(t) times an irreducible curve of y-degree 1 + (number of irreducible '
                      'flat connections).  A polynomial is written [[y-deg, t-deg, coeff], ...].'}
    entries = {}
    for name, polys, src in [('Sigma(2,3,7)', op237, 'paper eq. (5.31); its fibre over t = 1, with Y = (1-t)y, is eq. (5.32)'),
                             ('Sigma(2,3,5)', op235, 'paper eq. (5.33)')]:
        C = q1(polys)
        fl = sp.factor_list(C, y)
        assert fl[0] == 1
        entries[name] = {
            'C': [[jy, dt, int(c)] for jy in range(sp.Poly(C, y).degree() + 1)
                  for dt in range(sp.Poly(C, tt).degree() + 1)
                  for c in [sp.expand(C).coeff(y, jy).coeff(tt, dt)] if c != 0],
            'factorisation': [[str(sp.factor(g)), m] for g, m in fl[1]],
            'y_degree': int(sp.Poly(C, y).degree()),
            'source': src,
        }
    # the order-7 operator of Sigma(2,3,13): its limit is the printed c(t) P(t,y)
    path2313 = os.path.join(OPS, 'sigma2313_order7.json')
    if os.path.exists(path2313):
        r = json.load(open(path2313))
        polys = records_to_polys(r['operator']['coefficients'])
        C = q1(polys)
        fl = sp.factor_list(C, y)
        P = fl[1][0][0] if len(fl[1]) == 1 else None
        entries['Sigma(2,3,13)'] = {
            'C': [[jy, dt, int(c)] for jy in range(sp.Poly(C, y).degree() + 1)
                  for dt in range(sp.Poly(C, tt).degree() + 1)
                  for c in [sp.expand(C).coeff(y, jy).coeff(tt, dt)] if c != 0],
            'factorisation': [[str(sp.factor(g)), m] for g, m in fl[1]],
            'y_degree': int(sp.Poly(C, y).degree()),
            'printed_content': 't (t-2) (t^2+2t+2) (t^4+8t^3+14t^2+4t-2)',
            'source': 'further 3.3.4(a)',
        }
    curves['curves'] = entries
    w(os.path.join(OPS, 'classical_limits.json'), curves)

    # ---------------- certificate for Sigma(2,3,7) (details B.7) ---------
    bs = beta(op237)
    cd = row_coeffs(bs)
    bracket = {0: {(0, 0): 1}, 2: {(2, 0): -1, (3, 0): -1},
               3: {(1, 1): 1}, 4: {(5, 0): 1}}
    rowcert = {
        'dataset': 'certificates',
        'kind': 'row certificate for a q-difference equation (a finite form of q-Gosper)',
        'manifold': manifold_record('Sigma(2,3,7)'),
        'operator_file': 'operators/sigma237_order4.json',
        'statement': {
            'T_series': 'T(q,t) = S(q,t)/(qt;q)_inf = sum_{N>=0} e_N t^N/(q;q)_N',
            'e_N': 'e_N = sum_{n>=0} c_n q^{(n+1)N}, c_n = (-1)^n q^{n(n+1)/2}/(q;q)_{2n}',
            'row': '[t^N] (1-qt) sum_j b_j(q,t) T(q,q^j t)/(qt;q)_j = -q^6 p_N/(q;q)_{N-4}',
            'p_N': 'p_N = e_N - q^2(1+q) e_{N-2} + q^{N+1} e_{N-3} + q^5 e_{N-4}',
            'rows_N_lt_4': 'vanish identically (the prefactor (1-q^{N-d}) with N = d)',
            'closure': 'c_n (z_n^2-q^2)(z_n^2-q^3) + q^4 z_n c_{n-1} = 0, z_n = q^{n+1}, c_{-1} = 0',
            'row_coefficients': 'c_d(q,z) is the coefficient of e_{N-d}/(q;q)_{N-d} in [t^N] L_T; '
                                'the identity checked is c_d(q,z) = -q^6 b_d(q,z) prod_{i=d}^{3}(1-z q^{-i}) '
                                'for d = 0,2,3,4 and c_d = 0 otherwise, with b_d the coefficient of e_{N-d} '
                                'in p_N below (b_3 = q^{N+1} = z q)',
        },
        'target': {str(d): [[k[0], k[1], int(v)] for k, v in sorted(p.items())] for d, p in bracket.items()},
        'row_coefficients': {str(d): [[k[0], k[1], str(v)] for k, v in sorted(p.items())]
                             for d, p in sorted(cd.items())},
        'supports': ['details B.7', 'paper Theorem 7 (5.27)'],
    }
    w(os.path.join(CERTS, 'sigma237_row.json'), rowcert)

    # ---------------- certificate for Sigma(2,3,13) (details F.3.2) -----
    c = c_2313()
    gos = {
        'dataset': 'certificates',
        'kind': 'q-Gosper certificate for a relation among shifted sums',
        'manifold': manifold_record('Sigma(2,3,13)'),
        'relation': {
            'form': 'sum_{j=0}^{7} c_j(q,t) S^{[j]}(q,t) = 0',
            'S_j': 'S^{[j]} = sum_{m>=r>=0} (-1)^m q^{m(m+1)/2-jm} (qt;q)_m t^r q^{r(r+1)}/((q;q)_{m-r}(q;q)_{2r})',
            'source': 'details F.3.2',
        },
        'coefficients': [{'j': j, 'terms': [[k[0], k[1], int(v)] for k, v in sorted(c[j].items())]}
                         for j in range(8)],
        'certificate': {
            'tau': 'tau_j(M,r) = [M>=j] q^M/(q;q)_{M-j} (-1)^r q^{r(r+1)/2-jr+rM}/((q;q)_{2r}(q;q)_{M-r})',
            'F': 'F(M,r) = sum_{j,i} c_{j,i} tau_j(M-i,r) = tau_0(M,r) R(Q,Z), Q = q^M, Z = q^r',
            'R': 'R = sum_{j,i} c_{j,i} q^{-i} prod_{s<i+j}(1-Qq^{-s}) Z^{-(i+j)} prod_{s<i}(1-QZ^{-1}q^{-s})',
            'A': 'A(Z) = qQ^2 - qQZ',
            'B': 'B(Z/q) = (1-Z^2/q)(1-Z^2)',
            'T': 'T(Z) = -q^9 (Q-1)(Q-q)(Q-q^2) Z^{-7}',
            'identity': 'R = A(Z) T(qZ) - B(Z/q) T(Z)',
            'telescoping': 'G(M,r) = B(Z/q) T(Z) f(M,r); G(M,0) = 0 (factor 1-Z^2) and '
                           'G(M,M+1) = 0 (1/(q;q)_{M-r} = 0 at r = M+1), so sum_r F(M,r) = 0 for every M >= 0',
        },
        'classical_limit': {
            'curve': 'P(t,x) = -sum_j c_j(1,t) x^j = x^7+4x^6+(4-4t)x^5-11t x^4+(5t^2-6t)x^3'
                     '+(8t^2+t)x^2+(t^2-2t^3)x-t^3',
            'source': 'details F.3.3'},
        'supports': ['details F.3.1', 'details F.3.2', 'details F.3.3', 'further 3.3.4(a)'],
    }
    w(os.path.join(CERTS, 'sigma2313_gosper.json'), gos)


def records_to_polys(recs):
    """Inverse of records_from_polys."""
    polys = {}
    for r in recs:
        j, d, q0, cs = r['j'], r['t'], r['q0'], r['c']
        p = polys.setdefault(j, {})
        for k, c in enumerate(cs):
            if c:
                p[(q0 + k, d)] = c
    return [polys.get(j, {}) for j in range(max(polys) + 1)]


if __name__ == '__main__':
    main()
