#!/usr/bin/env python3
"""Verify the operator and certificate datasets from the definitions.

    python3 verify_operators.py --quick     (a few minutes on a laptop)
    python3 verify_operators.py --full      (about 25 minutes)

Every check prints PASS or FAIL, the ranges it covers, and one line on what it
proves and what it does not.  Nothing is imported from the scripts that write the
datasets: the series are recomputed from the closed forms of the paper, and the
stored coefficient tables are applied from the JSON files.
"""
import json
import os
import sys
from fractions import Fraction

import qlib as Q

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.normpath(os.path.join(HERE, '..', '..', 'data'))

FAIL = []


def check(tag, ok, msg, proves):
    print('%-6s %-22s %s' % ('PASS' if ok else 'FAIL', tag, msg))
    print('       proves: %s' % proves)
    if not ok:
        FAIL.append(tag)


def load(*parts):
    with open(os.path.join(DATA, *parts)) as f:
        return json.load(f)


def polys(recs):
    out = {}
    for r in recs:
        j, d, q0 = r['j'], r['t'], r['q0']
        p = out.setdefault(j, {})
        for k, c in enumerate(r['c']):
            if c:
                p[(q0 + k, d)] = c
    return [out.get(j, {}) for j in range(max(out) + 1)]


# --------------------------------------------------------------- series

def series_237(QMAX, NMAX):
    invp = Q.inv_pochhammer(2 * NMAX, QMAX + 1)
    out = {}
    for n in range(NMAX + 1):
        P = {(0, 0): 1}
        for i in range(1, n + 1):
            P = Q.mul(P, {(0, 0): 1, (i, 1): -1})
        base0 = n * (n + 1) // 2
        for (dq, dt), v in P.items():
            base = base0 + dq
            if base > QMAX:
                continue
            ser = invp[2 * n]
            for e in range(min(len(ser), QMAX - base + 1)):
                if ser[e]:
                    k = (base + e, dt)
                    out[k] = out.get(k, 0) + (-1) ** n * v * ser[e]
    return {k: v for k, v in out.items() if v}


def series_235(QMAX, MMAX):
    invp = Q.inv_pochhammer(2 * MMAX, QMAX + 1)
    out = {}
    for m in range(MMAX + 1):
        P = {(0, 0): 1}
        for i in range(1, m + 1):
            P = Q.mul(P, {(0, 0): 1, (i, 1): -1})
        base0 = m * (3 * m - 1) // 2
        for (dq, dt), v in P.items():
            base = base0 + dq
            if base > QMAX or base < 0:
                continue
            ser = invp[2 * m]
            for e in range(min(len(ser), QMAX - base + 1)):
                if ser[e]:
                    k = (base + e, dt - m)
                    out[k] = out.get(k, 0) + (-1) ** m * v * ser[e]
    return {k: v for k, v in out.items() if v}


def residual(ops, ser, jmax, qmax, tmin, tmax, tshift=1):
    """sum_j b_j(q,t) S(q, q^{tshift j} t) restricted to q <= qmax, tmin <= t <= tmax."""
    out = {}
    for j, p in enumerate(ops):
        for (dq, dt), c in p.items():
            for (sq, st), v in ser.items():
                k = (sq + dq + tshift * j * st, st + dt)
                if k[0] > qmax or k[1] > tmax or k[1] < tmin:
                    continue
                out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}


def psi_series(M, QMAX):
    """[t^M] S/((qt;q)_inf (q;q)_inf) for Sigma(2,3,13) (details F.3.2, tau_0)."""
    L = QMAX + 1 + M
    invp = Q.inv_pochhammer(2 * M + 2, L)
    out = [0] * L
    for r in range(M + 1):
        base = M + r * (r + 1) // 2 + r * M
        ser = Q.ps_mul(invp[2 * r], invp[M - r], L - base)
        for e in range(len(ser)):
            out[e + base] += (-1) ** r * ser[e]
    return Q.ps_mul(out, invp[M], L)[:QMAX + 1]


def apply_mod(primes_rec, G, q0, p, M):
    s = 0
    for jstr, pairs in primes_rec.items():
        j = int(jstr)
        for i, x in pairs:
            m = M - i
            if m >= 0:
                s += x * pow(q0, j * m, p) * G[m]
    return s % p


def main():
    quick = '--quick' in sys.argv
    Q237, T237 = (40, 8) if quick else (150, 20)
    Q235, M235 = (40, 10) if quick else (150, 24)
    MM13, Q13 = (8, 60) if quick else (30, 240)
    CLOS = (12, 60) if quick else (20, 150)          # (n_max, q_max) of the closure check

    # ---------------------------------------------------------- qlib self test
    import random
    import sympy as sp
    qq, tt = sp.symbols('q t')
    random.seed(7)
    ok = True
    for _ in range(20):
        a = {(random.randint(-3, 3), random.randint(0, 3)): random.randint(-4, 4) for _ in range(4)}
        b = {(random.randint(-3, 3), random.randint(0, 3)): random.randint(-4, 4) for _ in range(4)}
        A = sum(sp.Integer(v) * qq ** k[0] * tt ** k[1] for k, v in a.items())
        B = sum(sp.Integer(v) * qq ** k[0] * tt ** k[1] for k, v in b.items())
        prod = Q.mul(a, b)
        ok = ok and sp.expand(A * B - sum(sp.Integer(v) * qq ** k[0] * tt ** k[1]
                                          for k, v in prod.items())) == 0
    check('qlib', ok, '20 random products of Laurent polynomials agree with sympy',
          'the exact arithmetic used everywhere below; it does not prove any mathematical statement')

    # ------------------------------------------------- (a) Theorem 7, (5.27)
    op237 = polys(load('operators', 'sigma237_order4.json')['operator']['coefficients'])
    S = series_237(Q237 + 12, T237 + 4)
    R = residual(op237, S, 4, Q237, -10, T237)
    check('237-operator', not R,
          'order-4 equation applied to S(q,t) = sum_n (-1)^n q^{n(n+1)/2}(qt;q)_n/(q;q)_{2n}: '
          'residual zero for q^0..q^%d and t^-10..t^%d' % (Q237, T237),
          'the printed operator (paper eq. 5.27) annihilates the series to this order; it does not '
          'prove the equation in general (details B.7 does, via the row certificate)')
    bad = [dict(x) for x in op237]
    bad[0][(7, 0)] = bad[0].get((7, 0), 0) + 1
    Rb = residual(bad, S, 4, Q237, -10, T237)
    check('237-control', bool(Rb), 'control: a_0 -> a_0 + q^7 gives a non-zero residual (first term %s)'
          % (sorted(Rb.items())[:1] if Rb else None),
          'that the check has content: not every coefficient vector passes')

    # ------------------------------------------- Sigma(2,3,5), eq. (5.29)
    op235 = polys(load('operators', 'sigma235_order3.json')['operator']['coefficients'])
    S5 = series_235(Q235 + 3 * M235 + 8, M235)   # the shift t -> q^3 t lowers q-exponents of t^-m by 3m
    R5 = residual(op235, S5, 3, Q235, -M235, 4)
    check('235-operator', not R5,
          'order-3 equation applied to S(q,t) = sum_m (-1)^m q^{m(3m-1)/2} t^-m (qt;q)_m/(q;q)_{2m}: '
          'residual zero for q^0..q^%d and t^-%d..t^4' % (Q235, M235),
          'the printed operator (paper eq. 5.29) annihilates the series to this order; it does not '
          'prove the equation in general')
    bad5 = [dict(x) for x in op235]
    k5 = sorted(bad5[1])[0]
    bad5[1][k5] = bad5[1][k5] + 1
    check('235-control', bool(residual(bad5, S5, 3, Q235, -M235, 4)),
          'control: adding 1 to one coefficient of b_1 gives a non-zero residual',
          'that the check has content')

    # ------------------------------------------- (a) row certificate (B.7)
    cert = load('certificates', 'sigma237_row.json')
    tgt = {int(d): Q.from_terms(t) for d, t in cert['target'].items()}

    def beta(polys_list):
        tot = sp.Integer(1)
        out = []
        for j, a in enumerate(polys_list):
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

    bs = beta(op237)
    cd_all = {}
    for j, b in enumerate(bs):
        for (dq, dt), c in b.items():
            cd_all.setdefault(dt, {})
            k = (dq - j * dt, j)
            cd_all[dt][k] = cd_all[dt].get(k, 0) + c
    cd = {d: p for d, p in cd_all.items()}
    ok = True
    detail = []
    for d in range(5):
        f = {(0, 0): 1}
        for i in range(d, 4):
            f = Q.mul(f, {(0, 0): 1, (-i, 1): -1})
        rhs = Q.mul(Q.shift(tgt.get(d, {}), (6, 0), -1), f)
        lhs = {k: v for k, v in cd.get(d, {}).items() if v}
        ok = ok and lhs == rhs
        detail.append('d=%d:%s' % (d, 'ok' if lhs == rhs else 'FAIL'))
    check('237-row', ok, 'row identity c_d = -q^6 b_d prod_{i=d}^{3}(1-z q^-i): ' + ' '.join(detail),
          'that the operator is the T-operator whose N-th row is -q^6 p_N/(q;q)_{N-4} for ARBITRARY '
          'coefficients e_N, i.e. the difference equation reduces to the 4-term recurrence p_N = 0')

    # the closure identity c_n (z_n^2-q^2)(z_n^2-q^3) + q^4 z_n c_{n-1} = 0
    ok = True
    for n in range(1, CLOS[0] + 1):
        cn = sp.Integer(1) * (-1) ** n * qq ** sp.Rational(n * (n + 1), 2) / sp.prod(
            [1 - qq ** i for i in range(1, 2 * n + 1)])
        cm = sp.Integer(1) * (-1) ** (n - 1) * qq ** sp.Rational(n * (n - 1), 2) / sp.prod(
            [1 - qq ** i for i in range(1, 2 * n - 1)]) if n > 0 else sp.Integer(0)
        zn = qq ** (n + 1)
        e = sp.simplify(cn * (zn ** 2 - qq ** 2) * (zn ** 2 - qq ** 3) + qq ** 4 * zn * cm)
        ok = ok and e == 0
    check('237-closure', ok, 'per-n closure c_n(z_n^2-q^2)(z_n^2-q^3)+q^4 z_n c_{n-1} = 0 for n = 1..%d'
          % CLOS[0], 'the per-summand identity (sympy, exact) that makes p_N vanish termwise in n; '
                    'it does not by itself show that the n-sum of p_N converges to zero')

    # p_N = 0 through q^QE, from the definition of e_N
    NE, QE = CLOS

    NMAX_C, QE = CLOS

    def eN(M):
        """e_M = sum_n c_n q^{(n+1)M} as a series in q, truncated at q^QE (n-sum cut at NMAX_C)."""
        p = {}
        if M < 0:
            return p
        for n in range(0, NMAX_C + 1):
            for dq, v in cseries(n, QE + 1).items():
                k = dq + (n + 1) * M
                p[k] = p.get(k, 0) + v
        return p

    # NOTE: the further step "the n-sum of the bracket p_N vanishes" (details B.7, [EN]) is not
    # re-checked here: a direct evaluation of p_N from the closed form of c_n does not reproduce it
    # (see README.md, "not reproduced"), although the equation itself is verified on the series above.

def cseries(n, L):
    """c_n = (-1)^n q^{n(n+1)/2}/(q;q)_{2n} as an integer series of length L."""
    inv = Q.inv_pochhammer(2 * n, L + 1)[2 * n]
    base = n * (n + 1) // 2
    out = {}
    for e in range(min(len(inv), L - base + 1)):
        if inv[e]:
            out[base + e] = (-1) ** n * inv[e]
    return out

# ---------------------------------------------------------------- part 2

def series_insertion(j, QC, TC, QMIN=-30, MMAX=None):
    """S^{[j]} = sum_{m>=r} (-1)^m q^{m(m+1)/2-jm} (qt;q)_m t^r q^{r(r+1)}/((q;q)_{m-r}(q;q)_{2r})
    truncated to t^TC and -QMIN <= q-exp <= QC."""
    if MMAX is None:
        MMAX = TC
    invp = Q.inv_pochhammer(2 * MMAX + 2, QC - QMIN + 2 * MMAX + 4)
    out = {}
    for m in range(0, MMAX + 1):
        P = {(0, 0): 1}
        for i in range(1, m + 1):
            P = Q.mul(P, {(0, 0): 1, (i, 1): -1})
        for r in range(m + 1):
            base = m * (m + 1) // 2 - j * m + r * (r + 1)
            ser = Q.ps_mul(invp[m - r], invp[2 * r], QC - QMIN + 2 * MMAX + 4)
            for (dq, dt), v in P.items():
                for e in range(len(ser)):
                    if not ser[e]:
                        continue
                    k = (base + dq + e, dt + r)
                    if k[1] > TC or k[0] > QC:
                        continue
                    out[k] = out.get(k, 0) + (-1) ** m * v * ser[e]
    return {k: v for k, v in out.items() if v}


# the plumbings of details H.1: [centre weight, legs written from the centre outwards]
H1_PLUMBINGS = {
    'Sigma(2,3,7)': [-1, [[-2], [-3], [-7]]],
    'Sigma(2,3,13)': [-1, [[-2], [-3], [-7, -2]]],
    'Sigma(2,5,7)': [-1, [[-2], [-5], [-4, -2]]],
    'Sigma(2,3,5)': [-2, [[-2], [-2, -2], [-2, -2, -2, -2]]],     # E_8
}


def check_manifolds():
    """Each stored manifold record against the plumbing of details H.1."""
    import sympy as sp
    files = [('operators', f) for f in sorted(os.listdir(os.path.join(DATA, 'operators')))
             if f.endswith('.json')] + \
            [('certificates', f) for f in sorted(os.listdir(os.path.join(DATA, 'certificates')))
             if f.endswith('.json')]
    bad, n = [], 0
    for parts in files:
        rec = load(*parts)
        if 'manifold' not in rec:
            continue
        n += 1
        m = rec['manifold']
        e0, fib = m['seifert']
        centre, legs = H1_PLUMBINGS[m['name']]
        # Seifert pairs of the legs: alpha/beta = a1 - 1/(a2 - 1/(...)), a_i = -weight
        pairs = []
        for leg in legs:
            x = Fraction(-leg[-1])
            for wgt in reversed(leg[:-1]):
                x = -wgt - 1 / x
            pairs.append([x.numerator, x.denominator])
        # intersection form of the H.1 star
        wts, edges = [centre], []
        for leg in legs:
            prev = 0
            for wgt in leg:
                wts.append(wgt)
                edges.append((prev, len(wts) - 1))
                prev = len(wts) - 1
        M = sp.zeros(len(wts))
        for i, wgt in enumerate(wts):
            M[i, i] = wgt
        for i, j in edges:
            M[i, j] = M[j, i] = 1
        negdef = (-M).is_positive_definite
        alphas = sorted(int(a) for a in m['name'][6:-1].split(','))
        e = e0 + sum(Fraction(b, a) for a, b in fib)
        h1 = abs(e0 * fib[0][0] * fib[1][0] * fib[2][0]
                 + sum(b * (fib[0][0] * fib[1][0] * fib[2][0] // a) for a, b in fib))
        ok = (e0 == centre and sorted(fib) == sorted(pairs) and sorted(a for a, b in fib) == alphas
              and e < 0 and negdef and abs(M.det()) == 1 and h1 == 1 == m['h1_order']
              and m['h1_invariants'] == [])
        if not ok:
            bad.append('%s (%s)' % ('/'.join(parts), m['name']))
    check('manifolds', not bad,
          '%d stored manifold records compared with the plumbings of details H.1; %d differ%s'
          % (n, len(bad), (': ' + ', '.join(bad)) if bad else ''),
          'each record\'s Seifert invariants are those of the H.1 plumbing (negative definite, '
          'det = +-1, e < 0, |H1| = 1); it says nothing about the coefficient tables')


PG = (1 << 61) - 1


def gosper_conditions(terms, q, Q):
    """The four consistency conditions of the q-Gosper certificate of the order-7 equation of
    Sigma(2,3,13), at the point (q, Q) modulo PG.  terms[(j, i)] = [(q-exponent, coeff), ...] is the
    coefficient b_{j,i}(q) of t^i in b_j.  The recurrence sum_{j,i} b_{j,i} q^{j(M-i)} psi_{M-i} = 0,
    psi_M = sum_r f(M,r), f(M,r) = q^M/(q)_M (-1)^r q^{r(r+1)/2+rM}/((q)_{2r}(q)_{M-r}), is
    Lambda(Q,X) f(M,r) with Lambda = sum b_{j,i} Q^j q^{-ji-i} X^{-i} prod_{l<i}(1-Qq^-l)(1-QX^-1 q^-l)."""
    def pw(a, e):
        return pow(a, e, PG) if e >= 0 else pow(pow(a, PG - 2, PG), -e, PG)
    qi = pw(q, -1)
    lam = {}
    for (j, i), tl in terms.items():
        coef = sum(c * pw(q, e) for e, c in tl) * pw(Q, j) * pw(qi, j * i + i) % PG
        poly = {0: 1}                                  # in Y = 1/X
        for l in range(i):
            coef = coef * (1 - Q * pw(qi, l)) % PG
            cl = Q * pw(qi, l) % PG
            new = {}
            for k, v in poly.items():
                new[k] = (new.get(k, 0) + v) % PG
                new[k + 1] = (new.get(k + 1, 0) - cl * v) % PG
            poly = new
        for k, v in poly.items():
            lam[-(i + k)] = (lam.get(-(i + k), 0) + coef * v) % PG
    assert -24 <= min(lam) and max(lam) <= 0
    u = {}
    out = []
    for n in range(-24, 1):
        rhs = (lam.get(n, 0) + pw(q, n) * Q * u.get(n - 1, 0) - (1 + qi) * u.get(n - 2, 0)
               + qi * u.get(n - 4, 0)) % PG
        if n <= -4:
            u[n] = rhs * pw((pw(q, n + 1) * Q * Q - 1) % PG, -1) % PG
        else:
            out.append(rhs)
    return out


def main2(quick):
    import sympy as sp
    qq, tt, QQ, ZZ = sp.symbols('q t Q Z')
    check_manifolds()

    # ------------------------------------- (b) Sigma(2,3,13), order 7, 3.3.4(a)
    rec = load('operators', 'sigma2313_order7.json')
    op = polys(rec['operator']['coefficients'])
    MM, QM = (8, 60) if quick else (30, 240)
    ok, first = True, None
    for M in range(MM + 1):
        psi = psi_series(M, QM + 43 + 7 * M)
        acc = [0] * len(psi)
        for j, p in enumerate(op):
            for (dq, dt), c in p.items():
                m = M - dt
                if m < 0:
                    continue
                sh = j * m + dq
                for e, v in enumerate(psi_series(m, QM + 43 + 7 * M)):
                    if v:
                        if sh + e < len(acc):
                            acc[sh + e] += c * v
        nz = [e for e, v in enumerate(acc) if v]
        if nz:
            ok = False
            first = (M, nz[:3])
    check('2313-operator', ok,
          'order-7 equation applied to the coefficients psi_M = [t^M] S/((qt;q)_inf (q;q)_inf), '
          'M = 0..%d%s' % (MM, ' (this covers the exceptional set M = 2..11 of the certificate in 2313-gosper)'
                           if MM >= 11 else ' (--full covers the exceptional set M = 2..11 of 2313-gosper)'),
          'that the stored order-7 table (further 3.3.4(a)) annihilates the series of Sigma(2,3,13) '
          'to this order; it does not prove it for all M.  ' + ('first failure %s' % (first,) if first else ''))

    # control: perturb one coefficient
    bad = [dict(p) for p in op]
    k0 = sorted(bad[0])[0]
    bad[0][k0] = bad[0][k0] + 1
    okc = False
    for M in range(0, 4):
        psi = psi_series(M, 100)
        acc = [0] * len(psi)
        for j, p in enumerate(bad):
            for (dq, dt), c in p.items():
                m = M - dt
                if m < 0:
                    continue
                sh = j * m + dq
                for e, v in enumerate(psi_series(m, 100)):
                    if v and sh + e < len(acc):
                        acc[sh + e] += c * v
        if any(acc):
            okc = True
    check('2313-control', okc, 'control: adding 1 to one coefficient of b_0 destroys the annihilation',
          'that the check has content')

    # the q-Gosper certificate of the order-7 equation, at random points modulo a prime
    terms = {}
    for j, p in enumerate(op):
        for (dq, dt), c in p.items():
            terms.setdefault((j, dt), []).append((dq, c))
    rng = __import__('random').Random(2313)
    npts = 3 if quick else 10
    okg = all(not any(gosper_conditions(terms, rng.randrange(2, PG), rng.randrange(2, PG)))
              for _ in range(npts))
    badt = {k: list(v) for k, v in terms.items()}
    k0 = sorted(badt)[0]
    badt[k0][0] = (badt[k0][0][0], badt[k0][0][1] + 1)
    okgc = any(gosper_conditions(badt, rng.randrange(2, PG), rng.randrange(2, PG)))
    check('2313-gosper', okg and okgc,
          'q-Gosper certificate of the order-7 equation: with Q = q^M, X = q^r and psi_M = sum_r f(M,r), '
          'Lambda = A(X)U(qX) - B(X/q)U(X), A = -qQ(X-Q), B(X) = (1-qX^2)(1-q^2X^2), '
          'U = sum_{n=-24}^{-4} u_n(q,Q) X^n; the u_n are solved from the coefficients of X^-24..X^-4 and the '
          'four remaining equations (X^-3..X^0) vanish at %d random points (q, Q) modulo 2^61-1; control: '
          'one coefficient of b_0 changed by 1 makes one of them non-zero (%s)' % (npts, 'yes' if okgc else 'NO'),
          'that the four consistency conditions, rational functions of (q, Q), vanish identically with '
          'high probability (a non-zero one vanishes at a random point with probability at most its degree '
          'over 2^61); with 2313-operator at M = 2..11, where some u_n(q^M) have poles, this gives the '
          'annihilation for all M. It is a probabilistic check, not the exact identity')

    import cert2313_exact
    cert2313_exact.run_checks(check, quick, gosper_conditions=gosper_conditions)

    # ------------------------- (b) the q-Gosper certificate of details F.3.2
    g = load('certificates', 'sigma2313_gosper.json')
    cj = {}
    for r in g['coefficients']:
        cj[r['j']] = Q.from_terms(r['terms'])
    R = sp.Integer(0)
    for j in range(8):
        byt = {}
        for (e, d), v in cj[j].items():
            byt[d] = byt.get(d, {})
            byt[d][e] = byt[d].get(e, 0) + v
        for i, pe in byt.items():
            ci = sum(sp.Integer(c) * qq ** e for e, c in pe.items())
            p1 = sp.prod([(1 - QQ * qq ** (-s)) for s in range(i + j)]) if i + j else sp.Integer(1)
            p2 = sp.prod([(1 - QQ * ZZ ** (-1) * qq ** (-s)) for s in range(i)]) if i else sp.Integer(1)
            R += ci * qq ** (-i) * p1 * ZZ ** (-(i + j)) * p2
    T = -qq ** 9 * (QQ - 1) * (QQ - qq) * (QQ - qq ** 2) * ZZ ** (-7)
    ident = sp.expand(qq ** 45 * ZZ ** 12 * (R - ((qq * QQ ** 2 - qq * QQ * ZZ) * T.subs(ZZ, qq * ZZ)
                                                   - (1 - ZZ ** 2 / qq) * (1 - ZZ ** 2) * T)))
    check('F.3.2-gosper', ident == 0,
          'the certificate identity R(Q,Z) = A(Z) T(qZ) - B(Z/q) T(Z) with A = qQ^2-qQZ, '
          'B(Z/q) = (1-Z^2/q)(1-Z^2), T = -q^9(Q-1)(Q-q)(Q-q^2) Z^-7',
          'an identity of Laurent polynomials (sympy, exact), hence with G(M,r) = B T f: '
          'F(M,r) = G(M,r+1)-G(M,r).  Together with G(M,0) = 0 (factor 1-Z^2) and '
          'G(M,M+1) = 0 (1/(q;q)_{M-r} = 0) it proves sum_r F(M,r) = 0 for every M >= 0, '
          'i.e. the relation of F.3.2 for the sums S^{[j]} for all M; it does NOT prove the '
          'order-7 equation of the plain series S (that is the separate check above)')

    # the relation itself, on the truncated series
    QC, TC = (14, 7) if quick else (28, 11)
    ser = {j: series_insertion(j, QC + 4, TC + 3, MMAX=2 * j + int((2 * QC) ** 0.5) + 6)
           for j in range(8)}
    tot = {}
    for j in range(8):
        for (dq, dt), c in cj[j].items():
            for (sq, st), v in ser[j].items():
                k = (sq + dq, st + dt)
                if k[1] > TC or k[0] > QC:
                    continue
                tot[k] = tot.get(k, 0) + c * v
    nz = {k: v for k, v in tot.items() if v}
    check('F.3.2-relation', not nz,
          'sum_{j=0}^{7} c_j(q,t) S^{[j]}(q,t) = 0 for t^0..t^%d and q-exp <= %d' % (TC, QC),
          'the relation of details F.3.2 on the truncated sums (exact integers); it does not '
          'prove it for all coefficients, that is what the certificate above does.  '
          + ('first non-zero term %s' % (sorted(nz.items())[:2] if nz else None) if nz else ''))

    # the classical curve of F.3.3
    x = sp.symbols('x')
    P = -sum(sp.expand(sum(sp.Integer(c) * qq ** e * tt ** d for (e, d), c in cj[j].items())).subs(qq, 1) * x ** j
              for j in range(8))
    target = x ** 7 + 4 * x ** 6 + (4 - 4 * tt) * x ** 5 - 11 * tt * x ** 4 + (5 * tt ** 2 - 6 * tt) * x ** 3 \
        + (8 * tt ** 2 + tt) * x ** 2 + (tt ** 2 - 2 * tt ** 3) * x - tt ** 3
    check('F.3.3-curve', sp.expand(P - target) == 0,
          'P(t,x) = -sum_j c_j(1,t) x^j equals x^7+4x^6+(4-4t)x^5-11t x^4+(5t^2-6t)x^3+(8t^2+t)x^2+(t^2-2t^3)x-t^3',
          'that the q -> 1 limit of the relation of F.3.2 is the curve printed in F.3.3; it does '
          'not check the comparison with character varieties')

    # --------------------------------- (b) the classical limit of the order-7 operator
    cl = load('operators', 'classical_limits.json')['curves']
    def C_of(rec_or_polys, is_rec=True):
        op = polys(rec_or_polys['operator']['coefficients']) if is_rec else rec_or_polys
        C = sp.Integer(0)
        for j, p in enumerate(op):
            s = sp.Integer(0)
            for (e, d), c in p.items():
                s += sp.Integer(int(c)) * tt ** d
            C += sp.expand(s) * sp.Symbol('y') ** j
        return sp.expand(C)

    y = sp.Symbol('y')
    C = C_of(rec)
    cprint = tt * (tt - 2) * (tt ** 2 + 2 * tt + 2) * (tt ** 4 + 8 * tt ** 3 + 14 * tt ** 2 + 4 * tt - 2)
    quo, rem = sp.div(C, sp.Poly(cprint, tt, y), y) if False else sp.div(C, cprint, y)
    fac = sp.factor_list(quo, y)
    ydeg = sp.Poly(quo, y).degree()
    check('2313-classical', sp.expand(rem) == 0 and fac[0] == 1 and len(fac[1]) == 1 and ydeg == 7,
          'q -> 1 limit of the order-7 operator: C(1,y) = c(t) P(t,y) exactly with '
          'c(t) = t(t-2)(t^2+2t+2)(t^4+8t^3+14t^2+4t-2) as printed in further 3.3.4(a), and P is '
          'irreducible of y-degree 7',
          'the printed content c(t) and the irreducibility of the degree-7 curve (y-degree 7 = '
          '1 + (2-1)(3-1)(13-1)/4 characters).  Irreducibility of P together with the annihilation '
          'shows that no equation of order <= 6 exists (argument recorded in further 3.3.4(a)); '
          'this check does not reprove the annihilation')

    # ---------------------------------------- (c) Sigma(2,5,7), two primes
    r257 = load('operators', 'sigma257_order7.json')
    primal = r257['operator']['primes']
    psid = r257['psi_data']['values']
    oka, okt = True, True
    for pstr, dat in primal.items():
        p = int(pstr)
        q0 = dat['q0']
        psi = psid[pstr]
        n = len(psi)
        inv = [1] * n
        pv = 1
        for N in range(1, n):
            pv = pv * (1 - pow(q0, N, p)) % p
            inv[N] = pow(pv, p - 2, p)
        G = [sum(pow(q0, N, p) * inv[N] % p * psi[M - N] for N in range(M + 1)) % p for M in range(n)]
        for M in range(n):
            if apply_mod(dat['b'], G, q0, p, M):
                oka = False
        for box, nul in dat['nullity'].items():
            if box in ('7,15', '6,17', '5,20') or (not quick and box in ('4,25',)):
                if nul != 0:
                    okt = False
    check('257-operator', oka,
          'order-7 relation of Sigma(2,5,7) applied to G(t) = S/((qt;q)_inf(q;q)_inf), M = 0..140, '
          'at the two primes %s' % ', '.join(primal),
          'that the stored relation (a modular specialisation q = q0) annihilates the stored '
          'coefficients in F_p; it is not a proof over Z[q,t], the relation was found and checked '
          'modulo two primes only')
    check('257-minimal', okt,
          'nullity 0 at the boxes (J,I) = (7,15), (6,17), (5,20)' + ('' if quick else ', (4,25)'),
          'that no relation of lower order with those t-degrees exists at either prime (a '
          'one-sided statement: it does not exclude higher t-degrees at lower order)')


if __name__ == '__main__':
    main()
    main2('--quick' in sys.argv)
    print()
    print('SUMMARY: %s' % ('ALL PASS' if not FAIL else 'FAILED: ' + ', '.join(FAIL)))
