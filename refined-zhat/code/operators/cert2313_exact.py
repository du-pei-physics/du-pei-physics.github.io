#!/usr/bin/env python3
"""Exact q-Gosper certificate of the order-7 equation of Sigma(2,3,13).

The module proves, without truncation, that the order-7 table of
``data/operators/sigma2313_order7.json`` annihilates the coefficients of
``S(q,t)/((qt;q)_inf (q;q)_inf)`` for Sigma(2,3,13), supporting details F.5 and
further 3.3.4(a).  The proof is the fraction-free q-Gosper certificate: with
Q = q^M, X = q^r and

    psi_M = sum_{r=0}^M f(M,r),
    f(M,r) = q^M/(q)_M (-1)^r q^{r(r+1)/2+rM} / ((q)_{2r} (q)_{M-r}),

the coefficient of t^M in the equation is ``sum_{j,i} b_{j,i}(q) q^{j(M-i)}
psi_{M-i}``.  Writing ``Lambda(Q,X)`` for the operator applied to ``f(M,r)``,

    Lambda = sum_{j,i} b_{j,i}(q) Q^j q^{-ji-i} X^{-i}
             prod_{l<i} (1 - Q q^{-l}) (1 - Q X^{-1} q^{-l}),

the Gosper form Lambda = A(X) U(qX) - B(X/q) U(X) with
A = -qQ(X-Q), B(X) = (1-qX^2)(1-q^2X^2), U = sum_{n=-24}^{-4} u_n X^n gives
a telescoping certificate.  The u_n are obtained from the coefficient
recurrence

    u_n (q^{n+1} Q^2 - 1) = Lambda_n + q^n Q u_{n-1}
                            - (1 + q^{-1}) u_{n-2} + q^{-1} u_{n-4},

solved from n = -24 with u_n = 0 for n < -24.  The four coefficients at
X^{-3}, ..., X^0 must vanish: these are the consistency conditions.  The
computation is fraction free: with D_n = prod_{k=-24}^{n}(q^{k+1}Q^2-1) and
N_n = D_n u_n (a polynomial in Z[q^{+-1}, Q]),

    N_n = D_{n-1} Lambda_n + q^n Q N_{n-1}
          - (1+q^{-1})(q^n Q^2-1) N_{n-2}
          + q^{-1}(q^{n-2}Q^2-1)(q^{n-1}Q^2-1)(q^n Q^2-1) N_{n-4},

where N_k = 0 outside -24 <= k <= -4.  For n = -3,...,0 the same right-hand
side must vanish identically; this is the exact form of the four consistency
conditions.

Both the operator table and the certificate are read from the data folder
relative to this file.  The stored certificate
``data/certificates/sigma2313_order7_cert.json.gz`` holds the numerators N_n;
``verify_stored`` checks it directly against the identity above, without
solving the recurrence.

Usage::

    python3 cert2313_exact.py --quick        # certificate + recurrence M = 0..15
    python3 cert2313_exact.py --full         # certificate + recurrence M = 0..40
    python3 cert2313_exact.py --write-cert   # rewrite the stored certificate

The functions take a callback ``check(tag, ok, msg, proves)`` (the signature of
``verify_operators.check``); ``run_checks`` calls them from there.
"""
import gzip
import io
import json
import os
import random
import sys
import time

from sympy.polys.densearith import dup_mul
from sympy.polys.domains import ZZ

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.normpath(os.path.join(HERE, '..', '..', 'data'))
OPERATOR = os.path.join(DATA, 'operators', 'sigma2313_order7.json')
CERTFILE = os.path.join(DATA, 'certificates', 'sigma2313_order7_cert.json.gz')
PG = (1 << 61) - 1
LO, HI = -24, -4


# ------------------------------------------------------------------ polynomials
# A polynomial in Z[q^{+-1}, Q] is a dict {(q_exponent, Q_exponent): integer}.
# Lambda lives in Z[q^{+-1}, Q, X^{+-1}] and is a dict
# {(X_exponent, q_exponent, Q_exponent): integer}.

def _add2(A, B, sign=1):
    R = dict(A)
    get = R.get
    for k, v in B.items():
        nv = get(k, 0) + sign * v
        if nv:
            R[k] = nv
        elif k in R:
            del R[k]
    return R


def _mul2(A, B):
    R = {}
    get = R.get
    for (qa, Qa), va in A.items():
        for (qb, Qb), vb in B.items():
            k = (qa + qb, Qa + Qb)
            R[k] = get(k, 0) + va * vb
    return {k: v for k, v in R.items() if v}


def _add3(A, B, sign=1):
    R = dict(A)
    for k, v in B.items():
        nv = R.get(k, 0) + sign * v
        if nv:
            R[k] = nv
        elif k in R:
            del R[k]
    return R


def _mul3(A, B):
    R = {}
    get = R.get
    for (na, qa, Qa), va in A.items():
        for (nb, qb, Qb), vb in B.items():
            k = (na + nb, qa + qb, Qa + Qb)
            R[k] = get(k, 0) + va * vb
    return {k: v for k, v in R.items() if v}


def _power(a, e, p):
    """a^e mod p for a Python integer exponent e (positive or negative)."""
    a %= p
    if e < 0:
        return pow(pow(a, p - 2, p), -e, p)
    return pow(a, e, p)


def _eval2(poly, q, Q, p=PG):
    return sum(v * _power(q, dq, p) * _power(Q, dQ, p)
               for (dq, dQ), v in poly.items()) % p


# --------------------------------------------------------------------- operator
def load_operator(path=None):
    """Return (J, I, b) with b[(j, i)] = {q_exponent: coefficient}."""
    with open(path or OPERATOR) as f:
        rec = json.load(f)
    recs = rec['operator']['coefficients']
    J = max(r['j'] for r in recs)
    I = max(r['t'] for r in recs)
    b = {}
    for r in recs:
        p = b.setdefault((r['j'], r['t']), {})
        for k, c in enumerate(r['c']):
            if c:
                p[r['q0'] + k] = p.get(r['q0'] + k, 0) + c
    return J, I, b


def operator_terms(b):
    """The same table in the form used by verify_operators.gosper_conditions."""
    return {key: sorted(p.items()) for key, p in b.items() if p}


def perturbed_operator(J, I, b):
    """b with 1 added to the lowest-q coefficient of b_{0,0} (control)."""
    out = {k: dict(v) for k, v in b.items()}
    key = (0, 0)
    e = min(out.get(key, {0: 0}))
    out.setdefault(key, {})
    out[key][e] = out[key].get(e, 0) + 1
    if out[key][e] == 0:
        del out[key][e]
    return out


# ---------------------------------------------------------------- certificate
def build_lambda(J, I, b):
    """Lambda(Q,X) and its coefficients by X power, as dicts.

    Returns (lam, byn): lam[(n, q, Q)] is the coefficient of X^n q^q Q^Q;
    byn[n][(q, Q)] is the coefficient of X^n.  n runs from -24 to 0.
    """
    lam = {}
    factor = {(0, 0, 0): 1}
    for i in range(I + 1):
        if i > 0:
            l = i - 1
            factor = _mul3(factor, {(0, 0, 0): 1, (0, -l, 1): -1})
            factor = _mul3(factor, {(0, 0, 0): 1, (-1, -l, 1): -1})
        ci = {}
        for j in range(J + 1):
            p = b.get((j, i))
            if not p:
                continue
            for dq, c in p.items():
                k = (dq - j * i, j)
                ci[k] = ci.get(k, 0) + c
        ci = {k: v for k, v in ci.items() if v}
        term = {}
        for (qc, Qc), vc in ci.items():
            for (nf, qf, Qf), vf in factor.items():
                k = (nf - i, qc + qf - i, Qc + Qf)
                term[k] = term.get(k, 0) + vc * vf
        lam = _add3(lam, {k: v for k, v in term.items() if v})
    byn = {n: {} for n in range(LO, 1)}
    for (n, q, Q), v in lam.items():
        byn[n][(q, Q)] = v
    return lam, byn


def certificate(J, I, b, lam=None):
    """Fraction-free certificate N_n = D_n u_n and the four residuals.

    Returns a dict with ``D`` (D_n for LO <= n <= HI), ``N`` (N_n for
    LO <= n <= HI), ``res`` (right-hand side at n = -3,...,0, all zero for the
    true operator), ``monomials`` (total) and ``counts`` (per n).
    """
    if lam is None:
        lam, byn = build_lambda(J, I, b)
    else:
        byn = {n: {} for n in range(LO, 1)}
        for (n, q, Q), v in lam.items():
            byn[n][(q, Q)] = v
    # D_{n-1} for LO <= n <= 0, built iteratively
    Dm = {}
    Dprev = {(0, 0): 1}
    for n in range(LO, 1):
        Dm[n] = Dprev
        Dprev = _add2({(dq + n + 1, dQ + 2): v for (dq, dQ), v in Dprev.items()},
                      Dprev, -1)
    N = {}
    res = {}
    for n in range(LO, 1):
        R = _mul2(Dm[n], byn[n])
        if n - 1 in N:
            R = _add2(R, {(q + n, Q + 1): v for (q, Q), v in N[n - 1].items()})
        if n - 2 in N:
            f = _add2({(n, 2): 1}, {(0, 0): 1}, -1)
            h = _add2(f, {(q - 1, Q): v for (q, Q), v in f.items()}, 1)
            R = _add2(R, _mul2(h, N[n - 2]), -1)
        if n - 4 in N:
            g = {(0, 0): 1}
            for k in (n - 2, n - 1, n):
                g = _mul2(g, {(k, 2): 1, (0, 0): -1})
            R = _add2(R, _mul2({(-1, 0): 1}, _mul2(g, N[n - 4])), 1)
        if n <= HI:
            N[n] = R
        else:
            res[n] = R
    # D_n = D_{n-1} (q^{n+1}Q^2 - 1), for the stored certificate
    D = {}
    for n in range(LO, HI + 1):
        D[n] = _add2({(dq + n + 1, dQ + 2): v for (dq, dQ), v in Dm[n].items()},
                     Dm[n], -1)
    total = sum(len(v) for v in N.values())
    counts = {n: len(N[n]) for n in range(LO, HI + 1)}
    return {'D': D, 'N': N, 'res': res, 'monomials': total, 'counts': counts,
            'lam': lam}


def _monomial_summary(N):
    return ', '.join('%d:%d' % (n, len(N[n])) for n in range(LO, HI + 1))


def check_certificate(J, I, b, lam=None, check=None):
    """(a) The four consistency conditions vanish identically."""
    c = certificate(J, I, b, lam)
    bad = [n for n in range(-3, 1) if c['res'][n]]
    ok = not bad
    if check is not None:
        msg = ('fraction-free q-Gosper certificate of the order-7 equation: numerators '
               'N_n = D_n u_n for n = %d..%d have %d monomials in Z[q^{+-1},Q] '
               '(%s); the four consistency conditions at X^-3, X^-2, X^-1, X^0 '
               'vanish identically (nonzero: %s)'
               % (LO, HI, c['monomials'], _monomial_summary(c['N']),
                  ', '.join(map(str, bad)) if bad else 'none'))
        check('2313-cert-exact', ok, msg,
              'that the four consistency conditions of the q-Gosper certificate are exact '
              'Laurent-polynomial identities, i.e. that the displayed U(Q,X) satisfies '
              'Lambda = A(X)U(qX) - B(X/q)U(X); together with the endpoint factors this '
              'proves the order-7 equation for every M outside the pole set {2,...,11}')
    return ok, c


def check_control(J, I, b, check=None):
    """(b) Adding 1 to a coefficient of b_0 makes a consistency condition nonzero."""
    b2 = perturbed_operator(J, I, b)
    key = (0, 0)
    e = min(b[key]) if b.get(key) else 0
    c2 = certificate(J, I, b2)
    bad = [n for n in range(-3, 1) if c2['res'][n]]
    ok = bool(bad)
    if check is not None:
        check('2313-cert-control', ok,
              'control: add 1 to the coefficient of q^%d in b_{0,0} (b_0); the consistency '
              'conditions then fail at X^%s' % (e, ', X^'.join(map(str, bad)) if bad else 'none'),
              'that the exact check of 2313-cert-exact has content (a perturbed operator is '
              'rejected); PASS means the control failed as it must')
    return ok


def bundle_gosper_u(terms, q, Q):
    """The recursion of verify_operators.gosper_conditions, modulo PG.

    Returns (out, u): out are the four consistency values at n = -3..0 and u
    maps n = -24..-4 to u_n(q,Q).  The construction of Lambda follows
    gosper_conditions exactly (Y = 1/X).
    """
    qi = pow(q, PG - 2, PG)
    lam = {}
    for (j, i), tl in terms.items():
        coef = sum(c * _power(q, e, PG) for e, c in tl) % PG
        coef = coef * _power(Q, j, PG) % PG
        coef = coef * _power(qi, j * i + i, PG) % PG
        poly = {0: 1}
        for l in range(i):
            coef = coef * (1 - Q * _power(qi, l, PG)) % PG
            cl = Q * _power(qi, l, PG) % PG
            new = {}
            for k, v in poly.items():
                new[k] = (new.get(k, 0) + v) % PG
                new[k + 1] = (new.get(k + 1, 0) - cl * v) % PG
            poly = new
        for k, v in poly.items():
            lam[-(i + k)] = (lam.get(-(i + k), 0) + coef * v) % PG
    u = {}
    out = []
    for n in range(LO, 1):
        rhs = (lam.get(n, 0) + _power(q, n, PG) * Q * u.get(n - 1, 0)
               - (1 + qi) * u.get(n - 2, 0) + qi * u.get(n - 4, 0)) % PG
        if n <= HI:
            inv = _power((_power(q, n + 1, PG) * Q * Q - 1) % PG, -1, PG)
            u[n] = rhs * inv % PG
        else:
            out.append(rhs)
    return out, u


def check_modp(J, I, b, lam, N, D, check=None, npts=3, gosper_conditions=None):
    """(c) Exact u_n agree with the recursion of gosper_conditions mod 2^61-1."""
    terms = operator_terms(b)
    rng = random.Random(2313)
    points = []
    while len(points) < npts:
        q = rng.randrange(2, PG)
        Q = rng.randrange(2, PG)
        if all(_eval2(D[n], q, Q) != 0 for n in range(LO, HI + 1)):
            points.append((q, Q))
    ok = True
    detail = []
    for q, Q in points:
        out, u = bundle_gosper_u(terms, q, Q)
        if gosper_conditions is not None:
            out_bundle = gosper_conditions(terms, q, Q)
            if list(out_bundle) != list(out):
                ok = False
                detail.append(('bundle consistency', q, Q, out, out_bundle))
        for n in range(LO, HI + 1):
            exact = _eval2(N[n], q, Q) * _power(_eval2(D[n], q, Q), -1, PG) % PG
            if exact != u[n]:
                ok = False
                detail.append((q, Q, n, exact, u[n]))
        if any(out):
            ok = False
            detail.append(('consistency', q, Q, out))
    if check is not None:
        check('2313-cert-modp', ok,
              'cross-check of the exact u_n = N_n/D_n against the recursion of '
              'gosper_conditions at %d random points (q,Q) modulo 2^61-1; all 21 values '
              'agree%s' % (npts, '' if ok else ' FAILED: %s' % (detail[:2],)),
              'that the fraction-free numerators and denominators have the same '
              'normalisation and signs as the modular recursion; it is a consistency '
              'check of the exact computation, not an independent proof')
    return ok


def check_endpoints(check=None):
    """(e) The two telescoping endpoints, from the factors (1-X^2) and (X-Q)."""
    one = {(0, 0, 0): 1}
    # B(X) = (1 - qX^2)(1 - q^2X^2); after X -> X/q:
    # B(X/q) = (1 - X^2/q)(1 - X^2), which has the factor (1 - X^2).
    B0 = _mul3(_add2(one, {(2, 1, 0): 1}, -1), _add2(one, {(2, 2, 0): 1}, -1))
    B0sub = {}
    for (nx, dq, dQ), v in B0.items():
        B0sub[(nx, dq - nx, dQ)] = v
    Bsub = _mul3(_add2(one, {(2, -1, 0): 1}, -1), _add2(one, {(2, 0, 0): 1}, -1))
    ok = (Bsub == B0sub)
    # set X = 1 in B(X/q): at X = 1 the factor (1 - X^2) vanishes
    at1 = {}
    for (nx, dq, dQ), v in Bsub.items():
        at1[(dq, dQ)] = at1.get((dq, dQ), 0) + v
    at1 = {k: v for k, v in at1.items() if v}
    ok = ok and (at1 == {})
    # A(X) = -qQ X + qQ^2; at X = Q it is zero.
    A = {(1, 1, 1): -1, (0, 1, 2): 1}
    AQ = {}
    for (nx, dq, dQ), v in A.items():
        AQ[(dq, dQ + nx)] = AQ.get((dq, dQ + nx), 0) + v
    AQ = {k: v for k, v in AQ.items() if v}
    ok = ok and (AQ == {})
    if check is not None:
        check('2313-cert-endpoints', ok,
              'telescoping endpoints: B(X/q) = (1-X^2/q)(1-X^2) has the factor (1-X^2), '
              'so G(M,0) = B(1/q)U(1)f(M,0) = 0; A(X) = -qQ(X-Q) has the factor (X-Q), '
              'so at r = M (X = Q) the step to r = M+1 vanishes and G(M,M+1) = 0 '
              '(equivalently 1/(q)_{-1} = 0)',
              'that both boundary terms of the telescoping sum vanish for every M >= 0')
    return ok


# ------------------------------------------------------- exact q-recurrence
# The identity is an identity of rational functions of q.  Each psi_m is
# written over the denominator (q)_m^2 (q)_{2m}; clearing it from
# sum_i B_i psi_{M-i} leaves a polynomial identity in Z[q], checked exactly
# with dense integer vectors and (normalised) Karatsuba multiplication.

def _dense_add(A, B, sign=1):
    n = max(len(A), len(B))
    R = [0] * n
    for i in range(n):
        R[i] = (A[i] if i < len(A) else 0) + sign * (B[i] if i < len(B) else 0)
    while R and R[-1] == 0:
        R.pop()
    return R


def _dense_shift(A, k):
    return [0] * k + A if A else []


def _dense_mul(A, B):
    """Multiply dense ascending-coefficient polynomials, exactly.

    dup_mul assumes a non-zero constant coefficient; strip the q-adic
    valuation first and shift the product back.
    """
    if not A or not B:
        return []
    va = 0
    while va < len(A) and A[va] == 0:
        va += 1
    vb = 0
    while vb < len(B) and B[vb] == 0:
        vb += 1
    if va == len(A) or vb == len(B):
        return []
    C = dup_mul(A[va:], B[vb:], ZZ)
    return [0] * (va + vb) + C


def _times_binomial(A, k):
    """A*(1 - q^k)."""
    return _dense_add(A, _dense_shift(A, k), -1)


def _q_pochhammers(nmax):
    qp = [None] * (nmax + 1)
    qp[0] = [1]
    for n in range(1, nmax + 1):
        qp[n] = _times_binomial(qp[n - 1], n)
    return qp


def _psi_numerators(Mmax):
    """Numerators of psi_m over (q)_m^2 (q)_{2m}, for m = 0..Mmax."""
    qp = _q_pochhammers(2 * Mmax)
    nums = []
    for m in range(Mmax + 1):
        A = [None] * (m + 1)
        A[m] = [1]
        cur = [1]
        for r in range(m, 0, -1):
            cur = _times_binomial(_times_binomial(cur, 2 * r - 1), 2 * r)
            A[r - 1] = cur
        B = [None] * (m + 1)
        B[0] = [1]
        cur = [1]
        for r in range(1, m + 1):
            cur = _times_binomial(cur, m - r + 1)
            B[r] = cur
        tot = []
        for r in range(m + 1):
            t = _dense_mul(A[r], B[r])
            e = r * (r + 1) // 2 + r * m
            tot = _dense_add(tot, _dense_shift(t, e), (-1) ** r)
        nums.append(_dense_shift(tot, m))
    return nums, qp


def _b_dense(b, j, i):
    p = b.get((j, i))
    if not p:
        return []
    out = [0] * (max(p) + 1)
    for e, c in p.items():
        out[e] += c
    return out


def _initial_failures(J, I, b, Mmax, stop_first=False):
    """M in 0..Mmax for which the q-recurrence fails (exact)."""
    nums, qp = _psi_numerators(Mmax)
    bad = []
    for M in range(Mmax + 1):
        P = [1]
        R = [1]
        S = []
        for i in range(0, min(I, M) + 1):
            if i > 0:
                P = _times_binomial(P, M - i + 1)
                R = _times_binomial(_times_binomial(R, 2 * M - 2 * i + 1),
                                    2 * M - 2 * i + 2)
            C = _dense_mul(_dense_mul(P, P), R)
            Bi = []
            for j in range(J + 1):
                if b.get((j, i)):
                    Bi = _dense_add(Bi, _dense_shift(_b_dense(b, j, i),
                                                     j * (M - i)), 1)
            S = _dense_add(S, _dense_mul(_dense_mul(Bi, nums[M - i]), C), 1)
        if any(S):
            bad.append(M)
            if stop_first:
                break
    return bad


def check_initial(J, I, b, Mmax, check=None):
    """(d) The q-recurrence for M = 0..Mmax, exactly."""
    t = time.time()
    bad = _initial_failures(J, I, b, Mmax)
    ok = not bad
    if check is not None:
        check('2313-initial-exact', ok,
              'recurrence sum_j b_j(q,t) G(q^j t) = 0 at t^M for M = 0..%d, written '
              'as an identity of rational functions of q (common denominator '
              '(q)_M^2 (q)_{2M}, exact integer polynomials); failures: %s (%.1f s)'
              % (Mmax, bad if bad else 'none', time.time() - t),
              'that the order-7 equation holds at the initial M, including the pole set '
              '{2,...,11} that the telescoping certificate leaves open; it does not '
              'replace the certificate for M > %d' % Mmax)
    return ok, bad


def check_initial_control(J, I, b, Mmax, check=None):
    """Control for (d): a perturbed operator must fail at some M <= Mmax."""
    b2 = perturbed_operator(J, I, b)
    key = (0, 0)
    e = min(b[key]) if b.get(key) else 0
    bad = _initial_failures(J, I, b2, Mmax, stop_first=True)
    ok = bool(bad)
    if check is not None:
        check('2313-initial-control', ok,
              'control: add 1 to the coefficient of q^%d in b_{0,0}; the exact recurrence '
              'then fails at M = %s' % (e, bad if bad else 'none (within 0..%d)' % Mmax),
              'that the exact recurrence check of 2313-initial-exact has content; PASS means '
              'the control failed as it must')
    return ok


# ------------------------------------------------------- stored certificate
def _certificate_payload(J, I, b):
    c = certificate(J, I, b)
    return {
        'dataset': 'certificates',
        'kind': 'q-Gosper certificate for the order-7 equation of Sigma(2,3,13)',
        'manifold': {
            'name': 'Sigma(2,3,13)',
            'seifert': [-1, [[2, 1], [3, 1], [13, 2]]],
        },
        'operator': 'operators/sigma2313_order7.json',
        'statement': {
            'M': 'M >= 0',
            'Q': 'q^M',
            'X': 'q^r',
            'psi': 'psi_M = sum_{r=0}^M f(M,r), '
                   'f(M,r) = q^M/(q)_M (-1)^r q^{r(r+1)/2+rM}/((q)_{2r}(q)_{M-r})',
            'Lambda': 'sum_{j,i} b_{j,i}(q) Q^j q^{-ji-i} X^{-i} '
                      'prod_{l<i}(1-Q q^{-l})(1-Q X^{-1} q^{-l})',
            'A': '-qQ(X-Q)',
            'B': '(1-qX^2)(1-q^2X^2)',
            'identity': 'Lambda = A(X) U(qX) - B(X/q) U(X), U = sum_{n=-24}^{-4} u_n X^n',
            'D': 'D_n = prod_{k=-24}^{n}(q^{k+1}Q^2-1)',
            'N': 'N_n = D_n u_n',
            'recurrence': 'N_n = D_{n-1}Lambda_n + q^n Q N_{n-1} '
                          '- (1+q^{-1})(q^nQ^2-1)N_{n-2} '
                          '+ q^{-1}(q^{n-2}Q^2-1)(q^{n-1}Q^2-1)(q^nQ^2-1)N_{n-4}',
        },
        'lo': LO,
        'hi': HI,
        'counts': {str(n): len(c['N'][n]) for n in range(LO, HI + 1)},
        'numerators': [
            {'n': n, 'terms': [[dq, dQ, coef]
                               for (dq, dQ), coef in sorted(c['N'][n].items())]}
            for n in range(LO, HI + 1)
        ],
    }


def write_certificate(J, I, b, path=None):
    """Write the gzip certificate with mtime 0 (deterministic header)."""
    path = path or CERTFILE
    payload = _certificate_payload(J, I, b)
    data = json.dumps(payload, separators=(',', ':'), sort_keys=True).encode()
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode='wb', mtime=0, compresslevel=9) as f:
        f.write(data)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'wb') as f:
        f.write(buf.getvalue())
    return path, len(data), len(buf.getvalue())


def load_certificate(path=None):
    path = path or CERTFILE
    with gzip.open(path, 'rb') as f:
        return json.loads(f.read().decode())


def verify_stored(J, I, b, cert=None, lam=None, check=None):
    """Check the stored numerators N_n directly against the identity."""
    t = time.time()
    if cert is None:
        cert = load_certificate()
    if lam is None:
        lam, _ = build_lambda(J, I, b)
    byn = {n: {} for n in range(LO, 1)}
    for (n, q, Q), v in lam.items():
        byn[n][(q, Q)] = v
    N = {}
    for rec in cert['numerators']:
        n = rec['n']
        N[n] = {(dq, dQ): c for dq, dQ, c in rec['terms']}
    ok = (cert.get('lo') == LO and cert.get('hi') == HI
          and sorted(N) == list(range(LO, HI + 1)))
    # D_{n-1} from the definition
    Dm = {}
    Dprev = {(0, 0): 1}
    for n in range(LO, 1):
        Dm[n] = Dprev
        Dprev = _add2({(dq + n + 1, dQ + 2): v for (dq, dQ), v in Dprev.items()},
                      Dprev, -1)
    bad = []
    for n in range(LO, 1):
        R = _mul2(Dm[n], byn[n])
        if n - 1 in N:
            R = _add2(R, {(q + n, Q + 1): v for (q, Q), v in N[n - 1].items()})
        if n - 2 in N:
            f = _add2({(n, 2): 1}, {(0, 0): 1}, -1)
            h = _add2(f, {(q - 1, Q): v for (q, Q), v in f.items()}, 1)
            R = _add2(R, _mul2(h, N[n - 2]), -1)
        if n - 4 in N:
            g = {(0, 0): 1}
            for k in (n - 2, n - 1, n):
                g = _mul2(g, {(k, 2): 1, (0, 0): -1})
            R = _add2(R, _mul2({(-1, 0): 1}, _mul2(g, N[n - 4])), 1)
        target = N[n] if n in N else {}
        if R != target:
            ok = False
            bad.append(n)
    if check is not None:
        check('2313-cert-stored', ok,
              'stored certificate data/certificates/sigma2313_order7_cert.json.gz: the 21 '
              'numerators N_n (n = -24..-4) satisfy the coefficient identity of '
              'Lambda = A(X)U(qX) - B(X/q)U(X) directly, and the four coefficients at '
              'X^-3..X^0 vanish; %d monomials; checked in %.1f s'
              % (sum(len(v) for v in N.values()), time.time() - t),
              'that the stored witness is complete and correct without re-deriving it; '
              'the operator itself is still read from the data folder')
    return ok, bad


def check_stored_control(J, I, b, lam, check=None):
    """Control for 2313-cert-stored: a perturbed stored numerator must fail."""
    cert = load_certificate()
    c2 = dict(cert)
    c2['numerators'] = [dict(r) for r in cert['numerators']]
    c2['numerators'][0]['terms'] = [list(t) for t in cert['numerators'][0]['terms']]
    c2['numerators'][0]['terms'][0][2] += 1
    ok_bad, _ = verify_stored(J, I, b, cert=c2, lam=lam)
    ok = not ok_bad
    if check is not None:
        check('2313-cert-stored-control', ok,
              'control: add 1 to one coefficient of the stored N_%d; the stored check '
              'then fails as it must' % c2['numerators'][0]['n'],
              'that the stored-certificate check of 2313-cert-stored has content; PASS '
              'means the control failed as it must')
    return ok


# --------------------------------------------------------------- entry points
DOES_NOT = {
    '2313-cert-exact': 'it does not by itself cover the exceptional M = 2..11 '
                       '(that is 2313-initial-exact), and it does not prove the '
                       'order is minimal',
    '2313-cert-control': 'it only shows that one particular perturbation is rejected',
    '2313-cert-modp': 'it is a consistency check of the exact numerators, not an '
                      'independent proof of the identity',
    '2313-cert-endpoints': 'it proves the boundary terms vanish, not the interior '
                           'telescoping identity (that is 2313-cert-exact)',
    '2313-cert-stored': 'it verifies the stored witness, not the operator table '
                        '(the operator is still an input)',
    '2313-cert-stored-control': 'it only shows that one particular perturbation of the stored data is rejected',
    '2313-initial-exact': 'it covers only M = 0..Mmax; the certificate covers the rest',
    '2313-initial-control': 'it only shows that one particular perturbation is rejected',
}


def run_checks(check, quick, gosper_conditions=None):
    """Run every exact check, calling check(tag, ok, msg, proves)."""
    J, I, b = load_operator()
    lam, _ = build_lambda(J, I, b)
    ok_cert, c = check_certificate(J, I, b, lam, check)
    check_control(J, I, b, check)
    check_modp(J, I, b, lam, c['N'], c['D'], check,
               gosper_conditions=gosper_conditions)
    check_endpoints(check)
    try:
        verify_stored(J, I, b, lam=lam, check=check)
        check_stored_control(J, I, b, lam, check)
    except (IOError, OSError):
        check('2313-cert-stored', False,
              'stored certificate data/certificates/sigma2313_order7_cert.json.gz is missing',
              'nothing; regenerate it with --write-cert')
    Mmax = 15 if quick else 40
    check_initial(J, I, b, Mmax, check)
    return check_initial_control(J, I, b, min(Mmax, 15), check)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    quick = '--quick' in argv or '--full' not in argv
    if '--write-cert' in argv:
        J, I, b = load_operator()
        path, raw, gz = write_certificate(J, I, b)
        print('wrote %s (%d bytes raw, %d bytes gzip, mtime 0)' % (path, raw, gz))
        return 0
    results = []

    def check(tag, ok, msg, proves):
        print('%-6s %-22s %s' % ('PASS' if ok else 'FAIL', tag, msg))
        print('       proves: %s' % proves)
        print('       does not prove: %s' % DOES_NOT.get(tag, ''))
        results.append(ok)

    t = time.time()
    run_checks(check, quick)
    print('SUMMARY: %s (%s, %.1f s)' % ('ALL PASS' if all(results) else 'FAIL',
                                        'quick' if quick else 'full',
                                        time.time() - t))
    return 0 if all(results) else 1


if __name__ == '__main__':
    sys.exit(main())
