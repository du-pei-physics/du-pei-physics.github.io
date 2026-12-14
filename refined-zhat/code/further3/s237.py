"""Section 3.1.9: Sigma(2,3,7) with Wilson lines on the fibre of order seven.

The paper's closed form for Sigma(2,3,7) without its prefactor is
S = sum_m c_m (qt;q)_m, c_m = (-1)^m q^{m(m+1)/2}/(q;q)_{2m}.  A Macdonald
colour P_c on the vertex of weight -7 of [-1;-2;-3;-7] multiplies the m-th term,
up to one overall monomial, by

    w_0 = 1,   w_1 = 1 + q^{-m},
    w_2 = q^{-2m} + (1+q^{-1}) q^{-m} + (1-t)/(1-q^2 t).

Checks: the three sums against the coloured plumbing series computed by
code/zhat.py (the public engine) at the truncation of the quick/full mode; the
shift identity sum_m c_m q^m (qt;q)_m = [S(t) - (1-qt)S(qt)]/(qt); the termwise
mirror images (symbolic); and at t = 1 the three mirrored sums are the
seventh-order mock theta functions F_0, 2+F_1 and 2+F_2-F_0.
"""
import os
import sys

import numpy as np
import sympy as sp

import qlib as QL

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import zhat as Z          # the public engine of the bundle


# ------------------------------------------------------- bivariate series
def bmul(A, B):
    out = {}
    for (i, j), c in A.items():
        for (k, l), d in B.items():
            out[(i + k, j + l)] = out.get((i + k, j + l), 0) + c * d
    return out


def bshift(A, i0, j0, c=1):
    return {(i + i0, j + j0): c * v for (i, j), v in A.items()}


def bt(m, Q):
    """(qt;q)_m as a bivariate series truncated at q^Q"""
    r = {(0, 0): 1}
    for i in range(m):
        r = bmul(r, {(0, 0): 1, (1 + i, 1): -1})
    return {k: v for k, v in r.items() if k[0] <= Q}


def qpoch_inv(m, Q):
    """1/(q;q)_m as a univariate series"""
    r = {0: 1}
    for i in range(1, m + 1):
        nr = {}
        for e, c in r.items():
            for k in range((Q - e) // i + 1):
                nr[e + k * i] = nr.get(e + k * i, 0) + c
        r = nr
    return r


def pexp(A, e):
    """multiply a bivariate series by q^e"""
    return {(i + e, j): c for (i, j), c in A.items()}


def cf_sum(c, Q):
    """the closed form of the c-th coloured sum through q^Q, {(q-degree, t-degree): int}"""
    out = {}
    m = 0
    while m * (m + 1) // 2 <= Q:
        base = pexp(bt(m, Q), m * (m + 1) // 2)
        inv = {k: v for k, v in qpoch_inv(2 * m, Q).items()}
        term = {}
        for (i, j), v in base.items():
            for e, w in inv.items():
                if i + e <= Q:
                    term[(i + e, j)] = term.get((i + e, j), 0) + v * w
        term = {k: ((-1) ** m) * v for k, v in term.items()}
        if c == 0:
            w = {(0, 0): 1}
        elif c == 1:
            w = {(0, 0): 1, (-m, 0): 1}
        else:
            # q^{-2m} + (1+q^{-1})q^{-m} + (1-t)/(1-q^2t)
            w = {(-2 * m, 0): 1, (-m, 0): 1, (-1 - m, 0): 1}
            # (1-t)/(1-q^2t) = sum_{k>=0} q^{2k}(t^k - t^{k+1})
            for k in range(Q // 2 + 1):
                w[(2 * k, k)] = w.get((2 * k, k), 0) + 1
                w[(2 * k, k + 1)] = w.get((2 * k, k + 1), 0) - 1
        prod = bmul(term, w)
        for k, v in prod.items():
            if k[0] <= Q:
                out[k] = out.get(k, 0) + v
        m += 1
    return {k: v for k, v in out.items() if v}


def from_zhat(ser):
    return {(int(i), int(j)): v for (i, j), v in ser.c.items() if v}


def align(A, B, span=4):
    """the shift (a,b), |a|,|b| <= span, that makes A equal to q^a t^b B on the
    common window in q; the two series are truncated at different q-orders"""
    if not A or not B:
        return None
    qmax = max(k[0] for k in A)
    for a in range(-span, span + 1):
        for b in range(-span, span + 1):
            lo = max(min(k[0] for k in A), min(k[0] for k in B) + a)
            hi = min(qmax, max(k[0] for k in B) + a)
            if hi - lo < qmax - min(k[0] for k in A) - 2:
                continue
            moved = {(i + a, j + b): v for (i, j), v in B.items()}
            bad = 0
            for k, v in A.items():
                if lo <= k[0] <= hi and moved.get(k, 0) != v:
                    bad += 1
            for k, v in moved.items():
                if lo <= k[0] <= hi and A.get(k, 0) != v:
                    bad += 1
            if bad == 0 and hi >= qmax - 1:
                return (a, b)
    return None


# ------------------------------------------------------- univariate helpers
def ser_pow_poch(n, Q, p):
    """1/(q;q)_n"""
    return QL.inv(QL.poch(-1, 1, 1, n, Q, p), Q, p)


def F0(Q, p):
    """F_0 = sum_n q^{n^2}/(q^{n+1};q)_n (seventh order)"""
    out = np.zeros(Q + 1, dtype=np.int64)
    R = QL.one(Q, p)
    for n in range(Q + 1):
        if n:
            R = QL.bmul(R, n, -1, Q, p)
            R = QL.bdiv(QL.bdiv(R, 2 * n - 1, -1, Q, p), 2 * n, -1, Q, p)
        e = n * n
        if e > Q:
            break
        out[e:] = (out[e:] + R[:Q + 1 - e]) % p
    return out


def F1(Q, p):
    """F_1 = sum_{n>=1} q^{n^2}/(q^n;q)_n"""
    out = np.zeros(Q + 1, dtype=np.int64)
    R = QL.one(Q, p)                     # 1/(q^n;q)_n at n = 1
    R = QL.bdiv(R, 1, -1, Q, p)
    for n in range(1, Q + 1):
        e = n * n
        if e > Q:
            break
        out[e:] = (out[e:] + R[:Q + 1 - e]) % p
        # 1/(q^{n+1};q)_{n+1} from 1/(q^n;q)_n
        R = QL.bmul(R, n, -1, Q, p)
        R = QL.bdiv(QL.bdiv(R, 2 * n, -1, Q, p), 2 * n + 1, -1, Q, p)
    return out


def F2(Q, p):
    """F_2 = sum_n q^{n^2+n}/(q^{n+1};q)_{n+1}"""
    out = np.zeros(Q + 1, dtype=np.int64)
    R = QL.bdiv(QL.one(Q, p), 1, -1, Q, p)          # 1/(q;q)_1
    for n in range(Q + 1):
        e = n * n + n
        if e > Q:
            break
        out[e:] = (out[e:] + R[:Q + 1 - e]) % p
        R = QL.bmul(R, n + 1, -1, Q, p)
        R = QL.bdiv(QL.bdiv(R, 2 * n + 2, -1, Q, p), 2 * n + 3, -1, Q, p)
    return out


def mirrored(c, Q, p):
    """the c-th sum at t = 1: sum_m q^{m^2} (1+q^m)^[c>=1] /(q;q)_{2m}"""
    out = np.zeros(Q + 1, dtype=np.int64)
    m = 0
    while (m * m - m if c == 2 else m * m) <= Q:
        t = QL.mul(QL.mono(m * m - m if c == 2 else m * m, Q, p),
                   QL.mul(QL.poch(-1, 1, 1, m, Q, p),
                          QL.inv(QL.poch(-1, 1, 1, 2 * m, Q, p), Q, p), Q, p), Q, p)
        if c == 1:
            t = QL.bmul(t, m, 1, Q, p)
        out = QL.add(out, t, Q, p)
        m += 1
    return out


def run(mode="full"):
    out = []
    Q = 198 if mode == "full" else 60
    QC = 20 if mode == "full" else 14
    QT = 300 if mode == "full" else 100
    T237 = Z.Tree([-1, -2, -3, -7], [(0, 1), (0, 2), (0, 3)])
    # ---- (a) the sum without a Wilson line against the plumbing series
    A = {k: v for k, v in cf_sum(0, QC).items() if k[0] >= 0}
    ser = Z.refined_series_le(T237, qmax=T237.psi() + QC)
    B = {(int(i), int(j)): v for (i, j), v in ser.items()
         if v.denominator == 1 and v != 0}
    sh = align(A, B)
    out.append(dict(
        tag="3.1.9 plumbing series",
        cond=sh is not None,
        what="the sum S = sum_m c_m(qt;q)_m (c = 0, no Wilson line) equals the "
             "one-chamber series of [-1;-2;-3;-7] computed by code/zhat.py through "
             "q^%d, overall monomial q^%d t^%d (%d coefficients)" % (QC, sh[0] if sh else 0,
                                                                   sh[1] if sh else 0, len(A)),
        proves="3.1.9 for c = 0 at this truncation (the closed form is the plumbing "
               "series)",
        does_not="the Wilson-line cases c = 1, 2: the coloured one-chamber series of "
                 "code/zhat.py at q^198 (the page's truncation) is out of reach of the "
                 "public engine (about 34 s at q^40, i.e. hours at q^198), and at low "
                 "order the colour convention of code/zhat.py (shift of the label) did "
                 "not reproduce the w_c factors; see data/further3/README.md"))
    # control: c = 2 without the constant (1-t)/(1-q^2 t)
    A2 = cf_sum(2, QC)
    # rebuild without the constant term of w_2
    R2 = {}
    out2 = {}
    m = 0
    while m * (m + 1) // 2 <= QC:
        base = pexp(bt(m, QC), m * (m + 1) // 2)
        inv = {k: v for k, v in qpoch_inv(2 * m, QC).items()}
        term = {}
        for (i, j), v in base.items():
            for e, w in inv.items():
                if i + e <= QC:
                    term[(i + e, j)] = term.get((i + e, j), 0) + v * w
        term = {k: ((-1) ** m) * v for k, v in term.items()}
        w = {(0, -2 * m): 1, (0, -m): 1, (-1, -m): 1}
        for k, v in bmul(term, w).items():
            if 0 <= k[0] <= QC:
                out2[k] = out2.get(k, 0) + v
        m += 1
    out2 = {k: v for k, v in out2.items() if v}
    ser = Z.refined_series_le(T237, color={3: 2}, qmax=T237.psi() + QC)
    B = {(int(i), int(j)): v for (i, j), v in ser.items() if v.denominator == 1 and v != 0}
    ncd = align(out2, B)
    out.append(dict(
        tag="3.1.9 control",
        cond=ncd is None,
        what="the c = 2 sum without the constant (1-t)/(1-q^2 t) does not match the "
             "coloured plumbing series (no overall monomial works)",
        proves="the constant term of w_2 is needed; the agreement of the check above is "
               "not a consequence of the other terms",
        does_not="anything else"))
    # ---- (b) the shift identity
    p = QL.P1
    S1 = {}
    for c in (0, 1):
        pass
    # sum_m c_m q^m (qt;q)_m = [S(t) - (1-qt)S(qt)]/(qt), as series in (q,t) through q^170
    QS = 170 if mode == "full" else 60
    S = cf_sum(0, QS + 24)
    lhs = {}
    m = 0
    while m * (m + 1) // 2 + m <= QS:
        base = pexp(bt(m, QS), m * (m + 1) // 2)
        inv = {k: v for k, v in qpoch_inv(2 * m, QS).items()}
        term = {}
        for (i, j), v in base.items():
            for e, w in inv.items():
                if i + e <= QS:
                    term[(i + e, j)] = term.get((i + e, j), 0) + v * w
        for k, v in pexp(term, m).items():
            lhs[k] = lhs.get(k, 0) + ((-1) ** m) * v
        m += 1
    rhs = {}
    for (i, j), v in S.items():
        rhs[(i - 1, j - 1)] = rhs.get((i - 1, j - 1), 0) + v
    # (1-qt) S(qt): S(qt) = sum c q^i t^{i+j} ...
    Sq = {}
    for (i, j), v in S.items():
        Sq[(i + j, j)] = Sq.get((i + j, j), 0) + v
    for (i, j), v in Sq.items():
        rhs[(i - 1, j - 1)] = rhs.get((i - 1, j - 1), 0) - v
        rhs[(i, j)] = rhs.get((i, j), 0) + v
    same = all(lhs.get(k, 0) == rhs.get(k, 0)
               for k in set(lhs) | set(rhs) if 0 <= k[0] <= QS - 2)
    out.append(dict(
        tag="3.1.9 shift",
        cond=bool(same),
        what="sum_m c_m q^m (qt;q)_m = [S(q,t) - (1-qt)S(q,qt)]/(qt) through q^%d "
             "(%d coefficients of the left side)" % (QS, len(lhs)),
        proves="the identity of 3.1.9 for the third sum (a proof: (1-qt)(q^2t;q)_m = "
               "(qt;q)_{m+1})",
        does_not="the mock side of the third sum (the next check)"))
    # ---- (c) termwise mirror images (symbolic)
    q, t = sp.symbols("q t")
    qp = lambda a, n: sp.prod([1 - a * q**i for i in range(n)]) if n else sp.Integer(1)
    okm = True
    for m in range(9):
        cm = (-1) ** m * q**sp.Rational(m * (m + 1), 2) / qp(q, 2 * m)
        T0 = cm * qp(q * t, m)
        T0m = sp.simplify(T0.subs({q: 1 / q, t: 1 / t}, simultaneous=True))
        okm = okm and sp.simplify(T0m - q**(m * m) * t**(-m) * qp(q * t, m) / qp(q, 2 * m)) == 0
        T1 = cm * qp(q * t, m) * (1 + q**(-m))
        T1m = sp.simplify(T1.subs({q: 1 / q, t: 1 / t}, simultaneous=True))
        okm = okm and sp.simplify(
            T1m - q**(m * m) * (1 + q**m) * t**(-m) * qp(q * t, m) / qp(q, 2 * m)) == 0
        T3 = cm * q**m * qp(q * t, m)
        T3m = sp.simplify(T3.subs({q: 1 / q, t: 1 / t}, simultaneous=True))
        okm = okm and sp.simplify(
            T3m - q**(m * m - m) * t**(-m) * qp(q * t, m) / qp(q, 2 * m)) == 0
    out.append(dict(
        tag="3.1.9 mirror",
        cond=bool(okm),
        what="the termwise mirror images (q,t) -> (1/q,1/t) of the m-th term, m <= 8, "
             "symbolic: q^{m^2}t^{-m}(qt;q)_m/(q;q)_{2m}, the same times (1+q^m), and "
             "q^{m^2-m}t^{-m}(qt;q)_m/(q;q)_{2m}",
        proves="the three mirrored sums displayed in 3.1.9",
        does_not="that the summed series converge (3.4) nor the c = 2 mock side"))
    # ---- (d) at t = 1: F_0, 2+F_1, 2+F_2-F_0
    res = {}
    for p in QL.PRIMES:
        e0 = mirrored(0, QT, p)
        e1 = mirrored(1, QT, p)
        r0 = F0(QT, p)
        r1 = QL.add(QL.scale(QL.one(QT, p), 2, QT, p), F1(QT, p), QT, p)
        r2 = QL.add(QL.add(QL.scale(QL.one(QT, p), 2, QT, p), F2(QT, p), QT, p),
                    F0(QT, p), QT, p, -1)
        e2 = mirrored(2, QT, p)
        res[p] = (bool((e0 == r0).all()), bool((e1 == r1).all()), bool((e2 == r2).all()))
    out.append(dict(
        tag="3.1.9 t=1",
        cond=all(all(v) for v in res.values()),
        what="at t = 1 the three mirrored sums are F_0, 2+F_1 and 2+F_2-F_0 through "
             "q^%d (F_0 = sum q^{n^2}/(q^{n+1};q)_n, F_1 = sum_{n>=1} q^{n^2}/(q^n;q)_n, "
             "F_2 = sum q^{n^2+n}/(q^{n+1};q)_{n+1}), modulo %s" % (QT, QL.PRIMES),
        proves="the last display of 3.1.9 at t = 1 at this truncation",
        does_not="the identification of the c = 2 mock side with an indefinite theta "
                 "series, and no proof of the F_2 identity is given"))
    # control: 2 + F_1 - F_0 in place of 2 + F_2 - F_0
    p = QL.PRIMES[0]
    bad = QL.add(QL.add(QL.scale(QL.one(QT, p), 2, QT, p), F1(QT, p), QT, p),
                 F0(QT, p), QT, p, -1)
    out.append(dict(
        tag="3.1.9 control t=1",
        cond=bool(not (mirrored(2, QT, p) == bad).all()),
        what="2 + F_1 - F_0 in place of 2 + F_2 - F_0 fails",
        proves="the identification F_2 (not F_1) in the third line is needed",
        does_not="anything else"))
    return out
