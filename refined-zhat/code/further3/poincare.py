"""Section 3.1 (the Poincare sphere in a basis of three modules): the q-series
identities of further 3.1.1, 3.1.3, 3.1.5, 3.1.6, 3.1.7 and 3.1.8.

Everything here is about the one-line sum of the paper ((eq:S235), the case
k = 1 of Conjecture conj:minus)

    ONE(q,t) = sum_{n>=0} (-1)^n q^{n(3n-1)/2} t^{-n} (qt;q)_n/(q;q)_{2n}
             = sum_{n>=0} q^{2n^2} (u q^{-n};q)_n/(q;q)_{2n},   u = 1/t,

the second form being 3.1.1.  The comparison of ONE with the one-chamber
series of the E8 plumbing (3.1.2) and the coloured series of Sigma(2,3,7)
(3.1.9) are in e8ind.py and s237.py.

Truncations: the ones printed in further 3.1 (u^14 and q^400 in 3.1.3, q^200 in
3.1.5, n <= 30 in 3.1.6, q^400 in 3.1.7, q^300 and n <= 7 in 3.1.8); the
quick mode uses smaller ones.  Identity checks of q-series run modulo two
primes (see qlib); the symbolic ones (mirror images) are exact.
"""
import numpy as np
import sympy as sp

import qlib as QL


# --------------------------------------------------------------- 3.1.1
def two_forms(nmax):
    """the n-th term of the two forms of the sum agree, symbolically"""
    q, t, u = sp.symbols('q t u')
    qp = lambda a, n: sp.prod([1 - a * q**i for i in range(n)])
    for n in range(nmax + 1):
        a = (-1)**n * q**sp.Rational(n * (3 * n - 1), 2) * t**(-n) * qp(q * t, n)
        b = q**(2 * n * n) * qp(u * q**(-n), n)
        if sp.simplify(sp.expand(a - b.subs(u, 1 / t))) != 0:
            return False, "n = %d" % n
    return True, "n <= %d" % nmax


# --------------------------------------------------------------- ONE in u
def one_u(Q, p, shift=None, extra=None):
    """ONE = sum u^k * (q-series), k = 0,1,2,...  (q-exponents >= 0, order Q)

    shift(n) replaces the exponent 2n^2 of the n-th term (the negative control
    of 3.1.2 uses shift(n) = 2n^2 + n); extra(n) multiplies the n-th term by a
    series in q (the Wilson line of 3.1.8)."""
    shift = shift or (lambda n: 2 * n * n)
    out = {}
    n = 0
    while (3 * n * n - n) // 2 <= Q:
        # (u q^{-n};q)_n = prod_{i=1..n} (1 - u q^{-i}), as a dict in u
        # (exponents are kept as integers: they are all >= 0 after shift(n))
        P = {0: {0: 1}}
        for i in range(1, n + 1):
            NP = {}
            for k, d in P.items():
                for e, c in d.items():
                    NP.setdefault(k, {})
                    NP[k][e] = NP[k].get(e, 0) + c
                    NP.setdefault(k + 1, {})
                    NP[k + 1][e - i] = NP[k + 1].get(e - i, 0) - c
            P = NP
        ext = extra(n) if extra else {0: 1}
        den = QL.inv(QL.poch(-1, 1, 1, 2 * n, Q, p), Q, p)
        for k, d in P.items():
            lst = out.setdefault(k, np.zeros(Q + 1, dtype=np.int64))
            for e, c in d.items():
                for e2, c2 in ext.items():
                    base = shift(n) + e + e2
                    if base < 0 or base > Q:
                        continue
                    r = (c * c2) % p
                    lst[base:] = (lst[base:] + r * den[:Q + 1 - base]) % p
        n += 1
    return out


def one_q1(Q, p):
    """ONE(q,1) = sum_n (-1)^n q^{n(3n-1)/2}/(q^{n+1};q)_n, through q^Q"""
    out = np.zeros(Q + 1, dtype=np.int64)
    R = QL.one(Q, p)                      # 1/(q^{n+1};q)_n
    n = 0
    while n * (3 * n - 1) // 2 <= Q:
        if n:
            R = QL.bmul(R, n, -1, Q, p)                       # * (1 - q^n)
            R = QL.bdiv(QL.bdiv(R, 2 * n - 1, -1, Q, p), 2 * n, -1, Q, p)
        e = n * (3 * n - 1) // 2
        c = 1 if n % 2 == 0 else -1
        if e <= Q:
            out[e:] = (out[e:] + c * R[:Q + 1 - e]) % p
        n += 1
    return out


def false_theta(Q, p):
    """A(q) = sum_{n>=1} chi_60(n) q^{(n^2-1)/120}"""
    out = np.zeros(Q + 1, dtype=np.int64)
    m = 1
    while (m * m - 1) // 120 <= Q:
        r = m % 60
        e = (m * m - 1) // 120
        if r in (1, 11, 19, 29):
            out[e:] = (out[e:] + QL.mono(0, Q - e, p)) % p
        elif r in (31, 41, 49, 59):
            out[e:] = (out[e:] - QL.mono(0, Q - e, p)) % p
        m += 1
    return out


# --------------------------------------------------------------- 3.1.3
def mel(QX, NU, p):
    """(u;q)_inf ONE = sum_N u^N Frak_N/(q;q)_N through u^NU, q^(QX/2),
    in the form of 3.1.3 and in the diagonal (Ising x Melzer) form"""
    QQ = QX // 2
    to_x = lambda lst: np.array([lst[i // 2] if i % 2 == 0 else 0 for i in range(QX + 1)], dtype=np.int64)
    oneQ = one_u(QQ, p)
    uq = {}
    for k in range(NU + 1):
        uq[k] = QL.mul(QL.mono(k * (k - 1) // 2, QQ, p, (-1)**k),
                       QL.inv(QL.poch(-1, 1, 1, k, QQ, p), QQ, p), QQ, p)
    lhs = {}
    for N in range(NU + 1):
        acc = np.zeros(QQ + 1, dtype=np.int64)
        for k in range(N + 1):
            if N - k in oneQ:
                acc = QL.add(acc, QL.mul(uq[k], oneQ[N - k], QQ, p), QQ, p)
        lhs[N] = acc
    chi = QL.poch_inf(1, 1, 2, QX, p)          # (-x;q)_inf
    chim = QL.poch_inf(-1, 1, 2, QX, p)        # (x;q)_inf
    chi2 = QL.poch_inf(1, 2, 2, QX, p)         # (-q;q)_inf
    chi0 = np.array([chi[i] if i % 2 == 0 else 0 for i in range(QX + 1)], dtype=np.int64)
    xchi1 = np.array([chi[i] if i % 2 else 0 for i in range(QX + 1)], dtype=np.int64)
    ok = True
    okD = True
    for N in range(NU + 1):
        qN = QL.inv(to_x(QL.poch(-1, 1, 1, N, QQ, p)), QX, p)
        if N % 2 == 0:
            j = N // 2
            a = QL.mul(chi, QL.poch(1, 1, 2, j, QX, p), QX, p)
            b = QL.mul(chim, QL.poch(-1, 1, 2, j, QX, p), QX, p)
            fr = (a + (-1)**j * b) % p
            fr = QL.mul(QL.mono(j * (3 * j - 2), QX, p), QL.scale(fr, pow(2, p - 2, p), QX, p), QX, p)
            fp = QL.poch(1, 1, 2, j, QX, p)
            F11 = np.array([fp[i] if i % 2 == 0 else 0 for i in range(QX + 1)], dtype=np.int64)
            xF21 = np.array([fp[i] if i % 2 else 0 for i in range(QX + 1)], dtype=np.int64)
            if j % 2 == 0:
                diag = QL.add(QL.mul(chi0, F11, QX, p), QL.mul(xchi1, xF21, QX, p), QX, p)
            else:
                diag = QL.add(QL.mul(chi0, xF21, QX, p), QL.mul(xchi1, F11, QX, p), QX, p)
            okD = okD and (QL.mul(QL.mono(j * (3 * j - 2), QX, p), diag, QX, p) == fr).all()
        else:
            j = (N - 1) // 2
            fr = QL.mul(chi2, QL.poch(1, 2, 2, j, QX, p), QX, p)
            fr = QL.mul(QL.mono(j * (3 * j + 1), QX, p, -1), fr, QX, p)
        rhs = QL.mul(fr, qN, QX, p)
        ok = ok and (rhs == to_x(lhs[N])).all()
    return ok, okD


# --------------------------------------------------------------- 3.1.5
def slater(QS, p):
    """the values of the three modules at u = 1: Slater 62 and 95"""
    ms = np.zeros(QS + 1, dtype=np.int64)
    j = 0
    while j * (3 * j + 1) <= QS:
        t = QL.mul(QL.mono(j * (3 * j + 1), QS, p, -1), QL.poch(1, 2, 2, j, QS, p), QS, p)
        t = QL.mul(t, QL.inv(QL.poch(-1, 2, 2, 2 * j + 1, QS, p), QS, p), QS, p)
        ms = QL.add(ms, t, QS, p)
        j += 1
    prod62 = QL.mul(QL.mul(QL.poch_inf(-1, 8, 20, QS, p), QL.poch_inf(-1, 12, 20, QS, p), QS, p),
                    QL.poch_inf(-1, 20, 20, QS, p), QS, p)
    rhs62 = QL.scale(QL.mul(prod62, QL.poch_inv_inf(-1, 2, 2, QS, p), QS, p), -1, QS, p)
    mp = np.zeros(QS + 1, dtype=np.int64)
    j = 0
    while j * (3 * j - 2) <= QS:
        t = QL.mul(QL.mono(j * (3 * j - 2), QS, p), QL.poch(1, 1, 2, j, QS, p), QS, p)
        t = QL.mul(t, QL.inv(QL.poch(-1, 2, 2, 2 * j, QS, p), QS, p), QS, p)
        mp = QL.add(mp, t, QS, p)
        j += 1
    p95 = QL.one(QS, p)
    for e, st in ((3, 10), (7, 10), (10, 10), (4, 20), (16, 20)):
        p95 = QL.mul(p95, QL.poch_inf(-1, e, st, QS, p), QS, p)
    p95 = QL.mul(p95, QL.poch_inf(1, 1, 2, QS, p), QS, p)
    p95 = QL.mul(p95, QL.poch_inv_inf(-1, 2, 2, QS, p), QS, p)
    return bool((ms == rhs62).all()), bool((mp == p95).all())


# --------------------------------------------------------------- 3.1.6
def _pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, v in enumerate(a):
        if v:
            for j, w in enumerate(b):
                if w:
                    r[i + j] += v * w
    return r


def _padd(a, b, c=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + c * (b[i] if i < len(b) else 0) for i in range(n)]


def _ppoch(c, e, step, n):
    r = [1]
    for i in range(n):
        r = _pmul(r, _padd([1], [0] * (e + i * step) + [c]))
    return r


_QB = {}


def _qbinx(n, k):
    if k < 0 or k > n:
        return [0]
    if k == 0 or k == n:
        return [1]
    if (n, k) not in _QB:
        _QB[(n, k)] = _padd(_qbinx(n - 1, k - 1), _pmul([0] * (2 * k) + [1], _qbinx(n - 1, k)))
    return _QB[(n, k)]


def _Np(n, s):
    if s in (1, -1):
        return _pmul([0] * (2 * n) + [1], _ppoch(s, 1, 2, n // 2)) if n % 2 == 0 else [0]
    return _pmul([0] * (2 * n) + [1], _ppoch(1, 2, 2, (n - 1) // 2)) if n % 2 == 1 else [0]


def _Nv(n, s):
    if s in (1, -1):
        if n % 2:
            return [0]
        j = n // 2
        return _pmul([0] * (j * (3 * j - 2)) + [s ** j], _ppoch(s, 1, 2, j))
    if n % 2 == 0:
        return [0]
    j = (n - 1) // 2
    return _pmul([0] * (j * (3 * j + 1)) + [-1], _ppoch(1, 2, 2, j))


def pair(nmax, sign=1):
    """the gluing identity of 3.1.6 as exact polynomials in x; returns the list
    of n >= 1 for which the identity fails (sign = -1 is the control)"""
    bad = []
    for n in range(nmax + 1):
        tot = [0]
        for a in range(n + 1):
            b = n - a
            bn = _qbinx(n, a)
            core = _padd(_pmul(_Np(a, 1), _Nv(b, 1)), _pmul(_Np(a, -1), _Nv(b, -1)))
            ram = _pmul([2 * sign], _pmul(_Np(a, 0), _Nv(b, 0)))
            tot = _padd(tot, _pmul(bn, _padd(core, ram)))
        while len(tot) > 1 and tot[-1] == 0:
            tot.pop()
        if tot != ([2] if n == 0 else [0]):
            bad.append(n)
    return bad


# --------------------------------------------------------------- chi_0
def chi0_series(Q, p, shift=0):
    """chi_0 = sum_n q^n/(q^{n+1};q)_n  (shift = 1 gives chi_1 =
    sum_n q^n/(q^{n+1};q)_{n+1})"""
    out = np.zeros(Q + 1, dtype=np.int64)
    R = QL.one(Q, p)                      # 1/(q^{n+1};q)_n at n = 0
    for n in range(Q + 1):
        Rn = R if not shift else QL.bdiv(R, 2 * n + 1, -1, Q, p)
        if n <= Q:
            out[n:] = (out[n:] + Rn[:Q + 1 - n]) % p
        # R_n -> R_{n+1}: *(1-q^{n+1})/((1-q^{2n+1})(1-q^{2n+2}))
        R = QL.bmul(R, n + 1, -1, Q, p)
        R = QL.bdiv(QL.bdiv(R, 2 * n + 1, -1, Q, p), 2 * n + 2, -1, Q, p)
    return out


# --------------------------------------------------------------- 3.1.7
def mir(nmax, QM, p):
    """the termwise mirror image of the n-th term; at t = 1 the n-th term is
    q^n/(q^{n+1};q)_n, summing to chi_0"""
    q, t = sp.symbols('q t')
    qp = lambda a, n: sp.prod([1 - a * q**i for i in range(n)])
    ok = True
    for n in range(nmax + 1):
        T = (-1)**n * q**sp.Rational(n * (3 * n - 1), 2) * t**(-n) * qp(q * t, n) / qp(q, 2 * n)
        Tm = T.subs({q: 1 / q, t: 1 / t}, simultaneous=True)
        ok = ok and sp.simplify(Tm - q**n * qp(q * t, n) / qp(q, 2 * n)) == 0
    return ok, chi0_series(QM, p)


def sect(QX2, p):
    """3.1.7 (i), (ii), Watson's relation, the two proof steps and 2B(q,1)"""
    QQ = QX2 // 2
    to_x = lambda lst: np.array([lst[i // 2] if i % 2 == 0 else 0 for i in range(QX2 + 1)], dtype=np.int64)
    qinf = QL.poch_inf(-1, 1, 1, QQ, p)
    # F_0 = sum_n q^{2n^2}/(q;q^2)_n
    F0 = np.zeros(QQ + 1, dtype=np.int64)
    n = 0
    while 2 * n * n <= QQ:
        F0 = QL.add(F0, QL.mul(QL.mono(2 * n * n, QQ, p),
                               QL.inv(QL.poch(-1, 1, 2, n, QQ, p), QQ, p), QQ, p), QQ, p)
        n += 1
    # phi_0(-q) = sum_n (-1)^n q^{n^2}(q;q^2)_n
    phi = np.zeros(QQ + 1, dtype=np.int64)
    n = 0
    while n * n <= QQ:
        phi = QL.add(phi, QL.mul(QL.mono(n * n, QQ, p, (-1)**n), QL.poch(-1, 1, 2, n, QQ, p), QQ, p), QQ, p)
        n += 1
    # (i)
    rhs1 = np.zeros(QX2 + 1, dtype=np.int64)
    A = QL.one(QQ, p)
    U = QL.poch_inv_inf(1, 1, 2, QX2, p)
    V = QL.poch_inv_inf(-1, 1, 2, QX2, p)
    j = 0
    while 4 * j <= QX2:
        if j:
            A = QL.bdiv(QL.bdiv(A, 2 * j - 1, -1, QQ, p), 2 * j, -1, QQ, p)
            U = QL.bmul(U, 2 * j - 1, 1, QX2, p)
            V = QL.bmul(V, 2 * j - 1, -1, QX2, p)
        S = QL.add(U, V, QX2, p)
        term = QL.mul(QL.mul(QL.mono(4 * j, QX2, p), to_x(A), QX2, p), S, QX2, p)
        rhs1 = QL.add(rhs1, term, QX2, p)
        j += 1
    rhs1 = QL.mul(rhs1, to_x(qinf), QX2, p)
    rhs1 = QL.scale(rhs1, pow(2, p - 2, p), QX2, p)
    ok1 = bool((rhs1 == to_x(F0)).all())
    # control: 1/(q;q)_{2j+1}
    nul = np.zeros(QX2 + 1, dtype=np.int64)
    A = QL.one(QQ, p)
    U = QL.poch_inv_inf(1, 1, 2, QX2, p)
    V = QL.poch_inv_inf(-1, 1, 2, QX2, p)
    j = 0
    while 4 * j <= QX2:
        if j:
            A = QL.bdiv(A, 2 * j, -1, QQ, p)
            U = QL.bmul(U, 2 * j - 1, 1, QX2, p)
            V = QL.bmul(V, 2 * j - 1, -1, QX2, p)
        S = QL.add(U, V, QX2, p)
        nul = QL.add(nul, QL.mul(QL.mul(QL.mono(4 * j, QX2, p), to_x(A), QX2, p), S, QX2, p), QX2, p)
        j += 1
    nul = QL.mul(nul, to_x(qinf), QX2, p)
    ok1nc = bool(not (QL.scale(nul, pow(2, p - 2, p), QX2, p) == to_x(F0)).all())
    # (ii)
    rhs2 = np.zeros(QQ + 1, dtype=np.int64)
    A = QL.bdiv(QL.one(QQ, p), 1, -1, QQ, p)      # 1/(q;q)_1
    S = QL.poch_inv_inf(1, 1, 1, QQ, p)       # 1/(-q^{j+1};q)_inf at j = 0
    j = 0
    while 2 * j + 1 <= QQ:
        if j:
            A = QL.bdiv(QL.bdiv(A, 2 * j, -1, QQ, p), 2 * j + 1, -1, QQ, p)
            S = QL.bmul(S, j, 1, QQ, p)
        term = QL.mul(QL.mono(2 * j + 1, QQ, p), QL.mul(A, S, QQ, p), QQ, p)
        rhs2 = QL.add(rhs2, term, QQ, p)
        j += 1
    rhs2 = QL.mul(rhs2, qinf, QQ, p)
    ok2 = bool((rhs2 == QL.add(QL.one(QQ, p), phi, QQ, p, -1)).all())
    # (W) Watson's relation and 2B(q,1) = 1 + chi_0
    chi0 = chi0_series(QQ, p)
    okW = bool((chi0 == QL.add(QL.scale(F0, 2, QQ, p), phi, QQ, p, -1)).all())
    okB = bool((QL.add(QL.scale(F0, 2, QQ, p), QL.add(QL.one(QQ, p), phi, QQ, p, -1), QQ, p)
                == QL.add(QL.one(QQ, p), chi0, QQ, p)).all())
    # proof steps
    stepA = np.zeros(QQ + 1, dtype=np.int64)
    k = 0
    while (k + 1) ** 2 <= QQ:
        stepA = QL.add(stepA, QL.mul(QL.mono((k + 1) ** 2, QQ, p, (-1)**k), QL.poch(-1, 1, 2, k + 1, QQ, p), QQ, p), QQ, p)
        k += 1
    stepB = np.zeros(QQ + 1, dtype=np.int64)
    k = 0
    while 2 * k * k <= QQ:
        A2 = QL.mul(QL.mono(2 * k * k, QQ, p), QL.poch(-1, 2, 2, k, QQ, p), QQ, p)
        stepB = QL.add(stepB, QL.mul(A2, QL.inv(QL.poch(-1, 1, 1, 2 * k, QQ, p), QQ, p), QQ, p), QQ, p)
        k += 1
    okP = bool((stepA == rhs2).all()) and bool((stepB == F0).all())
    return ok1, ok2, okW, okB, okP, ok1nc


# --------------------------------------------------------------- 3.1.8
def wl(nmax, Q, p):
    """the Wilson line 1 + q^{-n} on the fibre of order 5: the mirror at t = 1
    is sum_n q^n(1+q^n)/(q^{n+1};q)_n = 2 + q chi_1"""
    q, t, u = sp.symbols('q t u')
    qp = lambda a, n: sp.prod([1 - a * q**i for i in range(n)])
    ok = True
    for n in range(nmax + 1):
        T = q**(2 * n * n) * (1 + q**(-n)) * qp(u * q**(-n), n) / qp(q, 2 * n)
        Tm = T.subs({q: 1 / q, u: t}, simultaneous=True)
        ok = ok and sp.simplify(Tm - q**n * (1 + q**n) * qp(q * t, n) / qp(q, 2 * n)) == 0
    w = np.zeros(Q + 1, dtype=np.int64)
    R = QL.one(Q, p)
    for n in range(Q + 1):
        # 1/(q^{n+1};q)_n
        w[n:] = (w[n:] + R[:Q + 1 - n]) % p
        if 2 * n <= Q:
            w[2 * n:] = (w[2 * n:] + R[:Q + 1 - 2 * n]) % p
        R = QL.bmul(R, n + 1, -1, Q, p)
        R = QL.bdiv(QL.bdiv(R, 2 * n + 1, -1, Q, p), 2 * n + 2, -1, Q, p)
    chi1 = chi0_series(Q, p, shift=1)
    rhs = QL.add(QL.scale(QL.one(Q, p), 2, Q, p), QL.mul(QL.mono(1, Q, p), chi1, Q, p), Q, p)
    return ok, bool((w == rhs).all())


def run(mode="full"):
    """the checks of further 3.1.1, 3.1.3, 3.1.5, 3.1.6, 3.1.7 and 3.1.8"""
    if mode == "full":
        NM, QX, QS, QM, QQ, QX2, QW = 12, 800, 400, 400, 300, 800, 300
    else:
        NM, QX, QS, QM, QQ, QX2, QW = 8, 240, 200, 120, 100, 240, 100
    out = []
    ok, msg = two_forms(NM)
    out.append(dict(tag="3.1.1 two forms", cond=bool(ok),
                    what="(-1)^n q^{n(3n-1)/2} t^{-n} (qt;q)_n = q^{2n^2}(u q^{-n};q)_n at "
                         "u = 1/t, symbolically, %s" % msg,
                    proves="further 3.1.1 term by term",
                    does_not="the equality of the two infinite sums (it is termwise, so it "
                             "does follow, but the sums themselves are not resummed)"))
    # 3.1.3
    res = {}
    for p in QL.PRIMES:
        res[p] = mel(QX, 14, p)
    out.append(dict(tag="3.1.3 u-expansion",
                    cond=all(all(v) for v in res.values()),
                    what="(u;q)_inf ONE = sum_N u^N Frak_N/(q;q)_N through u^14 and q^%d, in "
                         "the form of 3.1.3 and in the diagonal Ising form "
                         "(chi_0, chi_{1/2}, chi_{1/16} against Melzer's finitized "
                         "characters), modulo %s" % (QX // 2, QL.PRIMES),
                    proves="further 3.1.3 at this truncation",
                    does_not="the coefficients of u^N for N > 14, and the identities beyond "
                             "q^%d (the coefficient of u^N starts at q^0, q^0, q^1, q^2, q^4, ..., "
                             "q^57, q^67 for N = 0..14, so u^14 needs a truncation above q^66)"
                             % (QX // 2)))
    # 3.1.5: (i) ONE(q,1) = 2 - A(q); (ii) the three values at u = 1
    okg = True
    for p in QL.PRIMES:
        a = one_q1(QM, p)
        b = QL.add(QL.scale(QL.one(QM, p), 2, QM, p), false_theta(QM, p), QM, p, -1)
        okg = okg and bool((a == b).all())
    bada = True
    p = QL.PRIMES[0]
    bada = bool(not (one_q1(QM, p) == QL.add(QL.one(QM, p), false_theta(QM, p), QM, p, -1)).all())
    out.append(dict(tag="3.1.5 t=1", cond=bool(okg and bada),
                    what="ONE(q,1) = sum_n (-1)^n q^{n(3n-1)/2}/(q^{n+1};q)_n = 2 - A(q), "
                         "A = sum_{n>=1} chi_60(n) q^{(n^2-1)/120}, through q^%d, modulo "
                         "%s; the control 1 - A(q) fails: %s" % (QM, QL.PRIMES, bada),
                    proves="further 3.1.5 first display at this truncation (the "
                           "identification with the false theta function of Sigma(2,3,5))",
                    does_not="the cited identification with the false theta function of "
                             "[CCFGH] and [Hik05a] (cited, not proved here)"))
    skip = True
    ok1 = ok2 = True
    for p in QL.PRIMES:
        a, b = slater(QS, p)
        ok1 = ok1 and a
        ok2 = ok2 and b
    out.append(dict(tag="3.1.5 residues", cond=bool(ok1 and ok2),
                    what="at u = 1: M^v_sigma(1) = -(q^4,q^6,q^10;q^10)_inf/(q;q)_inf "
                         "(Slater 62) and M^v_+(1) = (-x;q)_inf(x^3,x^7,x^10;x^10)_inf "
                         "(x^4,x^16;x^20)_inf/(q;q)_inf (Slater 95) through q^%d, "
                         "modulo %s" % (QS // 2, QL.PRIMES),
                    proves="further 3.1.5 second and third displays",
                    does_not="the identification of the products with Slater's list "
                             "(cited)"))
    # 3.1.6
    bad = pair(30)
    badc = pair(30, sign=-1)
    out.append(dict(tag="3.1.6 gluing", cond=(bad == [] and len(badc) > 0),
                    what="the gluing identity sum_{a+b=n}[n,a]_q(N_+ M_+ + N_- M_- + "
                         "2 N_s M_s) = 2 delta_{n,0} holds as exact polynomials in x for "
                         "n = 0..30 (failures: %s); with the opposite sign of the Ramond "
                         "term it fails for %d values of n: %s"
                         % (bad, len(badc), badc),
                    proves="further 3.1.6 at n <= 30",
                    does_not="n > 30, and it is a numerical identity of polynomials in x, "
                             "not a proof"))
    # 3.1.7
    okm = True
    ch = None
    for p in QL.PRIMES:
        a, c = mir(10, QQ, p)
        okm = okm and a
        ch = c
    out.append(dict(tag="3.1.7 mirror", cond=bool(okm),
                    what="the termwise mirror image of the n-th term of ONE, n <= 10, is "
                         "q^n (qt;q)_n/(q;q)_{2n} (symbolic), and at t = 1 the sum is "
                         "chi_0 = 1 + q + q^2 + 2q^3 + q^4 + 3q^5 + 2q^6 + 3q^7 + ... "
                         "(first coefficients of chi_0 through q^%d)" % QQ,
                    proves="further 3.1.7 first display and the chi_0 line",
                    does_not="the Ramanujan identity chi_0 = 2F_0 - phi_0(-q) (next check)"))
    r = {}
    for p in QL.PRIMES:
        r[p] = sect(QX2, p)
    ok_all = all(all(v) for v in r.values())
    out.append(dict(tag="3.1.7 sectors", cond=bool(ok_all),
                    what="3.1.7 (i) the NS sector: (1/2)(q;q)_inf[m^v_+(1)/(-x;q)_inf + "
                         "m^v_-(1)/(x;q)_inf] = F_0; (ii) the Ramond sector: (q;q)_inf "
                         "sum_j q^{2j+1}/((q;q)_{2j+1}(-q^{j+1};q)_inf) = 1 - phi_0(-q); "
                         "(W) chi_0 = 2F_0 - phi_0(-q); 2B(q,1) = 1 + chi_0; and the two "
                         "steps of the written proofs, through q^%d, modulo %s; the "
                         "control 1/(q;q)_{2j+1} in (i) fails: %s"
                         % (QX2 // 2, QL.PRIMES, r[QL.PRIMES[0]][5]),
                    proves="further 3.1.7 (i), (ii) and Watson's relation at this "
                           "truncation, which split the mock side into the two sectors",
                    does_not="that Watson's relation itself is proved (it is cited), nor "
                             "the page's q^400 if the mode is quick"))
    # 3.1.8
    okw = True
    for p in QL.PRIMES:
        a, b = wl(7, QW, p)
        okw = okw and a and b
    out.append(dict(tag="3.1.8 Wilson line", cond=bool(okw),
                    what="the Wilson line 1 + q^{-n} on the fibre of order 5: the termwise "
                         "mirror of the n-th term, n <= 7, is q^n(1+q^n)(qt;q)_n/(q;q)_{2n} "
                         "(symbolic) and at t = 1 the sum is 2 + q chi_1, chi_1 = "
                         "sum_n q^n/(q^{n+1};q)_{n+1}, through q^%d modulo %s"
                         % (QW, QL.PRIMES),
                    proves="further 3.1.8 at this truncation",
                    does_not="the cited statement of the paper that the Wilson line "
                             "multiplies the n-th term by 1 + q^{-n}"))
    return out
