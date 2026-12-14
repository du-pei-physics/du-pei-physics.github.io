"""Exact refined blocks of a star plumbing at a rational value of t.

Implements the constant term of the refined integral (paper eq. (1.2)) in its explicit form
(eq. (3.1)-(3.2)): with C = -M and Ci = C^{-1},

  Zhat_a(q,t) = q^{(2-gamma)/4} sum_{m >= 0, [m] = a} c_m(q,t) (qt)^{(d~,Ci m)} q^{(m,Ci m)},

where c_m are the coefficients of sum_m c_m w^m = prod_v (1-w_v) R(w_v)^{1-d_v} prod_edges
K~(w_u,w_v) with R(w) = (w/t;q)_inf/(qt w;q)_inf and the edge kernel K~ of eq. (1.5).
Every block is t^{g_b} q^{d_b} times a power series in q with rational coefficients, with
g_b = frac(d~,Ci m), d_b = frac(E(m)), E(m) = (d~,Ci m) + (m,Ci m), constant on the label
class b (asserted).  The common prefactor q^{(2-gamma)/4} is dropped: it does not depend on
the label, and two manifolds differ by a non-zero constant at worst.
"""
import math
from fractions import Fraction as Fr


def mono(e, c, K):
    s = [Fr(0)] * (K + 1)
    if 0 <= e <= K:
        s[e] = Fr(c)
    return s


def qadd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def qmul(a, b, K):
    c = [Fr(0)] * (K + 1)
    for i, x in enumerate(a):
        if not x or i > K:
            continue
        for j, y in enumerate(b[:K + 1 - i]):
            if y:
                c[i + j] += x * y
    return c


def qscale(a, s):
    return [x * s for x in a]


def qinv(a, K):
    b = [Fr(0)] * (K + 1)
    b[0] = 1 / a[0]
    for k in range(1, K + 1):
        b[k] = -sum(a[j] * b[k - j] for j in range(1, min(k, len(a) - 1) + 1)) / a[0]
    return b


def poch_fin(alpha, aexp, n, K):
    s = mono(0, 1, K)
    for k in range(n):
        s = qmul(s, qadd(mono(0, 1, K), mono(aexp + k, -alpha, K)), K)
    return s


def inv_qq(n, K):
    return qinv(poch_fin(Fr(1), 1, n, K), K)


def xmul(A, B, N, K):
    C = [mono(0, 0, K) for _ in range(N + 1)]
    for i in range(N + 1):
        for j in range(N + 1 - i):
            C[i + j] = qadd(C[i + j], qmul(A[i], B[j], K))
    return C


def xinv(A, N, K):
    a0inv = qinv(A[0], K)
    B = [mono(0, 0, K) for _ in range(N + 1)]
    B[0] = a0inv
    for k in range(1, N + 1):
        s = mono(0, 0, K)
        for j in range(1, k + 1):
            s = qadd(s, qmul(A[j], B[k - j], K))
        B[k] = qscale(qmul(s, a0inv, K), -1)
    return B


def ser_qpochinf(alpha, aexp, N, K):
    """(alpha q^aexp w; q)_inf = sum_k (-1)^k q^{k(k-1)/2} (alpha q^aexp)^k w^k/(q;q)_k."""
    return [qmul(mono(k * (k - 1) // 2 + aexp * k, (-1) ** k * alpha ** k, K), inv_qq(k, K), K)
            for k in range(N + 1)]


def ser_inv_qpochinf(alpha, aexp, N, K):
    """1/(alpha q^aexp w; q)_inf = sum_k (alpha q^aexp)^k w^k/(q;q)_k."""
    return [qmul(mono(aexp * k, alpha ** k, K), inv_qq(k, K), K) for k in range(N + 1)]


def coefficient_tables(t, N, K):
    """fv[d][n] = [x^n](1-x)R(x)^{1-d}, cK[i][j] = [A^i Y^j]K~(A,Y), as exact q-series."""
    R = xmul(ser_qpochinf(1 / t, 0, N, K), ser_inv_qpochinf(t, 1, N, K), N, K)
    Rinv = xinv(R, N, K)
    one_minus = [mono(0, 1, K), mono(0, -1, K)] + [mono(0, 0, K) for _ in range(N - 1)]
    fv = {}
    for d in (1, 2, 3, 4):
        P = [mono(0, 1, K)] + [mono(0, 0, K) for _ in range(N)]
        for _ in range(d - 1):
            P = xmul(P, Rinv, N, K)
        fv[d] = xmul(one_minus, P, N, K)
    inv = ser_inv_qpochinf(t, 1, N, K)
    cK = [[None] * (N + 1) for _ in range(N + 1)]
    for j in range(N + 1):
        pref = qmul(qmul(poch_fin(1 / t, 0, j, K), mono(j, t ** j, K), K), inv_qq(j, K), K)
        pol = [mono(0, 1, K)] + [mono(0, 0, K) for _ in range(N)]
        for i in range(j):
            pol = xmul(pol, [mono(0, 1, K), mono(i, -1 / t, K)] + [mono(0, 0, K) for _ in range(N - 1)], N, K)
        tail = xmul(ser_qpochinf(Fr(1), j + 1, N, K), inv, N, K)
        col = xmul(pol, tail, N, K)
        for i in range(N + 1):
            cK[i][j] = qmul(pref, col[i], K)
    return fv, cK


"""Part 2 of refined.py: exact lattice enumeration and the exact refined blocks."""
from fractions import Fraction as Fr


def rooted_tree(edges, s):
    children = [[] for _ in range(s)]
    parent = [-1] * s
    order = [0]
    seen = [False] * s
    seen[0] = True
    while order:
        v = order.pop(0)
        for u, w in edges:
            for x, y in ((u, w), (w, u)):
                if x == v and not seen[y]:
                    seen[y] = True
                    parent[y] = v
                    children[v].append(y)
                    order.append(y)
    return children, parent


def subtree_bounds(Ci, g, children, s):
    """A_v t^2 + B_v t + C_v = min of the subtree cost given m_v = t (exact rationals)."""
    A = [None] * s
    B = [None] * s
    C = [None] * s
    order = []
    stack = [0]
    while stack:
        v = stack.pop()
        order.append(v)
        stack.extend(children[v])
    for v in reversed(order):
        a, b, c = Ci[v][v], g[v], Fr(0)
        for ch in children[v]:
            a -= Ci[v][ch] ** 2 / A[ch]
            b -= Ci[v][ch] * B[ch] / A[ch]
            c += C[ch] - B[ch] ** 2 / (4 * A[ch])
        A[v], B[v], C[v] = a, b, c
    return A, B, C


def _reduced_forms(Ci, g, s):
    """For every split i, the exact minimum over the coordinates >= i of Q + g.m given m_0..m_{i-1}:
    p^T S_i p + t_i.p + k_i (rational).  Used as an exact lower bound in the branch and bound."""
    from censuslib import inverse
    red = []
    for i in range(s + 1):
        if i == s:
            red.append(([row[:] for row in Ci], list(g), Fr(0)))
            continue
        P = list(range(i))
        R = list(range(i, s))
        A = [[Ci[a][b] for b in P] for a in P]
        B = [[Ci[a][b] for b in R] for a in P]
        C = [[Ci[a][b] for b in R] for a in R]
        Cinv = inverse(C)
        BC = [[sum(B[a][k] * Cinv[k][c] for k in range(len(R))) for c in range(len(R))]
              for a in range(len(P))]
        S = [[A[a][b] - sum(BC[a][k] * B[b][k] for k in range(len(R))) for b in range(len(P))]
             for a in range(len(P))]
        gr = [g[b] for b in R]
        t = [g[P[a]] - sum(BC[a][k] * gr[k] for k in range(len(R))) for a in range(len(P))]
        kk = -Fr(1, 4) * sum(gr[a] * Cinv[a][b] * gr[b] for a in range(len(R)) for b in range(len(R)))
        red.append((S, t, kk))
    return red


def enumerate_points(Ci, g, edges, s, bound):
    """All m in Z^s_{>=0} with E(m) = (m,Ci m) + (g,m) <= bound, exactly.

    Depth-first over m_0, m_1, ...; a prefix is cut when the exact minimum over the remaining
    real coordinates already exceeds the bound, and the loop over m_i stops once that minimum
    is increasing and above the bound (it is a convex quadratic in m_i)."""
    red = _reduced_forms(Ci, g, s)
    m = [0] * s
    out = []

    def value(i):
        S, t, kk = red[i]
        v = kk
        for a in range(i):
            v += t[a] * m[a]
            for b in range(i):
                v += S[a][b] * m[a] * m[b]
        return v

    def rec(i):
        if i == s:
            out.append(tuple(m))
            return
        S2, t2, kk2 = red[i + 1]
        k = 0
        while True:
            m[i] = k
            v = value(i + 1)
            if v > bound and k > kstar(i):
                break
            if v <= bound:
                rec(i + 1)
            k += 1
        m[i] = 0

    def kstar(i):
        S2, t2, kk2 = red[i + 1]
        den = 2 * S2[i][i]
        num = t2[i]
        for a in range(i):
            num += 2 * S2[i][a] * m[a]
        return -num / den

    rec(0)
    return out


def refined_blocks(weights, edges, t, X):
    """Exact refined blocks at a rational t, truncated at k <= X above the lowest exponent.

    Returns (blocks, bound, fmin) with blocks = {label key: (gamma, delta, {k: coeff})},
    gamma = frac(g.m) and delta = frac(E(m)); zero blocks are omitted.
    """
    import censuslib as cl
    s = len(weights)
    M = cl.intersection_matrix(weights, edges)
    Mi = cl.inverse(M)
    Ci = [[-x for x in row] for row in Mi]
    _, det = None, None
    det = 1
    for row in Mi:
        for x in row:
            from math import gcd
            det = det * x.denominator // gcd(det, x.denominator)
    deg = [0] * s
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    g = [sum(Ci[v][u] * (deg[u] - 2) for u in range(s)) for v in range(s)]
    # fmin: the lowest exponent (all points with E <= 0 contain the minimum, since E(0)=0)
    pts0 = enumerate_points(Ci, g, edges, s, Fr(0))
    fmin = min(sum(g[v] * mm[v] for v in range(s)) +
               sum(Ci[u][v] * mm[u] * mm[v] for u in range(s) for v in range(s)) for mm in pts0)
    bound = fmin + X
    pts = enumerate_points(Ci, g, edges, s, bound)
    E = {mm: sum(g[v] * mm[v] for v in range(s)) +
         sum(Ci[u][v] * mm[u] * mm[v] for u in range(s) for v in range(s)) for mm in pts}
    pts = [mm for mm in pts if E[mm] <= bound]
    K = math_floor(X)
    N = max(max(mm) for mm in pts) + 1
    fv, cK = coefficient_tables(t, N, K)
    children, parent = rooted_tree(edges, s)

    def h(v, a, mm):
        budget = mm[v] - a
        if budget < 0:
            return mono(0, 0, K)
        f = fv[deg[v]]
        ch = children[v]
        if not ch:
            return f[budget]
        conv = None
        for c in ch:
            hc = [h(c, j, mm) for j in range(mm[c] + 1)]
            gc = []
            for i in range(budget + 1):
                acc = mono(0, 0, K)
                for j in range(mm[c] + 1):
                    acc = qadd(acc, qmul(cK[i][j], hc[j], K))
                gc.append(acc)
            if conv is None:
                conv = gc
            else:
                conv = [[sum(z) for z in zip(*[qmul(conv[x], gc[y - x], K) for x in range(y + 1)])]
                        for y in range(budget + 1)]
        acc = mono(0, 0, K)
        for y in range(budget + 1):
            acc = qadd(acc, qmul(f[budget - y], conv[y], K))
        return acc

    adj = [[int(x * det) for x in row] for row in Ci]      # det * Ci is integral
    blocks = {}
    for mm in pts:
        gm = sum(g[v] * mm[v] for v in range(s))
        EE = E[mm]
        c = h(0, 0, mm)
        key = tuple(sum(adj[v][u] * (-(deg[u] - 2) - 2 * mm[u]) for u in range(s)) % (2 * det)
                    for v in range(s))
        gfrac = gm - math_floor(gm)
        dfrac = EE - math_floor(EE)
        tfac = t ** (gm - gfrac)
        b = blocks.get(key)
        if b is None:
            b = blocks[key] = (gfrac, dfrac, {})
        assert b[0] == gfrac and b[1] == dfrac
        cc = b[2]
        for k, x in enumerate(c):
            if x:
                e_abs = EE + k
                if e_abs <= bound:
                    ik = int(e_abs - dfrac)
                    cc[ik] = cc.get(ik, 0) + x * tfac
    out = {}
    for key, (gf, df, cc) in blocks.items():
        cc = {k: v for k, v in cc.items() if v}
        if cc:
            out[key] = (gf, df, cc)
    return out, bound, fmin


def math_floor(x):
    return x.numerator // x.denominator
