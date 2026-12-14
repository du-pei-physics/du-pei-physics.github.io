"""The refined plumbing invariant of a negative-definite plumbing tree.

Computes the two-variable series  Zhat_a(M_3;q,t)  of "On Refined BPS Invariants
of 3-Manifolds" from the paper's definitions, exactly, for any negative-definite
tree, any label a, and with Wilson-line insertions (a type A_1 Macdonald
polynomial at one vertex together with the label shift of Theorem 3).

The paper's equations are cited by their printed numbers:

  (1.1)  the unrefined integral (computed independently, for the t = 1 check)
  (1.2)  the refined integral, theta (1.3), vertex factor Phi (1.4) and edge
         kernel Kt (1.5)
  (1.9)  the closed form for Sigma(2,3,7) (used as an external check)
  (3.1)  the explicit (q,t)-series with the coefficients c_m of (3.2)
  (3.3)  the constant gamma in the prefactor
  (3.4)  the same integral after completing the square in the theta function
  (3.5)  the reduced series S = Zhat / q^{(2-gamma)/4}
  (2.4)  the closed form of Zhat(S^3;q,t)
  (4.1)  the Wilson line of an unknot, d_lambda and Theta_lambda.  The insertion is
         the monic P_lambda(z_v;q,qt) with the label shifted by lambda at v and no
         further factor; with the paper's mathsf t = qt it reproduces (4.1) at end
         vertices of chains and the torus-knot statement (4.4) at interior vertices
         (checked exactly for the trefoil and for end vertices, lambda = 1, 2)

Conventions.  M is the linking matrix of the plumbing (negative definite),
C = -M, d_v the degree of the vertex v, dtil_v = d_v - 2, w_v = z_v^2,
R(w) = (w/t;q)_inf/(qt w;q)_inf, Phi(z) = R(w)/(1-w), and

  A_d(w) := (-1)^d (1-w) R(w)^{1-d}

is the vertex factor of (1.2) in the variable w = z^2:  indeed
(z - 1/z)^{2-d} Phi(z)^{1-d} = z^{d-2} A_d(w).

A (q,t)-series is a dict {(i, j): c} meaning  c q^i t^j  with i, j integers;
in this module the q-exponents are always relative to an overall monomial that
the caller supplies (the theta function's exponents may be fractional).

All arithmetic is exact: fractions.Fraction.  No floating point enters the
result; floats occur only in the pruning bounds of the lattice enumeration in
lattice_points(), where every accepted point is checked in exact integer
arithmetic.
"""

import itertools
import math
from fractions import Fraction as F


# --------------------------------------------------------------------------
# (q,t)-series
# --------------------------------------------------------------------------

class Ser(object):
    """truncated (q,t)-series: dict {(i, j): Fraction} = sum c q^i t^j, i <= Q"""

    __slots__ = ("c", "Q")

    def __init__(self, c=None, Q=12):
        self.Q = Q
        self.c = {}
        if c:
            for k, v in c.items():
                if v and k[0] <= Q:
                    self.c[k] = F(v)

    def trunc(self, Q):
        if Q >= self.Q or not self.c:
            return self
        return Ser({k: v for k, v in self.c.items() if k[0] <= Q}, Q)

    def __add__(self, o):
        r = dict(self.c)
        for k, v in o.c.items():
            r[k] = r.get(k, F(0)) + v
        return Ser({k: v for k, v in r.items() if v}, min(self.Q, o.Q))

    def __neg__(self):
        return Ser({k: -v for k, v in self.c.items()}, self.Q)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        Q = min(self.Q, o.Q)
        r = {}
        for (i1, j1), v1 in self.c.items():
            for (i2, j2), v2 in o.c.items():
                i = i1 + i2
                if i > Q:
                    continue
                k = (i, j1 + j2)
                r[k] = r.get(k, F(0)) + v1 * v2
        return Ser({k: v for k, v in r.items() if v}, Q)

    def __eq__(self, o):
        return self.c == o.c

    def __repr__(self):
        return "Ser(%s)" % (sorted(self.c.items()),)


def one(Q):
    return Ser({(0, 0): F(1)}, Q)


def mono(i, j, c=1, Q=12):
    return Ser({(i, j): F(c)}, Q)


def qpow(n, Q=12):
    return Ser({(n, 0): F(1)}, Q)


def tpow(n, Q=12):
    return Ser({(0, n): F(1)}, Q)


def inv(s):
    """1/s for a series whose q^0 part is a single monomial c t^j"""
    Q = s.Q
    z = [(k, v) for k, v in s.c.items() if k[0] == 0]
    if len(z) != 1:
        raise ValueError("series is not invertible in q")
    (_, j0), c0 = z[0]
    u = (s * mono(0, -j0, F(1) / c0, Q)).trunc(Q)
    r = one(Q) - u                       # u = 1 + r
    res = one(Q)
    p = one(Q)
    for _ in range(Q + 1):
        p = (p * r).trunc(Q)
        if not p.c:
            break
        res = res + p
    return (res * mono(0, -j0, F(1) / c0, Q)).trunc(Q)


def geom(i, j, c=1, Q=12):
    """1/(1 - c q^i t^j) as a q-series (i >= 1)"""
    if i <= 0:
        raise ValueError("geometric series needs i >= 1")
    return Ser({(n * i, n * j): F(c) ** n for n in range(Q // i + 1)}, Q)


def qpoch_inv(n, Q=12):
    """1/(q;q)_n"""
    s = one(Q)
    for k in range(1, n + 1):
        s = (s * geom(k, 0, 1, Q)).trunc(Q)
    return s


def qpoch(n, Q=12):
    """(q;q)_n"""
    s = one(Q)
    for k in range(1, n + 1):
        s = (s * (one(Q) - qpow(k, Q))).trunc(Q)
    return s


# --------------------------------------------------------------------------
# w-series: dict {w-degree: Ser}
# --------------------------------------------------------------------------

def wmul(A, B, D):
    """product of two w-series truncated at w-degree D"""
    out = {}
    for d1, s1 in A.items():
        if not s1.c:
            continue
        for d2, s2 in B.items():
            d = d1 + d2
            if d > D or not s2.c:
                continue
            p = s1 * s2
            if not p.c:
                continue
            out[d] = out[d] + p if d in out else p
    return {d: s for d, s in out.items() if s.c}


def winv(X, D, Q):
    """inverse of a w-series with constant term 1"""
    y = {0: one(Q)}
    for n in range(1, D + 1):
        acc = Ser({}, Q)
        for m in range(1, n + 1):
            if m in X and (n - m) in y:
                acc = acc + X[m] * y[n - m]
        y[n] = -acc
    return {d: s for d, s in y.items() if s.c}


def wpow(X, n, D, Q):
    """n-th power of a w-series, truncated at w-degree D"""
    if n < 0:
        return wpow(winv(X, D, Q), -n, D, Q)
    r = {0: one(Q)}
    for _ in range(n):
        r = wmul(r, X, D)
    return r


def _poch_pm(D, Q, sign):
    """(w/t;q)_inf (sign=+1) or (qtw;q)_inf (sign=-1) as a w-series 0..D"""
    out = {}
    for j in range(D + 1):
        e = j * (j - 1) // 2 if sign > 0 else j * (j + 1) // 2
        tj = -j if sign > 0 else j
        out[j] = qpoch_inv(j, Q) * Ser({(e, tj): F((-1) ** j)}, Q)
    return out


_WSER_CACHE = {}


def R_pow(k, D, Q):
    """R(w)^k = [(w/t;q)_inf/(qtw;q)_inf]^k for the w-degrees 0..D"""
    key = (k, D, Q)
    if key in _WSER_CACHE:
        return _WSER_CACHE[key]
    A = _poch_pm(D, Q, +1)
    B = _poch_pm(D, Q, -1)
    if k >= 0:
        r = wmul(wpow(A, k, D, Q), wpow(winv(B, D, Q), k, D, Q), D)
    else:
        r = wmul(wpow(winv(A, D, Q), -k, D, Q), wpow(B, -k, D, Q), D)
    _WSER_CACHE[key] = r
    return r


def vertex_series(d, D, Q):
    """A_d(w) = (-1)^d (1-w) R(w)^{1-d} for the w-degrees 0..D

    A_d is the vertex factor of (1.4)/(1.2): (z-1/z)^{2-d} Phi(z)^{1-d}
    = z^{d-2} A_d(w) with w = z^2.
    """
    key = ("V", d, D, Q)
    if key in _WSER_CACHE:
        return _WSER_CACHE[key]
    Rk = R_pow(1 - d, D, Q)
    out = {}
    for deg, s in Rk.items():
        s1 = s if d % 2 == 0 else -s
        out[deg] = out[deg] + s1 if deg in out else s1
        if deg + 1 <= D:
            out[deg + 1] = out[deg + 1] - s1 if deg + 1 in out else -s1
    out = {d2: s for d2, s in out.items() if s.c}
    _WSER_CACHE[key] = out
    return out


def kt_matrix(D, Q):
    """K[i][j] = [x^i y^j] Kt(x,y) for 0 <= i,j <= D, from (1.5)

    (1.5):  Kt(x,y) = (qt;q)_inf (qxy;q)_inf / ((qtx;q)_inf (qty;q)_inf)
                     * sum_n (x/t;q)_n (y/t;q)_n (qt)^n / ((q;q)_n (qxy;q)_n).
    We use (qxy;q)_inf/(qxy;q)_n = (q^{n+1}xy;q)_inf, so that the n-th term is
    c_n x^n (qy;q)_inf/(qty;q)_inf prod_{k<n} (1-q^k y/t)/(1-q^{k+1}y) with
    c_n = (1/t;q)_n (qt)^n/(q;q)_n;  each n-th term is a power series in y.
    """
    # (qy;q)_inf/(qty;q)_inf
    base = {}
    pos = {j: qpoch_inv(j, Q) * Ser({(j * (j + 1) // 2, 0): F((-1) ** j)}, Q) for j in range(D + 1)}
    neg = {j: qpoch_inv(j, Q) * Ser({(j, j): F(1)}, Q) for j in range(D + 1)}   # 1/(qty;q)_inf
    base = wmul(pos, neg, D)
    K = []
    for n in range(D + 1):
        c = one(Q)
        for k in range(n):
            c = c * (one(Q) - Ser({(0, -1): F(1)}, Q) * qpow(k, Q))
        c = c * qpoch_inv(n, Q) * Ser({(n, n): F(1)}, Q)        # (1/t;q)_n (qt)^n/(q;q)_n
        Y = base
        for k in range(n):
            # (1 - q^k y/t) / (1 - q^{k+1} y)
            Y = wmul(Y, {0: one(Q), 1: -qpow(k, Q) * tpow(-1, Q)}, D)
            Y = wmul(Y, {m: qpow(m * (k + 1), Q) for m in range(D + 1)}, D)
        K.append({j: s * c for j, s in Y.items()})
    return K


# --------------------------------------------------------------------------
# the plumbing and the coefficient of a monomial in the integrand
# --------------------------------------------------------------------------

class Tree(object):
    """a plumbing tree: weights a_v, edges, degrees, linking matrix M"""

    def __init__(self, weights, edges=(), name=None):
        self.a = [int(x) for x in weights]
        self.s = len(self.a)
        self.edges = [(int(u), int(v)) for (u, v) in edges]
        self.nbr = [[] for _ in range(self.s)]
        for (u, v) in self.edges:
            self.nbr[u].append(v)
            self.nbr[v].append(u)
        self.deg = [len(n) for n in self.nbr]
        self.name = name
        M = [[F(0)] * self.s for _ in range(self.s)]
        for i in range(self.s):
            M[i][i] = F(self.a[i])
        for (u, v) in self.edges:
            M[u][v] = M[v][u] = F(1)
        self.M = M
        self.Minv = _matinv(M)
        self.C = [[-x for x in row] for row in M]
        self.Cinv = [[-x for x in row] for row in self.Minv]

    def dtilde(self):
        return [d - 2 for d in self.deg]

    def quad(self, A, x, y=None):
        y = x if y is None else y
        return sum(x[i] * A[i][j] * y[j] for i in range(self.s) for j in range(self.s))

    def gamma(self):
        """(3.3): gamma = 3s + sum a_v + 2 + (dtil, M^{-1} dtil)"""
        dt = self.dtilde()
        return 3 * self.s + sum(self.a) + 2 + self.quad(self.Minv, dt)

    def psi(self):
        """(3.1): the prefactor exponent (2-gamma)/4"""
        return (2 - F(self.gamma())) / 4

    def det(self):
        return _det(self.M)

    def h1_order(self):
        return abs(int(self.det()))


def _det(A):
    n = len(A)
    A = [list(row) for row in A]
    det = F(1)
    for i in range(n):
        p = None
        for k in range(i, n):
            if A[k][i]:
                p = k
                break
        if p is None:
            return F(0)
        if p != i:
            A[i], A[p] = A[p], A[i]
            det = -det
        det *= A[i][i]
        inv = A[i][i]
        for k in range(i + 1, n):
            f = A[k][i] / inv
            if f:
                for j in range(i, n):
                    A[k][j] -= f * A[i][j]
    return det


def _matinv(A):
    n = len(A)
    aug = [list(A[i]) + [F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    for i in range(n):
        p = None
        for k in range(i, n):
            if aug[k][i]:
                p = k
                break
        if p is None:
            raise ValueError("singular matrix")
        aug[i], aug[p] = aug[p], aug[i]
        piv = aug[i][i]
        aug[i] = [x / piv for x in aug[i]]
        for k in range(n):
            if k != i and aug[k][i]:
                f = aug[k][i]
                aug[k] = [x - f * y for x, y in zip(aug[k], aug[i])]
    return [row[n:] for row in aug]


def _root_tree(tr, root=None):
    if root is None:
        root = max(range(tr.s), key=lambda v: (tr.deg[v], -v))
    parent = {root: None}
    order = []
    stack = [root]
    while stack:
        u = stack.pop()
        order.append(u)
        for y in tr.nbr[u]:
            if y not in parent:
                parent[y] = u
                stack.append(y)
    children = [[y for y in tr.nbr[u] if parent[y] == u] for u in range(tr.s)]
    return root, parent, children, order


def coeff_monomial(tr, W, K, Av, root=None):
    """[ prod_v w_v^{W_v} ] prod_v A_v(w_v) prod_edges Kt(w_u,w_v)

    The edge kernel contributes w-powers at *both* of its ends, so the degree
    constraint at a vertex v is:  deg A_v + sum over the edges at v of the
    kernel degree at that end = W_v.  The tree is rooted and the messages are
    polynomials in the parent's variable:

        M_u(y) = sum_i y^i [w^{W_u}] ( A_u(w) prod_c M_c(w) Kt(w, y) ),

    truncated at y-degree W_parent; the root has no parent kernel:
        answer = [w^{W_root}] ( A_root(w) prod_c M_c(w) ).
    """
    Q = Av[0][0].Q if 0 in Av[0] else K[0][0].Q
    root, parent, children, order = _root_tree(tr, root)
    D = len(K) - 1
    msg = {}
    for u in reversed(order):
        H = {0: one(Q)}
        for c in children[u]:
            if not H:
                break
            H = wmul(H, msg[c], W[u])
        if not H:
            return Ser({}, Q)
        p = parent[u]
        if p is None:
            st = Ser({}, Q)
            for d, h in H.items():
                e = W[u] - d
                if e in Av[u]:
                    st = st + Av[u][e] * h
            msg[root] = st
            continue
        Wp = W[p]
        res = {}
        for i in range(D + 1):
            st = Ser({}, Q)
            for d, h in H.items():
                e = W[u] - d - i
                if e in Av[u]:
                    s = Av[u][e] * h
                    if s.c:
                        st = st + s
            if not st.c:
                continue
            for j in range(min(Wp, D) + 1):
                if K[i][j].c:
                    term = st * K[i][j]
                    if term.c:
                        res[j] = res.get(j, Ser({}, Q)) + term
        msg[u] = {j: s for j, s in res.items() if s.c}
    return msg[root]


# --------------------------------------------------------------------------
# the refined series, two ways
# --------------------------------------------------------------------------

def _coeff_data(tr, D, Q):
    Av = [vertex_series(d, D, Q) for d in tr.deg]
    K = kt_matrix(D, Q)
    return Av, K


def refined_series_m(tr, label=None, order=8, qmax=None, all_labels=False):
    """Z_a(M_3;q,t) from (3.1)+(3.2): a sum over m in Z^s_{>=0}.

    (3.1):  Z_a = q^{(2-gamma)/4} sum_{m>=0, [m]=a} c_m(q,t)
                  (qt)^{-(dtil,M^{-1}m)} q^{-(m,M^{-1}m)},
    with [m] the class of -dtil-2m in (2Z^s+d)/2MZ^s and c_m the coefficient of
    prod_v w_v^{m_v} in prod_v (1-w_v)R(w_v)^{1-d_v} prod_edges Kt (3.2).
    Only the terms with q-exponent <= qmax (or <= (2-gamma)/4 + order) are kept;
    the others are O(q^{order+1}) by definition.
    """
    s = tr.s
    dt = tr.dtilde()
    lab = list(dt) if label is None else [F(x) for x in label]
    q0 = tr.psi()
    if qmax is None:
        qmax = q0 + order
    B = tr.Cinv
    lin = [sum(B[i][j] * dt[j] for j in range(s)) for i in range(s)]
    Nmax = qmax - q0
    pts = []
    for m in lattice_points(B, lin, Nmax):
        if any(x < 0 for x in m):
            continue
        if not all_labels:
            u = [F(m[i]) + (F(lab[i]) + dt[i]) / 2 for i in range(s)]
            v = [sum(tr.Minv[i][j] * u[j] for j in range(s)) for i in range(s)]
            if not _int_vec(v):
                continue
        qe = q0 + sum(F(m[i]) * B[i][j] * F(m[j]) for i in range(s) for j in range(s)) \
            + sum(dt[i] * B[i][j] * F(m[j]) for i in range(s) for j in range(s))
        te = sum(dt[i] * B[i][j] * F(m[j]) for i in range(s) for j in range(s))
        if qe > qmax:
            continue
        pts.append((m, qe, te))
    if not pts:
        return {}
    D = max(max(m) for (m, _, _) in pts)
    qlo = min(qe for (_, qe, _) in pts)
    Qm = int(math.floor(qmax - qlo)) + 2
    Av, K = _coeff_data(tr, D, Qm)
    cache = {}
    out = {}
    for (m, qe, te) in pts:
        key = m
        if key not in cache:
            cache[key] = coeff_monomial(tr, list(m), K, Av)
        c = cache[key]
        lim = qmax - qe
        for (qi, tj), cf in c.c.items():
            if qi > lim:
                continue
            k = (qe + qi, te + tj)
            out[k] = out.get(k, F(0)) + cf
    return {k: v for k, v in out.items() if v}


def refined_series_le(tr, label=None, color=None, order=8, qmax=None):
    """Z_a(M_3;q,t) from (1.2)-(1.5) directly: a sum over l in 2MZ^s+a.

    color = {vertex: lambda}: insert the monic P_lambda(z_v;q,qt) and shift the
    label by lambda at v (Theorem 3).  The sums over l are cut at q-exponent <= qmax;
    the w-series are cut at a degree that covers the colour shifts k = 0..lambda.
    """
    s = tr.s
    dt = tr.dtilde()
    lab = list(dt) if label is None else [F(x) for x in label]
    lam = [0] * s
    if color:
        for v, c in color.items():
            lam[v] = int(c)
    lp = [lab[v] + lam[v] for v in range(s)]
    q0 = -(3 * s + sum(tr.a)) / F(4)
    if qmax is None:
        qmax = tr.psi() + order
    C = tr.C
    lin = [-x for x in lp]
    base = q0 - tr.quad(tr.Minv, lp) / 4
    Nmax = qmax - base
    pts = []
    for n in lattice_points(C, lin, Nmax):
        l = [sum(2 * tr.M[i][j] * n[j] for j in range(s)) + lp[i] for i in range(s)]
        qe = base + sum(n[i] * C[i][j] * n[j] for i in range(s) for j in range(s)) \
            - sum(lp[i] * n[i] for i in range(s))
        if qe > qmax:
            continue
        te = sum(dt[i] * tr.Minv[i][j] * (l[j] + dt[j]) for i in range(s) for j in range(s)) / 2
        req = []
        ok = True
        for v in range(s):
            r = -(l[v] + dt[v] + lam[v]) / 2
            if r.denominator != 1:
                ok = False
                break
            req.append(int(r))
        if ok:
            pts.append((qe, te, req))
    if not pts:
        return {}
    qlo = min(qe for (qe, _, _) in pts)
    Qm = int(math.floor(qmax - qlo)) + 2
    ct = _color_terms(lam, Qm)
    # the w-degree of A_v needed at a coloured vertex is that of the point plus the
    # shift k of the colour term, so the truncation has to cover the colour as well
    dsh = max([max(sh) for (sh, _) in ct] + [0])
    D = max(max(max(r) for (_, _, r) in pts), 0) + dsh
    Av, K = _coeff_data(tr, D, Qm)
    out = {}
    cache = {}
    for (qe, te, req0) in pts:
        for kshift, coef in ct:
            req = [req0[v] + kshift[v] for v in range(s)]
            if any(r < 0 for r in req):
                continue
            key = tuple(req)
            if key not in cache:
                cache[key] = coeff_monomial(tr, list(req), K, Av)
            c = cache[key] * coef
            lim = qmax - qe
            for (qi, tj), cf in c.c.items():
                if qi > lim:
                    continue
                k = (qe + qi, te + tj)
                out[k] = out.get(k, F(0)) + cf
    return {k: v for k, v in out.items() if v}


def _color_terms(lam, Q=12):
    """[(k-vector, series)]: prod_v P_{lam_v}(z_v;q,t) expanded in w = z^2

    P_n(z) = sum_k psi_k z^{n-2k} = sum_k psi_k w^{(n-2k)/2}; the half powers are
    absorbed into the required degree, so this returns the shift in the required
    w-degree (k at the coloured vertex) and the coefficient psi_k.
    """
    lists = []
    for v in range(len(lam)):
        if lam[v] == 0:
            lists.append([([0] * len(lam), one(Q))])
        else:
            n = lam[v]
            terms = []
            for k in range(n + 1):
                sh = [0] * len(lam)
                sh[v] = k
                terms.append((sh, macdonald_coeff(n, k, Q)))
            lists.append(terms)
    out = [([0] * len(lam), one(Q))]
    for terms in lists:
        nxt = []
        for (sh1, c1) in out:
            for (sh2, c2) in terms:
                sh = [a + b for a, b in zip(sh1, sh2)]
                nxt.append((sh, (c1 * c2).trunc(Q)))
        out = nxt
    return out


def macdonald_coeff(n, k, Q=12):
    """psi_k in P_n(z;q,t) = sum_k psi_k z^{n-2k}, P-normalisation, t = qt

    psi_k = (t;q)_k (t;q)_{n-k} / ((q;q)_k (q;q)_{n-k}) * (q;q)_n/(t;q)_n  with
    t = qt; this is the normalisation in which P_1 = z + 1/z and in which
    P_n(t^{1/2}) = t^{-n/2} (t^2;q)_n/(t;q)_n (checked in selftest).
    """
    T = Ser({(1, 1): F(1)}, Q)          # the Macdonald parameter t = q * t
    def poch_t(m):
        s = one(Q)
        for j in range(m):
            s = (s * (one(Q) - T * qpow(j, Q))).trunc(Q)
        return s
    num = (poch_t(k) * poch_t(n - k)).trunc(Q)
    den = (qpoch(k, Q) * qpoch(n - k, Q)).trunc(Q)
    r = (num * inv(den)).trunc(Q)
    r = (r * qpoch(n, Q)).trunc(Q)
    r = (r * inv(poch_t(n))).trunc(Q)
    return r


# --------------------------------------------------------------------------
# lattice enumeration: integer m with (m,Bm) + (lin,m) <= Nmax, B > 0
# --------------------------------------------------------------------------

def _ldl(B):
    """B = L D L^T for symmetric B with Fractions; L unit lower triangular"""
    n = len(B)
    L = [[F(0)] * n for _ in range(n)]
    D = [F(0)] * n
    for i in range(n):
        L[i][i] = F(1)
        for j in range(i):
            s = B[i][j] - sum(L[i][k] * D[k] * L[j][k] for k in range(j))
            L[i][j] = s / D[j]
        D[i] = B[i][i] - sum(L[i][k] ** 2 * D[k] for k in range(i))
    return L, D


def _lower_solve(L, b):
    """solve L x = b for unit lower triangular L (works over Fractions or floats)"""
    n = len(b)
    z = F(0) if isinstance(b[0], F) else 0.0
    x = [z] * n
    for i in range(n):
        x[i] = b[i] - sum(L[i][j] * x[j] for j in range(i))
    return x


def lattice_points(B, lin, Nmax):
    """all integer m in Z^s with (m,Bm) + (lin,m) <= Nmax  (B positive definite)

    B and lin are Fractions.  Scaling by a common denominator turns the form into
    the integer form (m,K m) + (l,m) <= NB, K integer positive definite, which is
    enumerated with exact integer checks; the pruning bounds are computed in
    floating point (they only have to be safe, not exact).
    """
    n = len(B)
    den = 1
    for row in B:
        for x in row:
            den = den * F(x).denominator // math.gcd(den, F(x).denominator)
    for x in lin:
        den = den * F(x).denominator // math.gcd(den, F(x).denominator)
    K = [[int(F(x) * den) for x in row] for row in B]
    l = [int(F(x) * den) for x in lin]
    NB = int(math.ceil(float(Nmax) * den))
    # floating-point LDL of K/den for the pruning bounds
    Bf = [[float(K[a][b]) / den for b in range(n)] for a in range(n)]
    Lf = [[0.0] * n for _ in range(n)]
    Df = [0.0] * n
    for a in range(n):
        Lf[a][a] = 1.0
        for b in range(a):
            ssum = Bf[a][b] - sum(Lf[a][c] * Df[c] * Lf[b][c] for c in range(b))
            Lf[a][b] = ssum / Df[b]
        Df[a] = Bf[a][a] - sum(Lf[a][c] ** 2 * Df[c] for c in range(a))
    cf = _lower_solve([[Lf[a][b] if b <= a else 0.0 for b in range(n)] for a in range(n)],
                      [float(x) for x in lin])
    m = [0] * n
    res = []

    def rec(i, acc):
        if i < 0:
            v = sum(m[a] * K[a][b] * m[b] for a in range(n) for b in range(n)) \
                + sum(l[a] * m[a] for a in range(n))
            if v <= NB:
                res.append(tuple(m))
            return
        A = 0.0
        for b in range(i + 1, n):
            A += Lf[b][i] * m[b]
        T = float(Nmax) - acc
        disc = cf[i] * cf[i] + 4 * Df[i] * T
        if disc < 0:
            return
        r = math.sqrt(disc)
        if Df[i] == 0:
            return
        lo = (-cf[i] - r) / (2 * Df[i]) - A
        hi = (-cf[i] + r) / (2 * Df[i]) - A
        for x in range(int(math.floor(lo)) - 1, int(math.ceil(hi)) + 2):
            y = x + A
            val = acc + Df[i] * y * y + cf[i] * y
            if val <= float(Nmax) + 1e-9:
                m[i] = x
                rec(i - 1, val)

    rec(n - 1, 0.0)
    return res


def _int_vec(v):
    return all(x.denominator == 1 for x in v)


# --------------------------------------------------------------------------
# the unrefined series (1.1) with a choice of expansion at each vertex
# --------------------------------------------------------------------------

def _binom(a, j):
    """generalised binomial coefficient (a choose j) for a in Z, j >= 0"""
    r = F(1)
    for i in range(j):
        r *= (a - i)
    for i in range(1, j + 1):
        r /= i
    return r


def unrefined_series(tr, label=None, chamber=None, order=8, qmax=None, qmin=None):
    """Zhat_a(M_3;q) of (1.1), summed over l in 2MZ^s+a, with the expansion
    (z-1/z)^{2-d_v} at z_v -> 0 (chamber[v] = '+', the one used in (1.2)) or at
    z_v -> infinity (chamber[v] = '-'); the principal value of (1.1) is the
    average of the 2^s choices.  Returns {(q-exponent): coefficient}.
    """
    s = tr.s
    dt = tr.dtilde()
    lab = list(dt) if label is None else [F(x) for x in label]
    ch = dict(chamber) if chamber else {}
    q0 = -(3 * s + sum(tr.a)) / F(4)
    base = q0 - tr.quad(tr.Minv, lab) / 4
    if qmax is None:
        qmax = tr.psi() + order
    C = tr.C
    lin = [-x for x in lab]
    out = {}
    for n in lattice_points(C, lin, qmax - base):
        l = [sum(2 * tr.M[i][j] * n[j] for j in range(s)) + lab[i] for i in range(s)]
        qe = base + sum(n[i] * C[i][j] * n[j] for i in range(s) for j in range(s)) \
            - sum(lab[i] * n[i] for i in range(s))
        if qe > qmax:
            continue
        coef = F(1)
        for v in range(s):
            d = tr.deg[v]
            e = 2 - d
            if ch.get(v, '+') == '+':
                j = -(l[v] + d - 2) / 2
                if j.denominator != 1 or j < 0:
                    coef = F(0)
                    break
                coef *= (-1) ** (d + int(j)) * _binom(e, int(j))
            else:
                j = (l[v] + 2 - d) / 2
                if j.denominator != 1 or j < 0:
                    coef = F(0)
                    break
                coef *= (-1) ** int(j) * _binom(e, int(j))
        if coef:
            out[qe] = out.get(qe, F(0)) + coef
    return {k: v for k, v in out.items() if v}


def at_t1(ser):
    """the t = 1 specialisation of a {(q,t): c} series"""
    out = {}
    for (q, t), c in ser.items():
        out[q] = out.get(q, F(0)) + c
    return {k: v for k, v in out.items() if v}


# --------------------------------------------------------------------------
# topological data of the plumbing
# --------------------------------------------------------------------------

def invariant_factors(M):
    """the invariant factors of H_1 = Z^s / M Z^s (integer Smith normal form)"""
    A = [[int(x) for x in row] for row in M]
    n = len(A)
    m = len(A[0]) if n else 0
    r = c = 0
    while r < n and c < m:
        piv = None
        for i in range(r, n):
            for j in range(c, m):
                if A[i][j] and (piv is None or abs(A[i][j]) < abs(A[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None:
            break
        i, j = piv
        A[r], A[i] = A[i], A[r]
        for row in A:
            row[c], row[j] = row[j], row[c]
        done = False
        while not done:
            done = True
            for i2 in range(r + 1, n):
                if A[i2][c]:
                    q = A[i2][c] // A[r][c]
                    A[i2] = [x - q * y for x, y in zip(A[i2], A[r])]
                    done = False
            for j2 in range(c + 1, m):
                if A[r][j2]:
                    q = A[r][j2] // A[r][c]
                    for row in A:
                        row[j2] -= q * row[c]
                    done = False
            for i2 in range(r + 1, n):
                if A[i2][c]:
                    done = False
                    A[r], A[i2] = A[i2], A[r]
                    break
            for j2 in range(c + 1, m):
                if A[r][j2]:
                    done = False
                    for row in A:
                        row[c], row[j2] = row[j2], row[c]
                    break
        r += 1
        c += 1
    fac = []
    for i in range(min(r, n)):
        v = abs(A[i][i])
        if v > 1:
            fac.append(v)
    return fac
