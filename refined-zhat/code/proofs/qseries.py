"""Exact truncated q-series and plumbing-tree data for the seed checks (details B.3.3-B.3.6).

Objects (paper eq:kernel, eq:F, eq:cm; details B.3.3 "Open series"):
  R(w)      = (w/t;q)_inf/(qtw;q)_inf = sum_n (1/(qt^2);q)_n (qtw)^n/(q;q)_n,
  R(w)^-1   = (qtw;q)_inf/(w/t;q)_inf = sum_n (qt^2;q)_n (w/t)^n/(q;q)_n,
  Kt(x,y)   = Kt(0,y) F_{y/t}(x),  Kt(0,y) = (qy;q)_inf/(qty;q)_inf,
              F_A(x) = sum_n (1/t;q)_n (A;q)_n (qtx)^n/((q;q)_n (qtA;q)_n).
  Open series of a tree Gamma (det C = 1, C = -M) at a vertex v:
     Phi(Y) = sum_m [w^m](G(w) Kt(w_v,Y)) (qt)^{(dop~, C^-1 m)} q^{(m, C^-1 m)} Y^{(C^-1 m)_v},
     G(w) = prod_u (1-w_u) R(w_u)^{1-dop_u} prod_edges Kt(w_u,w_u'), dop = degree with 1 added at v,
     dop~ = dop - 2.
Every Taylor coefficient [Y^M] Phi is a finite sum (C^-1 has positive entries), so it can be
evaluated exactly at a rational (q,t), or as a truncated q-series with t fixed.
Scalars: Fraction, the class Mod (integer arithmetic modulo a prime) or the class Ser
(truncated q-series with tracked precision).
"""

from fractions import Fraction as Fr
import itertools


from fractions import Fraction as Fr
import itertools


# ---------------------------------------------------------------- scalars
class Mod:
    """Integers modulo a prime P (class attribute)."""
    P = 2**61 - 1
    __slots__ = ("v",)

    def __init__(self, v):
        if isinstance(v, Fr):
            v = v.numerator * pow(v.denominator, -1, Mod.P)
        self.v = v % Mod.P

    def _c(self, o):
        return o if isinstance(o, Mod) else Mod(o)

    def __add__(self, o): return Mod(self.v + self._c(o).v)
    __radd__ = __add__
    def __sub__(self, o): return Mod(self.v - self._c(o).v)
    def __rsub__(self, o): return Mod(self._c(o).v - self.v)
    def __mul__(self, o): return Mod(self.v * self._c(o).v)
    __rmul__ = __mul__
    def __neg__(self): return Mod(-self.v)
    def __truediv__(self, o):
        o = self._c(o)
        if o.v == 0:
            raise ZeroDivisionError("Mod division by zero")
        return Mod(self.v * pow(o.v, -1, Mod.P))
    def __rtruediv__(self, o): return self._c(o) / self
    def __pow__(self, e):
        return Mod(pow(self.v, e, Mod.P)) if e >= 0 else Mod(pow(pow(self.v, -1, Mod.P), -e, Mod.P))
    def __eq__(self, o): return self.v == self._c(o).v
    def __hash__(self): return hash(self.v)
    def __repr__(self): return "Mod(%d)" % self.v
    def iszero(self): return self.v == 0


class Ser:
    """Truncated Laurent series in q with exact (Fraction) coefficients and rigorous precision tracking.
    A Ser is (val, c, prec): coefficients of q^val, q^(val+1), ... in the list c; the series is known modulo q^prec
    (absolute precision; prec = INF for an exact finite polynomial). Every result is also truncated at the global cap
    Ser.PREC. ord() returns the valuation if it is below prec, else None (undetermined)."""
    PREC = 20
    INF = 10 ** 9
    __slots__ = ("val", "c", "prec")

    def __init__(self, val=0, c=None, prec=None):
        c = list(c or [])
        if prec is None:
            prec = Ser.INF
        prec = min(prec, Ser.PREC)
        i = 0
        while i < len(c) and c[i] == 0:
            i += 1
        c = c[i:]
        val += i
        n = prec - val
        c = c[:max(n, 0)]
        while c and c[-1] == 0:
            c.pop()
        if not c:
            val = prec
        self.val, self.c, self.prec = val, c, prec

    @staticmethod
    def const(x):
        return Ser(0, [Fr(x)])

    @staticmethod
    def mono(e, coef=1):
        return Ser(e, [Fr(coef)])

    def _c(self, o):
        return o if isinstance(o, Ser) else Ser.const(o)

    def iszero(self):
        return not self.c

    def __add__(self, o):
        o = self._c(o)
        prec = min(self.prec, o.prec)
        if not self.c:
            return Ser(o.val, o.c, prec)
        if not o.c:
            return Ser(self.val, self.c, prec)
        v = min(self.val, o.val)
        top = max(self.val + len(self.c), o.val + len(o.c))
        top = min(top, prec)
        n = top - v
        r = [Fr(0)] * max(n, 0)
        for x in (self, o):
            off = x.val - v
            for i, y in enumerate(x.c):
                if off + i < n:
                    r[off + i] += y
        return Ser(v, r, prec)
    __radd__ = __add__

    def __neg__(self):
        return Ser(self.val, [-x for x in self.c], self.prec)

    def __sub__(self, o): return self + (-self._c(o))
    def __rsub__(self, o): return self._c(o) + (-self)

    def __mul__(self, o):
        o = self._c(o)
        prec = min(self.val + o.prec if self.c or self.val < Ser.INF else Ser.INF,
                   o.val + self.prec if o.c or o.val < Ser.INF else Ser.INF)
        prec = min(prec, Ser.PREC)
        if not self.c or not o.c:
            return Ser(prec, [], prec)
        v = self.val + o.val
        top = min(self.val + len(self.c) + o.val + len(o.c) - 1, prec)
        n = top - v
        if n <= 0:
            return Ser(prec, [], prec)
        r = [Fr(0)] * n
        a, b = self.c, o.c
        for i in range(min(len(a), n)):
            ai = a[i]
            if ai == 0:
                continue
            for j in range(min(len(b), n - i)):
                r[i + j] += ai * b[j]
        return Ser(v, r, prec)
    __rmul__ = __mul__

    def inv(self):
        if not self.c:
            raise ZeroDivisionError("Ser inverse of zero (to this precision)")
        v = -self.val
        prec = Ser.PREC if self.prec >= Ser.INF else self.prec - 2 * self.val
        prec = min(prec, Ser.PREC)
        n = prec - v
        if n <= 0:
            return Ser(prec, [], prec)
        a = self.c
        r = [Fr(0)] * n
        r[0] = 1 / a[0]
        for k in range(1, n):
            s = Fr(0)
            for i in range(1, min(k, len(a) - 1) + 1):
                s += a[i] * r[k - i]
            r[k] = -s / a[0]
        return Ser(v, r, prec)

    def __truediv__(self, o):
        o = self._c(o)
        return self * o.inv()

    def __rtruediv__(self, o): return self._c(o) / self

    def __pow__(self, e):
        if e < 0:
            return self.inv() ** (-e)
        r = Ser.const(1)
        b = self
        while e:
            if e & 1:
                r = r * b
            b = b * b
            e >>= 1
        return r

    def ord(self):
        return self.val if self.c else None

    def __repr__(self):
        return "Ser(val=%d, prec=%d, %s)" % (self.val, self.prec, self.c[:4])


def qpow(q, e):
    """q**e for a scalar q; for Ser, q is Ser.mono(1) and we build the monomial directly."""
    if isinstance(q, Ser):
        return Ser.mono(e)
    return q ** e


class Ctx:
    """Scalar context: q, t (and helpers)."""

    def __init__(self, q, t):
        self.q, self.t = q, t
        self.one = q * 0 + 1 if not isinstance(q, Ser) else Ser.const(1)
        self.zero = self.one * 0

    def Q(self, e):
        return qpow(self.q, e)

    def poch(self, x, n):
        r = self.one
        for i in range(n):
            r = r * (1 - x * self.Q(i))
        return r

    def qbinom(self, n, k):
        if k < 0 or k > n:
            return self.zero
        return self.poch(self.Q(1), n) / (self.poch(self.Q(1), k) * self.poch(self.Q(1), n - k))


# ---------------------------------------------------------------- kernels and vertex factors
def kernel_table(ctx, D):
    """k[i][j] = [x^i y^j] Kt(x,y), 0 <= i,j <= D."""
    q, t = ctx.q, ctx.t
    qt = ctx.Q(1) * t
    pq = [ctx.poch(ctx.Q(1), n) for n in range(D + 1)]
    k = [[ctx.zero] * (D + 1) for _ in range(D + 1)]
    for i in range(D + 1):
        pref = ctx.poch(1 / t, i) * qt ** i / pq[i]
        # e_l = [y^l](y/t;q)_i = qbinom(i,l) q^{l(l-1)/2} (-1/t)^l
        e = [ctx.qbinom(i, l) * ctx.Q(l * (l - 1) // 2) * (-1 / t) ** l for l in range(i + 1)]
        g = [ctx.poch(ctx.Q(i) / t, n) * qt ** n / pq[n] for n in range(D + 1)]
        for j in range(D + 1):
            s = ctx.zero
            for l in range(min(i, j) + 1):
                s = s + e[l] * g[j - l]
            k[i][j] = pref * s
    return k


def R_series(ctx, D, power):
    """Coefficients of R(w)^power, power in {-2,-1,0,1}, through w^D."""
    q, t = ctx.q, ctx.t
    qt = ctx.Q(1) * t
    pq = [ctx.poch(ctx.Q(1), n) for n in range(D + 1)]
    r1 = [ctx.poch(1 / (ctx.Q(1) * t * t), n) * qt ** n / pq[n] for n in range(D + 1)]
    rm = [ctx.poch(ctx.Q(1) * t * t, n) * (1 / t) ** n / pq[n] for n in range(D + 1)]

    def mul(a, b):
        r = [ctx.zero] * (D + 1)
        for i in range(D + 1):
            for j in range(D + 1 - i):
                r[i + j] = r[i + j] + a[i] * b[j]
        return r
    if power == 0:
        return [ctx.one] + [ctx.zero] * D
    if power == 1:
        return r1
    if power == -1:
        return rm
    if power == -2:
        return mul(rm, rm)
    if power == 2:
        return mul(r1, r1)
    raise ValueError(power)


def vertex_series(ctx, D, power):
    """(1-w) R(w)^power through w^D."""
    r = R_series(ctx, D, power)
    return [r[0]] + [r[n] - r[n - 1] for n in range(1, D + 1)]


# ---------------------------------------------------------------- trees
def inverse_int(C):
    n = len(C)
    A = [[Fr(C[i][j]) for j in range(n)] + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [x / p for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    inv = [[A[i][n + j] for j in range(n)] for i in range(n)]
    return inv


def det_int(C):
    n = len(C)
    A = [[Fr(x) for x in row] for row in C]
    d = Fr(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            d = -d
        d *= A[col][col]
        for r in range(col + 1, n):
            f = A[r][col] / A[col][col]
            A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    return d


class Tree:
    def __init__(self, weights, edges):
        self.n = len(weights)
        self.w = list(weights)          # a_v (negative integers)
        self.edges = [tuple(e) for e in edges]
        self.nbr = [[] for _ in range(self.n)]
        for u, v in self.edges:
            self.nbr[u].append(v)
            self.nbr[v].append(u)
        self.C = [[0] * self.n for _ in range(self.n)]
        for v in range(self.n):
            self.C[v][v] = -self.w[v]
        for u, v in self.edges:
            self.C[u][v] = self.C[v][u] = -1
        self.det = det_int(self.C)
        self.Cinv = inverse_int(self.C)

    def deg(self, v):
        return len(self.nbr[v])


def leg_weights(alpha, beta):
    """Weights -e_1,...,-e_l of a leg of type alpha/beta = e_1 - 1/(e_2 - ...), e_i >= 2."""
    x = Fr(alpha, beta)
    out = []
    while True:
        e = -((-x.numerator) // x.denominator)  # ceil
        out.append(-e)
        if x == e:
            break
        x = 1 / (e - x)
    return out


def star(center_weight, legs):
    """legs: list of weight lists (read from the centre). Returns (Tree, list of leg vertex lists)."""
    w = [center_weight]
    edges = []
    legv = []
    for leg in legs:
        prev = 0
        vs = []
        for a in leg:
            w.append(a)
            idx = len(w) - 1
            edges.append((prev, idx))
            prev = idx
            vs.append(idx)
        legv.append(vs)
    return Tree(w, edges), legv


def torus_data(r, s):
    """r', s' with r's + rs' = rs - 1, 0<r'<r, 0<s'<s."""
    for rp in range(1, r):
        if (r * s - 1 - rp * s) % r == 0:
            sp = (r * s - 1 - rp * s) // r
            if 0 < sp < s:
                return rp, sp
    raise ValueError


def gamma_flat(r, s, mirror):
    """(Tree, open vertex) of B.3.3(ii): (Gamma_0, z) or (Gamma^-_1, e)."""
    rp, sp = torus_data(r, s)
    if not mirror:
        T, legs = star(-1, [leg_weights(r, rp), leg_weights(s, sp)])
        return T, 0
    T, legs = star(-2, [leg_weights(r, r - rp), leg_weights(s, s - sp), [-2] * (r * s - 2)])
    return T, legs[2][-1]


# ---------------------------------------------------------------- open series
def open_series(ctx, T, v, Mmax, verbose=False, qcut=None):
    """Taylor coefficients [Y^M] Phi_{T,v}(Y), M = 0..Mmax (list of scalars).
    qcut: if given (truncated q-series), lattice points with exponent Q(m) = (m,C^-1 m) + (dt,C^-1 m) >= qcut are
    skipped; this is valid because Q is nondecreasing in every coordinate when Q(e_u) >= 0 for all u (asserted)."""
    assert T.det == 1
    n = T.n
    Ci = [[int(x) for x in row] for row in T.Cinv]
    assert all(Fr(Ci[i][j]) == T.Cinv[i][j] for i in range(n) for j in range(n))
    row = Ci[v]
    dop = [T.deg(u) + (1 if u == v else 0) for u in range(n)]
    dt = [d - 2 for d in dop]
    Dmax = max(Mmax // row[u] for u in range(n)) if Mmax > 0 else 0
    D = max(Dmax, Mmax) + 1
    k = kernel_table(ctx, D)
    Vs = {}
    for u in range(n):
        p = 1 - dop[u]
        if p not in Vs:
            Vs[p] = vertex_series(ctx, D, p)
    V = [Vs[1 - dop[u]] for u in range(n)]
    # root the tree at v
    parent = [None] * n
    order = []
    stack = [v]
    seen = {v}
    while stack:
        u = stack.pop()
        order.append(u)
        for x in T.nbr[u]:
            if x not in seen:
                seen.add(x)
                parent[x] = u
                stack.append(x)
    children = [[x for x in T.nbr[u] if parent[x] == u] for u in range(n)]
    sub = [None] * n
    for u in reversed(order):
        sub[u] = [u] + [y for c in children[u] for y in sub[c]]
    memo = {}

    def polymul(a, b, deg):
        r = [ctx.zero] * (deg + 1)
        for i in range(min(len(a), deg + 1)):
            if a[i] == 0 if not isinstance(a[i], Ser) else a[i].iszero():
                continue
            for j in range(min(len(b), deg + 1 - i)):
                r[i + j] = r[i + j] + a[i] * b[j]
        return r

    def Q_of(u, m):
        mu = m[u]
        Q = V[u][:mu + 1]
        for c in children[u]:
            Q = polymul(Q, P_of(c, m, mu), mu)
        return Q

    def P_of(u, m, jmax):
        key = (u, tuple(m[x] for x in sub[u]), jmax)
        if key in memo:
            return memo[key]
        mu = m[u]
        Q = Q_of(u, m)
        P = []
        for j in range(jmax + 1):
            s = ctx.zero
            for i in range(mu + 1):
                s = s + k[i][j] * Q[mu - i]
            P.append(s)
        memo[key] = P
        return P

    Phi = [ctx.zero] * (Mmax + 1)
    qt = ctx.Q(1) * ctx.t
    count = 0
    m = [0] * n

    if qcut is not None:
        for u in range(n):
            assert Ci[u][u] + sum(Ci[u][b] * dt[b] for b in range(n)) >= 0, "Q(e_u) < 0: pruning invalid"
    Cmv = [0] * n

    def Qval():
        return sum((m[a] + dt[a]) * Cmv[a] for a in range(n))

    def rec(idx, budget):
        nonlocal count
        if qcut is not None and Qval() >= qcut:
            return
        if idx == n:
            Cm = list(Cmv)
            yv = Cm[v]
            quad = sum(m[a] * Cm[a] for a in range(n))
            lin = sum(dt[a] * Cm[a] for a in range(n))
            wgt = ctx.Q(quad) * (qt ** lin if lin >= 0 else 1 / qt ** (-lin))
            Q = Q_of(v, m)
            mv = m[v]
            for j in range(Mmax - yv + 1):
                s = ctx.zero
                for i in range(mv + 1):
                    s = s + k[i][j] * Q[mv - i]
                Phi[yv + j] = Phi[yv + j] + wgt * s
            count += 1
            return
        u = idx
        x = 0
        while row[u] * x <= budget:
            m[u] = x
            rec(idx + 1, budget - row[u] * x)
            x += 1
            for a in range(n):
                Cmv[a] += Ci[a][u]
        for a in range(n):
            Cmv[a] -= Ci[a][u] * x
        m[u] = 0

    rec(0, Mmax)
    if verbose:
        print("   open series: %d vertices, %d lattice points, Y^0..Y^%d" % (n, count, Mmax))
    return Phi


# ---------------------------------------------------------------- Harish-Chandra and Bailey
def F_coef(ctx, A, k):
    t = ctx.t
    qt = ctx.Q(1) * t
    return ctx.poch(1 / t, k) * ctx.poch(A, k) * qt ** k / (ctx.poch(ctx.Q(1), k) * ctx.poch(qt * A, k))


def hc_components(ctx, Phi, A):
    """c_n with Phi = sum_n c_n Y^n F_{Aq^{2n}}(Y)."""
    c = []
    for n in range(len(Phi)):
        s = Phi[n]
        for j in range(n):
            s = s - c[j] * F_coef(ctx, A * ctx.Q(2 * j), n - j)
        c.append(s)
    return c


def seed_from_c(ctx, c, A):
    """alpha of eq:seedalpha (with c_0 normalised) and its Bailey partner beta relative to a = At."""
    a = A * ctx.t
    q = ctx.q
    alpha = []
    for n in range(len(c)):
        x = (-1) ** n * ctx.Q(n * (n - 1) // 2) * (c[n] / c[0]) * ctx.poch(a * ctx.Q(1), 2 * n) / (
            ctx.poch(A * ctx.Q(n), n) * ctx.poch(ctx.Q(1) * ctx.t, n))
        alpha.append(x)
    beta = []
    for m in range(len(c)):
        s = ctx.zero
        for n in range(m + 1):
            s = s + alpha[n] / (ctx.poch(ctx.Q(1), m - n) * ctx.poch(a * ctx.Q(1), m + n))
        beta.append(s)
    return alpha, beta


def taylor_from_beta(ctx, beta, A, Mmax):
    """C.3: [Y^M] sum c_n Y^n F_{Aq^{2n}} = sum_j q^j (q^-M)_j (Aq^M)_j (qt)_j beta_j/(q)_j."""
    qt = ctx.Q(1) * ctx.t
    out = []
    for M in range(Mmax + 1):
        s = ctx.zero
        for j in range(M + 1):
            s = s + ctx.Q(j) * ctx.poch(ctx.Q(-M), j) * ctx.poch(A * ctx.Q(M), j) * ctx.poch(qt, j) * beta[j] / ctx.poch(ctx.Q(1), j)
        out.append(s)
    return out


def chain_step(ctx, beta, a):
    """eq:chain: beta'_m = sum_r a^r q^{r^2} beta_r/(q)_{m-r}."""
    return [sum((a ** r * ctx.Q(r * r) * beta[r] / ctx.poch(ctx.Q(1), m - r) for r in range(m + 1)), ctx.zero)
            for m in range(len(beta))]


def claimed_minus_seed(ctx, Mmax):
    """sum_r q^{2r^2}/((q)_{m-r}(q)_{2r})."""
    return [sum((ctx.Q(2 * r * r) / (ctx.poch(ctx.Q(1), m - r) * ctx.poch(ctx.Q(1), 2 * r)) for r in range(m + 1)), ctx.zero)
            for m in range(Mmax + 1)]
