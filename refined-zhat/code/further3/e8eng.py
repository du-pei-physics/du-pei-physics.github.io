"""An independent engine for the one-chamber series of a negative-definite
plumbing tree, from the definition of the paper (1.2)-(1.5) and (3.1)-(3.2).

Two routes, both exact (modular arithmetic modulo primes below 2^27, so that
numpy int64 convolutions cannot overflow):

  S_numeric(tree, t, p, N)  the (q,t)-series at a numerical value of t,
                            truncated at q^N; the coefficient of q^N can be
                            reconstructed exactly by CRT over three primes;
  L_S(tree, N)              the same series as a Laurent polynomial in t with
                            q-order N, {t_power: array over q}, exact integers
                            (set the module variable LMAX to a modulus to keep
                            the coefficients bounded; see reduced_l()).

Nothing here is read from a table: the trees are plumbings, and the closed
forms P235 and P237 of the paper are used only as the objects of comparison.
"""
import sys, json, math, time
from fractions import Fraction
import numpy as np

LMAX = None

T0 = time.time()

# ----------------------------------------------------------------------------
# number theory: primality and primes just below a bound
# ----------------------------------------------------------------------------
def _mr(n, a):
    d = n - 1; r = 0
    while d % 2 == 0:
        d //= 2; r += 1
    x = pow(a, d, n)
    if x == 1 or x == n - 1: return True
    for _ in range(r - 1):
        x = x * x % n
        if x == n - 1: return True
    return False

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    return all(_mr(n, a) for a in (2,3,5,7,11,13,17,19,23,29,31,37))

def primes_below(x, count):
    out = []
    n = x - 1
    if n % 2 == 0: n -= 1
    while len(out) < count:
        if is_prime(n): out.append(n)
        n -= 2
    return out

# primes for the main (fast) computations: p < 2^27 so that a full
# length-(K+1) convolution of residues has sum < 2^63.
PRIMES = primes_below(2**27, 6)
PMOD   = (1 << 61) - 1          # the prime used for the reported "mod p" values

# ----------------------------------------------------------------------------
# exact integer linear algebra (Fractions), sizes are tiny
# ----------------------------------------------------------------------------
def det_int(A):
    n = len(A)
    M = [[Fraction(x) for x in row] for row in A]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for r in range(i, n):
            if M[r][i] != 0:
                piv = r; break
        if piv is None: return 0
        if piv != i:
            M[i], M[piv] = M[piv], M[i]; det = -det
        det *= M[i][i]
        inv = M[i][i]
        for r in range(i+1, n):
            f = M[r][i] / inv
            if f:
                for c in range(i, n):
                    M[r][c] -= f * M[i][c]
    return det

def inv_int(A):
    """exact inverse of an integer matrix; asserts the inverse is integral"""
    n = len(A)
    M = [[Fraction(x) for x in row] + [Fraction(1) if i == j else Fraction(0)
          for j in range(n)] for i, row in enumerate(A)]
    for i in range(n):
        piv = None
        for r in range(i, n):
            if M[r][i] != 0:
                piv = r; break
        assert piv is not None
        M[i], M[piv] = M[piv], M[i]
        pv = M[i][i]
        M[i] = [x / pv for x in M[i]]
        for r in range(n):
            if r != i and M[r][i] != 0:
                f = M[r][i]
                M[r] = [a - f*b for a, b in zip(M[r], M[i])]
    out = [[M[i][n+j] for j in range(n)] for i in range(n)]
    for row in out:
        for x in row:
            assert x.denominator == 1, "C^{-1} not integral"
    return [[int(x) for x in row] for row in out]

# ----------------------------------------------------------------------------
# plumbing tree data
# ----------------------------------------------------------------------------
class Tree(object):
    def __init__(self, name, a, edges):
        self.name = name
        self.a = list(a)
        self.edges = [tuple(e) for e in edges]
        s = self.s = len(a)
        d = [0]*s
        for (u, v) in self.edges:
            d[u] += 1; d[v] += 1
        self.deg = d
        C = [[0]*s for _ in range(s)]
        for v in range(s):
            C[v][v] = -a[v]
        for (u, v) in self.edges:
            C[u][v] = C[v][u] = -1
        self.C = C
        self.detC = det_int(C)
        self.Cinv = inv_int(C)
        dt = [d[v]-2 for v in range(s)]
        self.lam = [sum(self.Cinv[i][j]*dt[j] for j in range(s)) for i in range(s)]
        # root = a vertex of maximal degree (the centre for our trees)
        self.root = max(range(s), key=lambda v: d[v])
        # adjacency / children / bfs order
        adj = [[] for _ in range(s)]
        for (u, v) in self.edges:
            adj[u].append(v); adj[v].append(u)
        self.adj = adj
        par = [-1]*s; order = [self.root]; seen = {self.root}
        i = 0
        while i < len(order):
            v = order[i]; i += 1
            for w in adj[v]:
                if w not in seen:
                    seen.add(w); par[w] = v; order.append(w)
        self.parent = par
        self.order = order              # bfs from root
        self.children = [[] for _ in range(s)]
        for v in range(s):
            if v != self.root:
                self.children[par[v]].append(v)
        # maximum possible m_v among the terms that can contribute
        oneC1 = sum(-a[v] - d[v] for v in range(s))       # (1, C 1)
        self.oneC1 = oneC1
        self.maxlam = max(abs(x) for x in self.lam)

    def Q(self, m):
        s = self.s
        return sum(m[i]*self.Cinv[i][j]*m[j] for i in range(s) for j in range(s))

    def weight_exp(self, m):
        """q-exponent (m,C^{-1}m) + (dt,C^{-1}m) of the term indexed by m"""
        return self.Q(m) + sum(self.lam[i]*m[i] for i in range(self.s))

    def caps(self, N):
        """coordinate bounds: every m with q-exponent <= N satisfies m_v <= caps[v]"""
        ml = self.maxlam
        S = 1
        while S*S//self.oneC1 - ml*S <= N:
            S += 1
        Qmax = N + ml*S + 2
        return [int(math.isqrt(Qmax // self.Cinv[v][v])) + 1 for v in range(self.s)]

    def relevant_m(self, N):
        """all m >= 0 with q-exponent <= N (pruned DFS), sorted"""
        s = self.s
        caps = self.caps(N)
        ml = self.maxlam
        out = []
        m = [0]*s
        suf = [0]*(s+1)
        for v in range(s-1, -1, -1):
            suf[v] = suf[v+1] + caps[v]
        Ci = self.Cinv; lam = self.lam
        def rec(i, acc):
            if i == s:
                if acc <= N:
                    out.append((acc, tuple(m)))
                return
            # adding coordinates j>=i can lower acc by at most ml*suf[i]
            if acc - ml*suf[i] > N:
                return
            row = Ci[i]
            for t in range(caps[i]+1):
                inc = row[i]*t*t + lam[i]*t
                for j in range(i):
                    if m[j]:
                        inc += 2*row[j]*t*m[j]
                if acc + inc - (N + ml*(suf[i+1])) > 0 and t > 0 and inc > 0:
                    # still allow: further coordinates could reduce acc
                    pass
                m[i] = t
                rec(i+1, acc+inc)
            m[i] = 0
        rec(0, 0)
        out.sort()
        return out, caps

# ----------------------------------------------------------------------------
# q-series over F_p : numpy int64 arrays of length K+1 (coefficient of q^j)
# all array entries are kept in [0,p); p < 2^27 so that np.convolve of two
# residue arrays of length <= 601 cannot overflow int64.
# ----------------------------------------------------------------------------
def zero(K): return np.zeros(K+1, dtype=np.int64)
def unit(K):
    a = zero(K); a[0] = 1; return a
def amul(a, b, p, K):
    """product truncated at q^K, exploiting leading/trailing zeros"""
    if a is None or b is None: return None
    ia = np.flatnonzero(a); ib = np.flatnonzero(b)
    if len(ia) == 0 or len(ib) == 0: return None
    la = int(ia[0]); lb = int(ib[0])
    if la + lb > K: return None
    sa = a[la:int(ia[-1])+1]; sb = b[lb:int(ib[-1])+1]
    c = np.convolve(sa, sb) % p
    n = min(len(c), K+1-la-lb)
    out = np.zeros(K+1, dtype=np.int64)
    out[la+lb:la+lb+n] = c[:n]
    return out
def ascal(a, s, p, K):
    if a is None or s % p == 0: return None
    return (a * (s % p)) % p
def aadd(a, b, p, K):
    if a is None: return b
    if b is None: return a
    return (a + b) % p
def ashiftq(a, s, K):
    """multiply by q^s"""
    if a is None or s > K: return None
    out = zero(K)
    if s == 0:
        out[:] = a
    else:
        out[s:] = a[:K+1-s]
    return out

def inv1m(k, p, K):
    a = zero(K)
    a[::k] = 1
    return a

def qpoch_inv(m, p, K):
    """1/(q;q)_m"""
    a = unit(K)
    for i in range(1, m+1):
        a = amul(a, inv1m(i, p, K), p, K)
    return a

def qpoch_poly(m, p, K):
    """(q;q)_m as a polynomial"""
    a = zero(K); a[0] = 1
    for i in range(1, m+1):
        b = zero(K); b[0] = 1
        if i <= K: b[i] = p-1
        a = amul(a, b, p, K)
    return a

# ----------------------------------------------------------------------------
# R(w) = (w/t;q)_inf / (q t w;q)_inf   as a w-graded series in w (mod p, fixed t)
# ----------------------------------------------------------------------------
def R_series(t, p, K, D):
    """list over w-degree k<=D of q-series arrays"""
    tinv = pow(t % p, p-2, p)
    R = []
    for k in range(D+1):
        acc = None
        for n in range(k+1):
            # (-1)^n t^{-n} q^{n(n-1)/2}  *  (qt)^{k-n} / ((q;q)_n (q;q)_{k-n})
            c = amul(qpoch_inv(n, p, K), qpoch_inv(k-n, p, K), p, K)
            s = (-1)**n * pow(tinv, n, p) * pow(t % p, k-n, p)
            c = ascal(c, s, p, K)
            c = ashiftq(c, n*(n-1)//2 + (k-n), K)
            acc = aadd(acc, c, p, K)
        R.append(acc if acc is not None else zero(K))
    return R

def R_series_direct(t, p, K, D):
    """(w/t;q)_inf * 1/(qtw;q)_inf , built by multiplying the individual factors
    (1 - q^n w/t) and 1/(1 - q^{n+1} t w) -- independent of the coefficient
    formula used in R_series"""
    tp = t % p
    tinv = pow(tp, p-2, p)
    # A = (w/t;q)_inf = prod_{n>=0} (1 - q^n w/t)
    A = [unit(K)]
    for n in range(0, K+1):
        new = [None]*(len(A)+1)
        for k, a in enumerate(A):
            if a is None: continue
            new[k] = aadd(new[k], a, p, K)
            c = ashiftq(ascal(a, (-tinv) % p, p, K), n, K)
            new[k+1] = aadd(new[k+1], c, p, K)
        A = new[:D+1]
    while len(A) < D+1: A.append(None)
    # B = 1/(qtw;q)_inf = prod_{n>=1} sum_{m>=0} (q^n t w)^m
    B = [unit(K)]
    for n in range(1, K+1):
        new = [None]*(D+1)
        for k in range(D+1):
            if k >= len(B) or B[k] is None: continue
            mm = 0
            while k+mm <= D:
                sh = n*mm
                if sh > K: break
                cc = ascal(ashiftq(B[k], sh, K), pow(tp, mm, p), p, K)
                new[k+mm] = aadd(new[k+mm], cc, p, K)
                mm += 1
        B = [x if x is not None else None for x in new]
    return wmul([a if a is not None else zero(K) for a in A],
                [b if b is not None else zero(K) for b in B], p, K, D)

def wmul(A, B, p, K, D):
    """product of two w-graded series, truncated at w-degree D"""
    out = [None]*(min(D, len(A)+len(B)-2)+1)
    for i, a in enumerate(A):
        if a is None or i > D: break
        for j, b in enumerate(B):
            if i+j > D: break
            if b is None: continue
            out[i+j] = aadd(out[i+j], amul(a, b, p, K), p, K)
    return [o if o is not None else zero(K) for o in out]

def winv(A, p, K, D):
    """inverse of a w-graded series with A[0]=1 (as a q-series: 1/(unit))"""
    assert A[0] is not None and A[0][0] % p == 1
    R = [None]*(D+1)
    R[0] = unit(K)
    for n in range(1, D+1):
        acc = None
        for i in range(1, min(n, len(A)-1)+1):
            if A[i] is None: continue
            acc = aadd(acc, amul(A[i], R[n-i], p, K), p, K)
        R[n] = None if acc is None else ((p - acc) % p)
    return [r if r is not None else zero(K) for r in R]

def phi_vertex(t, p, K, D, deg_v):
    """(1-w) R(w)^{1-d_v}  for d_v = deg_v, as w-graded series (w-degree<=D)"""
    e = 1 - deg_v
    if e == 0:
        Rinv = None
        base = [None]*(D+1); base[0] = unit(K)
    else:
        R = R_series(t, p, K, D+1)
        Ri = winv(R, p, K, D+1)
        if e == -1:
            base = Ri
        elif e == -2:
            base = wmul(Ri, Ri, p, K, D+1)
        else:
            raise ValueError
    # multiply by (1-w)
    out = [None]*(D+1)
    for k in range(D+1):
        acc = base[k] if k < len(base) else None
        if k >= 1:
            prev = base[k-1]
            if prev is not None:
                acc = aadd(acc, (p - prev) % p, p, K)
        out[k] = acc
    return [o if o is not None else zero(K) for o in out]

# ----------------------------------------------------------------------------
# K(x,y) as a bivariate series: dict (i,j) -> q-series array
# K = (qt;q)_inf (qxy;q)_inf / ((qtx;q)_inf (qty;q)_inf)
#     * sum_{n>=0} (x/t;q)_n (y/t;q)_n / ((q;q)_n (qxy;q)_n) (qt)^n
# ----------------------------------------------------------------------------
_QP_CACHE = {}
def qpoch_inv_c(j, p, K):
    key = (j, p, K)
    v = _QP_CACHE.get(key)
    if v is None:
        v = qpoch_inv(j, p, K)
        _QP_CACHE[key] = v
    return v

def K_series(t, p, K, Du, Dv):
    """K(x,y) mod p, coefficients of x^i y^j for i<=Du, j<=Dv, q-order<=K"""
    tp = t % p
    tinv = pow(tp, p-2, p)
    # (qt;q)_inf  (a q-series)
    Aqt = unit(K)
    for i in range(1, K+1):
        f = zero(K); f[0] = 1
        f[i] = (p - tp) % p
        Aqt = amul(Aqt, f, p, K)
    # (qxy;q)_inf : coefficient of (xy)^m is (-1)^m q^{m(m+1)/2}/(q;q)_m
    Axy = []
    for m in range(min(Du,Dv)+1):
        c = ascal(qpoch_inv_c(m, p, K), (-1)**m, p, K)
        Axy.append(ashiftq(c, m*(m+1)//2, K))
    # 1/(qtx;q)_inf : coefficient of x^a is (qt)^a/(q;q)_a
    Xinf = []
    for a in range(Du+1):
        Xinf.append(ashiftq(ascal(qpoch_inv_c(a, p, K), pow(tp, a, p), p, K), a, K))
    Yinf = []
    for b in range(Dv+1):
        Yinf.append(ashiftq(ascal(qpoch_inv_c(b, p, K), pow(tp, b, p), p, K), b, K))
    # prefactor
    Pref = {}
    for m in range(len(Axy)):
        if Axy[m] is None: continue
        base = amul(Aqt, Axy[m], p, K)
        for a in range(Du+1-m):
            if Xinf[a] is None: continue
            c1 = amul(base, Xinf[a], p, K)
            for b in range(Dv+1-m):
                if Yinf[b] is None: continue
                c = amul(c1, Yinf[b], p, K)
                if c is None: continue
                key = (a+m, b+m)
                Pref[key] = aadd(Pref.get(key), c, p, K)
    # sum part: sum_n (qt)^n/(q;q)_n (x/t;q)_n (y/t;q)_n / (qxy;q)_n
    Sum = {}
    DX = max(Du, Dv)
    Xs = [unit(K)] + [zero(K)]*DX
    Zs = [unit(K)]
    base = unit(K)                     # (qt)^n/(q;q)_n
    for n in range(0, K+1):
        if n > 0:
            # update base: * qt/(1-q^n)
            b2 = ashiftq(ascal(base, tp, p, K), 1, K)
            base = amul(b2, inv1m(n, p, K), p, K)
            # update Xs: * (1 - q^{n-1} x/t)
            f = ashiftq(ascal(unit(K), (-tinv) % p, p, K), n-1, K)
            newX = list(Xs) + [None]
            for i in range(1, DX+1):
                if Xs[i-1] is None: continue
                newX[i] = aadd(newX[i] if i < len(Xs) else None,
                               amul(Xs[i-1], f, p, K), p, K)
            Xs = [x if x is not None else zero(K) for x in newX[:DX+1]]
            while len(Xs) < DX+1: Xs.append(zero(K))
            # update Zs: 1/(qxy;q)_n = 1/(qxy;q)_{n-1} * 1/(1-q^n xy)
            newZ = [None]*(min(Du,Dv)+1)
            for d in range(len(newZ)):
                acc = None
                m = 0
                while d-m >= 0:
                    sh = n*m
                    if sh > K: break
                    if d-m < len(Zs) and Zs[d-m] is not None:
                        acc = aadd(acc, ashiftq(Zs[d-m], sh, K), p, K)
                    m += 1
                newZ[d] = acc
            Zs = [z if z is not None else zero(K) for z in newZ]
        # combine, folding base into Zs
        Zb = [amul(z, base, p, K) if z is not None else None for z in Zs]
        # V[i][j] = Xs[i]*Xs[j]  (independent of d)
        V = {}
        for i in range(min(n, Du)+1):
            if Xs[i] is None: continue
            for j in range(min(n, Dv)+1):
                if Xs[j] is None: continue
                c = (V.get((j,i)) if (j,i) in V else amul(Xs[i], Xs[j], p, K))
                if c is not None:
                    V[(i,j)] = c
        for (i,j), c0 in V.items():
            dmax = min(len(Zb)-1, Du-i, Dv-j)
            for d in range(dmax+1):
                zb = Zb[d]
                if zb is None: continue
                c = amul(c0, zb, p, K)
                if c is None: continue
                key = (i+d, j+d)
                Sum[key] = aadd(Sum.get(key), c, p, K)
    # product
    out = {}
    for (i1,j1), c1 in Pref.items():
        for (i2,j2), c2 in Sum.items():
            if i1+i2 > Du or j1+j2 > Dv: continue
            c = amul(c1, c2, p, K)
            if c is None: continue
            key = (i1+i2, j1+j2)
            out[key] = aadd(out.get(key), c, p, K)
    return {k: v for k, v in out.items() if v is not None and v.any()}

# ----------------------------------------------------------------------------
# c_m : coefficient of prod w_v^{m_v} in
#   F(w) = prod_v (1-w_v) R(w_v)^{1-d_v} * prod_{edges} K(w_u,w_v)
# computed with a bottom-up dynamic programme on the tree, at fixed t mod p,
# truncated at q-order K.
# ----------------------------------------------------------------------------
def c_series(tree, m, phis, kappas, p, K):
    s = tree.s; root = tree.root
    KK = K
    def tr(a):
        if a is None: return None
        if len(a) > KK+1: return a[:KK+1]
        return a
    G = {}
    for v in reversed(tree.order):
        if v == root: continue
        pv = tree.parent[v]
        mv = m[v]
        # H[s] = sum over children-index assignments with total s of prod G_c(i_c)
        H = [None]*(mv+1); H[0] = unit(KK)
        for c in tree.children[v]:
            Gc = G[c]
            new = [None]*(mv+1)
            for s0 in range(mv+1):
                a = H[s0]
                if a is None: continue
                for i in range(min(len(Gc), mv+1-s0)):
                    b = Gc[i]
                    if b is None: continue
                    new[s0+i] = aadd(new[s0+i], amul(a, b, p, KK), p, KK)
            H = new
        phv = [tr(x) for x in phis[v]]
        fl = []
        for j in range(mv+1):
            acc = None
            for s0 in range(mv-j+1):
                k = mv-j-s0
                if k >= len(phv) or phv[k] is None or H[s0] is None: continue
                acc = aadd(acc, amul(phv[k], H[s0], p, KK), p, KK)
            fl.append(acc if acc is not None else zero(KK))
        mp = m[pv]
        kappa = kappas[v]
        Gl = []
        for i in range(mp+1):
            acc = None
            for j in range(mv+1):
                kap = kappa.get((i, j))
                if kap is None: continue
                acc = aadd(acc, amul(tr(kap), fl[j], p, KK), p, KK)
            Gl.append(acc if acc is not None else zero(KK))
        G[v] = Gl
    # root
    mv = m[root]
    H = [None]*(mv+1); H[0] = unit(KK)
    for c in tree.children[root]:
        Gc = G[c]
        new = [None]*(mv+1)
        for s0 in range(mv+1):
            a = H[s0]
            if a is None: continue
            for i in range(min(len(Gc), mv+1-s0)):
                b = Gc[i]
                if b is None: continue
                new[s0+i] = aadd(new[s0+i], amul(a, b, p, KK), p, KK)
        H = new
    phv = [tr(x) for x in phis[root]]
    acc = None
    for s0 in range(mv+1):
        k = mv-s0
        if k >= len(phv) or phv[k] is None or H[s0] is None: continue
        acc = aadd(acc, amul(phv[k], H[s0], p, KK), p, KK)
    return acc if acc is not None else zero(KK)

def build_factors(tree, t, p, N, threedee=False):
    caps = tree.caps(N)
    phis = [phi_vertex(t, p, N, caps[v], tree.deg[v]) for v in range(tree.s)]
    kappas = {}
    for v in range(tree.s):
        if v == tree.root: continue
        pv = tree.parent[v]
        kappas[v] = K_series(t, p, N, caps[pv], caps[v])
    return phis, kappas, caps

def S_numeric(tree, t, p, N, mr=None, dump=None):
    """coefficients of q^0..q^N of S(q,t) mod p, as a list of ints"""
    if mr is None:
        mr, caps = tree.relevant_m(N)
    phis, kappas, caps = build_factors(tree, t, p, N)
    S = np.zeros(N+1, dtype=np.int64)
    for (L0, m) in mr:
        Kneed = N - L0
        c = c_series(tree, m, phis, kappas, p, Kneed)
        if c is None: continue
        lw = sum(tree.lam[i]*m[i] for i in range(tree.s))
        if lw:
            c = ascal(c, pow(t % p, lw, p), p, Kneed)
        S[L0:L0+Kneed+1] = (S[L0:L0+Kneed+1] + c[:Kneed+1]) % p
        if dump is not None:
            dump[m] = [int(x) for x in c[:Kneed+1]]
    return [int(x) for x in S], (phis, kappas, caps)

# ----------------------------------------------------------------------------
# the closed formulas (mod p)
# ----------------------------------------------------------------------------
def P_formula(t, p, N, which):
    """which='235': sum (-1)^n q^{n(3n-1)/2} t^{-n} (qt;q)_n/(q;q)_{2n}
       which='235b': the same with q^{n(3n+1)/2}
       which='237': sum (-1)^n q^{n(n+1)/2} (qt;q)_n/(q;q)_{2n}"""
    tinv = pow(t % p, p-2, p)
    S = zero(N)
    n = 0
    while True:
        if which == '235':
            e = n*(3*n-1)//2
        elif which == '235b':
            e = n*(3*n+1)//2
        else:
            e = n*(n+1)//2
        if e > N: break
        c = unit(N)
        for i in range(1, n+1):
            f = zero(N); f[0] = 1
            if i <= N: f[i] = (p - t) % p
            c = amul(c, f, p, N)
        for i in range(1, 2*n+1):
            c = amul(c, inv1m(i, p, N), p, N)
        sgn = (-1)**n
        pw = pow(tinv, n, p) if which != '237' else 1
        c = ascal(c, (sgn * pw) % p, p, N)
        c = ashiftq(c, e, N)
        if c is not None:
            S = (S + c) % p
        n += 1
    return [int(x) for x in S]


# ============================================================================
#                              SELF-TESTS
# ============================================================================
RESULTS = {}
def check(name, ok, extra=""):
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))
    RESULTS[name] = bool(ok)
    return ok

def bmul(A, B, p, K, D):
    """generic bivariate (x,y) q-series multiplication, degrees <= D"""
    out = {}
    for (i1,j1), c1 in A.items():
        for (i2,j2), c2 in B.items():
            if i1+i2 > D or j1+j2 > D: continue
            c = amul(c1, c2, p, K)
            if c is None: continue
            key = (i1+i2, j1+j2)
            out[key] = aadd(out.get(key), c, p, K)
    return {k: v for k, v in out.items() if v is not None and v.any()}

def badd(A, B, p, K):
    out = dict(A)
    for k, v in B.items():
        out[k] = aadd(out.get(k), v, p, K)
    return {k: v for k, v in out.items() if v is not None and v.any()}

def K_series_direct(t, p, K, D):
    """K(x,y) built literally from the defining products and the defining sum:
       (qt;q)_inf (qxy;q)_inf / ((qtx;q)_inf (qty;q)_inf)
         * sum_{n>=0} (x/t;q)_n (y/t;q)_n /((q;q)_n (qxy;q)_n) (qt)^n
       Every product is expanded factor by factor, and every bivariate
       multiplication is done with the generic multiplier bmul (no use of the
       closed-form coefficient formulas or of the rearranged loops of K_series)."""
    tp = t % p
    tinv = pow(tp, p-2, p)
    one = unit(K)
    A = {(0,0): one}
    for i in range(1, K+1):                       # (qt;q)_inf
        f = {(0,0): one}
        g = {(0,0): ascal(ashiftq(one, i, K), (-tp) % p, p, K)}
        A = bmul(A, badd(f, g, p, K), p, K, D)
    B = {(0,0): one}
    for i in range(1, K+1):                       # (qxy;q)_inf
        f = {(0,0): one}
        g = {(1,1): ascal(ashiftq(one, i, K), -1, p, K)}
        B = bmul(B, badd(f, g, p, K), p, K, D)
    C = {(0,0): one}
    for i in range(1, K+1):                       # 1/((qtx;q)_inf (qty;q)_inf)
        for (a, b) in ((1,0), (0,1)):
            fac = {}
            m = 0
            while a*m <= D and b*m <= D and i*m <= K:
                fac[(a*m, b*m)] = ascal(ashiftq(one, i*m, K), pow(tp, m, p), p, K)
                m += 1
            C = bmul(C, fac, p, K, D)
    Sm = {}
    for n in range(0, K+1):
        P = {(0,0): one}
        for i in range(n):                        # (x/t;q)_n
            f = {(0,0): one}
            g = {(1,0): ascal(ashiftq(one, i, K), (-tinv) % p, p, K)}
            P = bmul(P, badd(f, g, p, K), p, K, D)
        Q = {(0,0): one}
        for i in range(n):                        # (y/t;q)_n
            f = {(0,0): one}
            g = {(0,1): ascal(ashiftq(one, i, K), (-tinv) % p, p, K)}
            Q = bmul(Q, badd(f, g, p, K), p, K, D)
        Z = {(0,0): one}
        for i in range(1, n+1):                   # 1/(qxy;q)_n
            fac = {}
            m = 0
            while m <= D and i*m <= K:
                fac[(m,m)] = ashiftq(one, i*m, K)
                m += 1
            Z = bmul(Z, fac, p, K, D)
        base = ascal(ashiftq(one, n, K), pow(tp, n, p), p, K)
        for i in range(1, n+1):                   # (qt)^n/(q;q)_n
            base = amul(base, inv1m(i, p, K), p, K)
        T = bmul(bmul(P, Q, p, K, D), Z, p, K, D)
        T = {k: amul(v, base, p, K) for k, v in T.items()}
        Sm = badd(Sm, {k: v for k, v in T.items() if v is not None}, p, K)
    AB = bmul(A, B, p, K, D)
    ABC = bmul(AB, C, p, K, D)
    return bmul(ABC, Sm, p, K, D)

def arr_eq(a, b, p, K):
    if a is None and b is None: return True
    if a is None: return not b.any()
    if b is None: return not a.any()
    return bool(np.array_equal(np.asarray(a) % p, np.asarray(b) % p))

#!/usr/bin/env python3
# ----------------------------------------------------------------------------
# EXACT engine: coefficients in Z[t,t^{-1}], represented as {t_power: int64 array over q}
# (independent code path, used for the exact cross-check at low order)
# ----------------------------------------------------------------------------

def Lempty(K): return {}
def Lunit(K):
    a = np.zeros(K+1, dtype=np.int64); a[0] = 1
    return {0: a}
def Lclean(A):
    return {t: a for t, a in A.items() if a is not None and a.any()}
def Ladd(A, B, K):
    out = {}
    for t, a in A.items(): out[t] = a.copy()
    for t, b in B.items():
        if t in out: out[t] = out[t] + b
        else: out[t] = b.copy()
    return Lclean(out)
def Lscale(A, n, K):
    if n == 0: return {}
    if n == 1: return {t: a.copy() for t, a in A.items()}
    return Lclean({t: a*n for t, a in A.items()})
def Lmono(A, sign, tp, K):
    """multiply by sign * t^tp"""
    if sign == 0: return {}
    return Lclean({t+tp: (a if sign > 0 else -a) for t, a in A.items()})
def Lshiftq(A, s, K):
    if s > K: return {}
    out = {}
    for t, a in A.items():
        b = np.zeros(K+1, dtype=np.int64)
        if s == 0: b[:] = a
        else: b[s:] = a[:K+1-s]
        if b.any(): out[t] = b
    return out
def Lmul(A, B, K):
    out = {}
    for ta, aa in A.items():
        ia = np.flatnonzero(aa)
        if len(ia) == 0: continue
        la, ea = int(ia[0]), int(ia[-1])
        for tb, bb in B.items():
            ib = np.flatnonzero(bb)
            if len(ib) == 0: continue
            lb, eb = int(ib[0]), int(ib[-1])
            if la+lb > K: continue
            c = np.convolve(aa[la:ea+1], bb[lb:eb+1])
            if LMAX:
                c = c % LMAX
            n = min(len(c), K+1-la-lb)
            arr = out.get(ta+tb)
            if arr is None:
                arr = np.zeros(K+1, dtype=np.int64); out[ta+tb] = arr
            arr[la+lb:la+lb+n] += c[:n]
    return Lclean(out)

def Lqpoch_inv(m, K):
    A = Lunit(K)
    for i in range(1, m+1):
        A = Lmul(A, {0: inv1m(i, 1, K)}, K)   # inv1m with p=1 works: entries are 1
    return A

def LR_series(K, D):
    R = []
    for k in range(D+1):
        acc = {}
        for n in range(k+1):
            c = Lmul(Lqpoch_inv(n, K), Lqpoch_inv(k-n, K), K)
            c = Lmono(c, (-1)**n, k-2*n, K)
            c = Lshiftq(c, n*(n-1)//2 + (k-n), K)
            acc = Ladd(acc, c, K)
        R.append(acc)
    return R

def Lwmul(A, B, K, D):
    out = [{} for _ in range(min(D, len(A)+len(B)-2)+1)]
    for i, a in enumerate(A):
        if i > D: break
        for j, b in enumerate(B):
            if i+j > D: break
            out[i+j] = Ladd(out[i+j], Lmul(a, b, K), K)
    while len(out) < D+1: out.append({})
    return out

def Lwinv(A, K, D):
    R = [{} for _ in range(D+1)]
    R[0] = Lunit(K)
    for n in range(1, D+1):
        acc = {}
        for i in range(1, min(n, len(A)-1)+1):
            acc = Ladd(acc, Lmul(A[i], R[n-i], K), K)
        R[n] = Lscale(acc, -1, K)
    return R

def Lphi(K, D, degv):
    e = 1-degv
    if e == 0:
        base = [{} for _ in range(D+1)]; base[0] = Lunit(K)
    else:
        R = LR_series(K, D+1)
        Ri = Lwinv(R, K, D+1)
        base = Ri if e == -1 else Lwmul(Ri, Ri, K, D+1)
    out = []
    for k in range(D+1):
        acc = base[k] if k < len(base) else {}
        if k >= 1:
            acc = Ladd(acc, Lscale(base[k-1], -1, K), K)
        out.append(acc)
    return out

def LK_series(K, Du, Dv):
    DX = max(Du, Dv)
    Aqt = Lunit(K)
    for i in range(1, K+1):        # (qt;q)_inf
        Aqt = Lmul(Aqt, Ladd(Lunit(K), Lmono(Lshiftq(Lunit(K), i, K), -1, 1, K), K), K)
    Axy = []
    for m in range(min(Du,Dv)+1):
        c = Lmono(Lqpoch_inv(m, K), (-1)**m, 0, K)
        Axy.append(Lshiftq(c, m*(m+1)//2, K))
    Xinf = [Lmono(Lshiftq(Lqpoch_inv(a, K), a, K), 1, a, K) for a in range(Du+1)]
    Yinf = [Lmono(Lshiftq(Lqpoch_inv(b, K), b, K), 1, b, K) for b in range(Dv+1)]
    Pref = {}
    for m in range(len(Axy)):
        if not Axy[m]: continue
        base = Lmul(Aqt, Axy[m], K)
        for a in range(Du+1-m):
            c1 = Lmul(base, Xinf[a], K)
            for b in range(Dv+1-m):
                c = Lmul(c1, Yinf[b], K)
                if not c: continue
                key = (a+m, b+m)
                Pref[key] = Ladd(Pref.get(key, {}), c, K)
    Sum = {}
    Xs = [Lunit(K)] + [{} for _ in range(DX)]
    Zs = [Lunit(K)] + [{} for _ in range(min(Du,Dv))]
    base = Lunit(K)
    for n in range(0, K+1):
        if n > 0:
            base = Lmul(Lmono(Lshiftq(base, 1, K), 1, 1, K), {0: inv1m(n, 1, K)}, K)
            f = Lmono(Lshiftq(Lunit(K), n-1, K), -1, -1, K)      # -q^{n-1}/t
            newX = list(Xs) + [{}]
            for i in range(1, DX+1):
                add = Lmul(Xs[i-1], f, K)
                newX[i] = Ladd(newX[i] if i < len(Xs) else {}, add, K)
            Xs = newX[:DX+1]
            while len(Xs) < DX+1: Xs.append({})
            newZ = [{} for _ in range(min(Du,Dv)+1)]
            for d in range(len(newZ)):
                acc = {}
                m = 0
                while d-m >= 0:
                    sh = n*m
                    if sh > K: break
                    if d-m < len(Zs) and Zs[d-m]:
                        acc = Ladd(acc, Lshiftq(Zs[d-m], sh, K), K)
                    m += 1
                newZ[d] = acc
            Zs = newZ
        Zb = [Lmul(z, base, K) if z else {} for z in Zs]
        V = {}
        for i in range(min(n, Du)+1):
            if not Xs[i]: continue
            for j in range(min(n, Dv)+1):
                if not Xs[j]: continue
                if (j,i) in V: V[(i,j)] = V[(j,i)]
                else: V[(i,j)] = Lmul(Xs[i], Xs[j], K)
        for (i,j), c0 in V.items():
            if not c0: continue
            dmax = min(len(Zb)-1, Du-i, Dv-j)
            for d in range(dmax+1):
                if not Zb[d]: continue
                c = Lmul(c0, Zb[d], K)
                if not c: continue
                key = (i+d, j+d)
                Sum[key] = Ladd(Sum.get(key, {}), c, K)
    out = {}
    for (i1,j1), c1 in Pref.items():
        for (i2,j2), c2 in Sum.items():
            if i1+i2 > Du or j1+j2 > Dv: continue
            c = Lmul(c1, c2, K)
            if not c: continue
            key = (i1+i2, j1+j2)
            out[key] = Ladd(out.get(key, {}), c, K)
    return out

def Lc_series(tree, m, phis, kappas, K):
    def tr(a):  # per-series truncation to q-order K
        if not a: return {}
        return {t: (x[:K+1] if len(x) > K+1 else x) for t, x in a.items()}
    G = {}
    for v in reversed(tree.order):
        if v == tree.root: continue
        pv = tree.parent[v]; mv = m[v]
        H = [{} for _ in range(mv+1)]; H[0] = Lunit(K)
        for c in tree.children[v]:
            Gc = G[c]
            new = [{} for _ in range(mv+1)]
            for s0 in range(mv+1):
                if not H[s0]: continue
                for i in range(min(len(Gc), mv+1-s0)):
                    if not Gc[i]: continue
                    new[s0+i] = Ladd(new[s0+i], Lmul(H[s0], Gc[i], K), K)
            H = new
        phv = [tr(x) for x in phis[v]]
        fl = []
        for j in range(mv+1):
            acc = {}
            for s0 in range(mv-j+1):
                k = mv-j-s0
                if k >= len(phv) or not phv[k] or not H[s0]: continue
                acc = Ladd(acc, Lmul(phv[k], H[s0], K), K)
            fl.append(acc)
        kappa = kappas[v]
        Gl = []
        for i in range(m[pv]+1):
            acc = {}
            for j in range(mv+1):
                kap = kappa.get((i,j))
                if not kap: continue
                acc = Ladd(acc, Lmul(tr(kap), fl[j], K), K)
            Gl.append(acc)
        G[v] = Gl
    mv = m[tree.root]
    H = [{} for _ in range(mv+1)]; H[0] = Lunit(K)
    for c in tree.children[tree.root]:
        Gc = G[c]
        new = [{} for _ in range(mv+1)]
        for s0 in range(mv+1):
            if not H[s0]: continue
            for i in range(min(len(Gc), mv+1-s0)):
                if not Gc[i]: continue
                new[s0+i] = Ladd(new[s0+i], Lmul(H[s0], Gc[i], K), K)
        H = new
    phv = [tr(x) for x in phis[tree.root]]
    acc = {}
    for s0 in range(mv+1):
        k = mv-s0
        if k >= len(phv) or not phv[k] or not H[s0]: continue
        acc = Ladd(acc, Lmul(phv[k], H[s0], K), K)
    return acc

def Lbuild_factors(tree, N):
    caps = tree.caps(N)
    phis = [Lphi(N, caps[v], tree.deg[v]) for v in range(tree.s)]
    kappas = {}
    for v in range(tree.s):
        if v == tree.root: continue
        pv = tree.parent[v]
        kappas[v] = LK_series(N, caps[pv], caps[v])
    return phis, kappas, caps

def L_S(tree, N, mr=None):
    """exact S(q,t) as {t_power: int64 array over q}, q-order <= N"""
    if mr is None:
        mr, _ = tree.relevant_m(N)
    phis, kappas, caps = Lbuild_factors(tree, N)
    S = {}
    for (L0, m) in mr:
        Kneed = N - L0
        c = Lc_series(tree, m, phis, kappas, Kneed)
        lw = sum(tree.lam[i]*m[i] for i in range(tree.s))
        c = Lmono(c, 1, lw, Kneed)
        c = Lshiftq(c, L0, N)
        S = Ladd(S, c, N)
    return S

