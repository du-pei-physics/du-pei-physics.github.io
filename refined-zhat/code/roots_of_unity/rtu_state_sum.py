"""State sums at the root of unity: the frozen value (E.5.0/E.5.2) and the refined
Chern-Simons graph sum Z_AS of E.5.1, for plumbing trees.

A tree is (weights, edges, genera): weights a_v < 0, edges a list of pairs, genera g_v.
M is the linking matrix (a_v on the diagonal, 1 on an edge).

Normalisations (stated in the dataset README):
  g_l    = prod_{m<b} [l+b+m]/[l+b-m]
  M_l    = prod_{m<b} [l+b+m]/[b+m]                      (written M_l(t^rho) in E.4.2)
  Shat_l = pre * M_l,   pre = prod_{m<b} (q^{-(b+m)/2} - q^{(b+m)/2})
  S_{l,mu} = (i/sqrt(2K)) pre M_l P_mu(t^{1/2} q^l),  P_mu monic Rogers polynomial
  Shat_{l,mu} = S_{l,mu}/sqrt(g_l g_mu)                  (the matrix used in Z_AS)
  That_l = e((l+b)^2/4K)
  Z_AS(Gamma) = sum_lambda prod_v That_{l_v}^{a_v} Shat_{0 l_v}^{2-d_v-2g_v} prod Shat_{l_u l_v}
"""
import itertools
import sympy as sp
import mpmath as mp

from rtu_core import e, qpow, ct_wall, vertex_ct, cs_data


# ---------------------------------------------------------------- the q-bracket data

def as_vectors(beta, K):
    """(g_l, M_l, Shat_l, That_l) for l = 0..k, in the linear (mpmath) normalisation."""
    b = beta + 1
    k = K - 2 * b
    br = lambda n: mp.sin(mp.pi * n / K) / mp.sin(mp.pi / K)
    pre = mp.mpc(1)
    for m in range(b):
        pre *= qpow(-mp.mpf(b + m) / 2, K) - qpow(mp.mpf(b + m) / 2, K)
    g, Mm, That = [], [], []
    for lam in range(k + 1):
        gg = mp.mpf(1)
        mm = mp.mpf(1)
        for m in range(b):
            gg *= br(lam + b + m) / br(lam + b - m)
            mm *= br(lam + b + m) / br(b + m)
        g.append(gg)
        Mm.append(mm)
        That.append(e(mp.mpf((lam + b) ** 2) / (4 * K)))
    return dict(b=b, k=k, pre=pre, g=g, M=Mm, That=That,
                Shat=[pre * m for m in Mm])


def rogers_P(mu, z, beta, K, V):
    """Monic Rogers polynomial P_mu(z) = sum_j c_j z^{mu-2j}, c_j as in the q-binomial."""
    b = V['b']
    br = lambda n: mp.sin(mp.pi * n / K) / mp.sin(mp.pi / K)
    tot = mp.mpc(0)
    for j in range(mu + 1):
        c = mp.mpf(1)
        for i in range(1, j + 1):
            c *= br(mu - i + 1) * br(i + b - 1) / (br(mu - i + b) * br(i))
        tot += c * z ** (mu - 2 * j)
    return tot


def S_matrix(beta, K, V=None):
    """S_{l,mu} = (i/sqrt(2K)) pre M_l P_mu(t^{1/2} q^l), t^{1/2} = q^{b/2}."""
    if V is None:
        V = as_vectors(beta, K)
    b = V['b']
    n = V['k'] + 1
    S = mp.matrix(n, n)
    const = mp.mpc(0, 1) / mp.sqrt(2 * K)
    for lam in range(n):
        z = qpow(mp.mpf(lam + b) / 2, K)
        for mu in range(n):
            S[lam, mu] = const * V['pre'] * V['M'][lam] * rogers_P(mu, z, beta, K, V)
    return S


def Shat_matrix(beta, K, V=None):
    """Shat_{l,mu} = S_{l,mu}/sqrt(g_l g_mu): the matrix of the graph sum Z_AS."""
    if V is None:
        V = as_vectors(beta, K)
    S = S_matrix(beta, K, V)
    n = V['k'] + 1
    Sh = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            Sh[i, j] = S[i, j] / mp.sqrt(V['g'][i] * V['g'][j])
    return Sh


# ---------------------------------------------------------------- tree combinatorics

def tree_data(weights, edges, genera):
    s = len(weights)
    M = sp.zeros(s, s)
    for v, a in enumerate(weights):
        M[v, v] = a
    deg = [0] * s
    for (u, v) in edges:
        M[u, v] = 1
        M[v, u] = 1
        deg[u] += 1
        deg[v] += 1
    dt = [deg[v] - 2 + 2 * genera[v] for v in range(s)]
    det = sp.det(M)
    Minv = M.inv() if det in (1, -1) else None
    X = None
    if Minv is not None:
        dvec = sp.Matrix(dt)
        X = sp.Integer((dvec.T * Minv * dvec)[0])
    return dict(s=s, M=M, Minv=Minv, X=X, det=det, deg=deg, dt=dt,
                genera=genera, weights=weights, edges=edges, sum_a=sum(weights),
                genus=sum(genera))


def signature(M):
    """Signature of an integer symmetric matrix (numerically, then rounded)."""
    import numpy as np
    ev = np.linalg.eigvalsh(np.array(M, dtype=float))
    if np.min(np.abs(ev)) < 1e-9:
        raise ValueError('degenerate signature')
    return int(np.sign(ev).sum())


def gauss_sum_C_formula(K, T):
    """G(C) = (2K)^{s/2} e(-sigma(C)/8) (E.5.3(a)), C = -M."""
    return mp.mpf(2 * K) ** (T['s'] / 2.0) * e(-mp.mpf(signature(-T['M'])) / 8)


def gauss_sum_C_direct(K, weights, edges):
    """G(C) = sum_{n in (Z/2K)^s} e(-(n,Cn)/4K) by direct summation (small s)."""
    s = len(weights)
    tot = mp.mpc(0)
    for lab in itertools.product(range(2 * K), repeat=s):
        t = mp.mpc(1)
        for v in range(s):
            t *= e(mp.mpf(weights[v] * lab[v] * lab[v]) / (4 * K))
        for (u, v) in edges:
            t *= e(mp.mpf(2 * lab[u] * lab[v]) / (4 * K))
        tot += t
    return tot


def contract(omega, ker, edges, s):
    """Contraction of the tree: sum over labels of prod_v omega_v(n_v) prod_edges ker(n_u,n_v)."""
    twoK = len(omega[0]) if not isinstance(omega[0], mp.matrix) else omega[0].rows
    adj = {v: [] for v in range(s)}
    for (u, v) in edges:
        adj[u].append(v)
        adj[v].append(u)
    parent = {0: None}
    order = [0]
    for v in order:
        for u in adj[v]:
            if u not in parent:
                parent[u] = v
                order.append(u)
    msg = {}
    for v in reversed(order):
        vec = [omega[v][n] for n in range(twoK)]
        for u in adj[v]:
            if parent.get(u) == v:
                mu = msg[u]
                vec = [vec[n] * mp.fsum([ker[n][m] * mu[m] for m in range(twoK)])
                       for n in range(twoK)]
        msg[v] = vec
    return mp.fsum(msg[0])


# ---------------------------------------------------------------- the edge polynomial

_KT_CACHE = {}


def kt_coefficients(beta):
    """Kt(x,y) at t = q^beta as {(i,j): expression in q}; Kt(x,y) = G(x q^{-beta}, y),
    G(x,z) = sum_j [beta choose j]_q (-1)^j q^{j(j+1)/2} z^j (x;q)_j (x q^{j+beta+1};q)_{beta-j}."""
    if beta in _KT_CACHE:
        return _KT_CACHE[beta]
    q, x, z = sp.symbols('q x z')
    pf = lambda a, n: sp.prod([1 - a * q ** i for i in range(n)]) if n else sp.Integer(1)
    expr = sp.Integer(0)
    for j in range(beta + 1):
        qbin = sp.cancel(pf(q, beta) / (pf(q, j) * pf(q, beta - j)))
        expr += qbin * (-1) ** j * q ** sp.Rational(j * (j + 1), 2) * z ** j * \
            pf(x, j) * pf(x * q ** (j + beta + 1), beta - j)
    expr = sp.expand(expr.subs(x, x * q ** (-beta)))
    num, den = sp.fraction(sp.cancel(sp.together(expr)))
    P = sp.Poly(sp.expand(num), x, z)
    out = {}
    for (i, j), c in P.terms():
        out[(i, j)] = sp.cancel(c / den)
    _KT_CACHE[beta] = out
    return out


def kt_matrix(beta, K):
    """k(n,n') = zeta^{n n'/2} Kt(zeta^n, zeta^{n'}) for n,n' in Z/(2K)."""
    d = kt_coefficients(beta)
    twoK = 2 * K
    zeta = [qpow(n, K) for n in range(twoK)]
    coef = {}
    for ij, c in d.items():
        subs = sp.lambdify(sp.Symbol('q'), c, 'mpmath')
        coef[ij] = mp.mpc(subs(qpow(1, K)))
    M = [[mp.mpc(0)] * twoK for _ in range(twoK)]
    for n in range(twoK):
        for m in range(twoK):
            ssum = mp.mpc(0)
            for (i, j), c in coef.items():
                ssum += c * zeta[(i * n + j * m) % twoK]
            M[n][m] = e(mp.mpf(n * m) / (2 * K)) * ssum
    return M


def omega_vector(beta, K, a_v, d_v, g_v):
    """omega_v(n) = e(a_v n^2/4K) zeta^{b dt_v n/2} W_v(n), n in Z/(2K) (E.5.2)."""
    b = beta + 1
    dt = d_v - 2 + 2 * g_v
    return [e(mp.mpf(a_v * n * n) / (4 * K)) * qpow(mp.mpf(b * dt * n) / 2, K) *
            vertex_ct(beta, g_v, d_v, n, K) for n in range(2 * K)]


def M_zeta(beta, K, weights, edges, genera, T=None):
    """The frozen value M_zeta(Gamma) by the label form (E.5.2)."""
    if T is None:
        T = tree_data(weights, edges, genera)
    s = T['s']
    b = beta + 1
    kmat = kt_matrix(beta, K)
    om = [omega_vector(beta, K, weights[v], T['deg'][v], genera[v]) for v in range(s)]
    tot = contract(om, kmat, edges, s)
    G = gauss_sum_C_formula(K, T)
    pref = qpow(-(3 * s + int(T['sum_a']) + int(T['X'])) / 4.0, K) * \
        qpow((b * b * int(T['X'])) / 4.0, K) / G
    return pref * tot


def Z_AS_tree(beta, K, weights, edges, genera, T=None, V=None, Sh=None):
    """Z_AS(Gamma) = sum_lambda prod_v That^{a_v} Shat_{0 l_v}^{2-d_v-2g_v} prod Shat_{l_u l_v}."""
    if V is None:
        V = as_vectors(beta, K)
    if Sh is None:
        Sh = Shat_matrix(beta, K, V)
    if T is None:
        T = tree_data(weights, edges, genera)
    n = V['k'] + 1
    s = T['s']
    T_lambda = e(-mp.mpf(1) / 8)      # T_lambda = e(-1/8) That_lambda (E.4.2)
    om = []
    for v in range(s):
        e_v = 2 - T['deg'][v] - 2 * genera[v]
        om.append([(T_lambda * V['That'][l]) ** weights[v] * Sh[0, l] ** e_v for l in range(n)])
    return contract(om, [[Sh[i, j] for j in range(n)] for i in range(n)], edges, s)


def kappa(beta, K):
    """kappa = (-1)^beta zeta^{beta(beta+1)/4}."""
    return (-1) ** beta * qpow((beta * (beta + 1)) / 4.0, K)


def prediction(beta, K, T, ZAS, V=None):
    """The right side of E.5.1."""
    if V is None:
        V = as_vectors(beta, K)
    g0 = V['g'][0]
    return (qpow(-(3 * T['s'] + int(T['sum_a']) + int(T['X'])) / 4.0, K)
            * 2 * mp.sqrt(2 * K) * g0 * kappa(beta, K) ** (T['s'] - 1)
            * e(-mp.mpf(int(T['X'])) / 8) * qpow(((beta + 1) ** 2 * int(T['X'])) / 4.0, K)
            * (2 * K * g0) ** (-T['genus']) * ZAS)
