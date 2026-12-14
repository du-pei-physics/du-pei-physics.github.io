"""Exact machinery for the census of negative-definite Seifert plumbings.

Conventions (paper, eq. (1.1)): a star plumbing has centre 0 and one leg per exceptional
fibre, the leg of (alpha, omega) being the Hirzebruch-Jung chain with weights -k_i <= -2,
where alpha/omega = k_1 - 1/(k_2 - ...).  M is the intersection matrix (negative definite),
C = -M is positive definite, e = e0 + sum omega_i/alpha_i and |H_1| = |det M| = |e| prod alpha_i.

A block term is l = n e_0 + sum_i eps_i e_{l_i} with n == d mod 2, n != 0, eps_i = +-1
(d = number of fibres); its coefficient is w_d(n) prod_i(-eps_i) with w_3 = sgn(n)/2 and
w_4 = |n|/4, and its exponent is pre + (l, C^{-1} l)/4 with pre = -(3s + sum_v a_v)/4
(paper eq. (1.1); the reduced form is eq. (3.1)).  Everything below is integer arithmetic:
exponents are stored as X = 4 |H_1| x and coefficients as C4 = 4 c.
"""
import hashlib
from fractions import Fraction as Fr
from math import gcd, prod, isqrt
from itertools import combinations_with_replacement, product

DEFAULT_WINDOW = 24


# ---------------------------------------------------------------- Seifert data, plumbing
def hj(a, w):
    """alpha/omega = k_1 - 1/(k_2 - ...), all k_i >= 2 (omega coprime to alpha)."""
    ks = []
    while w:
        k = -((-a) // w)
        ks.append(k)
        a, w = w, k * w - a
    return ks


def build(e0, fibres):
    """star plumbing: weights, edges (centre 0, chain per leg), leaf vertices."""
    weights, edges, leaves = [e0], [], []
    for a, w in fibres:
        prev = 0
        for k in hj(a, w):
            weights.append(-k)
            edges.append((prev, len(weights) - 1))
            prev = len(weights) - 1
        leaves.append(prev)
    return weights, edges, leaves


def intersection_matrix(weights, edges):
    s = len(weights)
    M = [[0] * s for _ in range(s)]
    for v in range(s):
        M[v][v] = weights[v]
    for u, v in edges:
        M[u][v] = M[v][u] = 1
    return M


def inverse(M):
    """exact inverse over Q (Gauss-Jordan)."""
    n = len(M)
    A = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


def e_and_det(e0, fibres):
    """e = e0 + sum omega/alpha and |H_1| = |e| prod alpha (exact)."""
    e = Fr(e0) + sum(Fr(w, a) for a, w in fibres)
    det = abs(e) * prod(a for a, _ in fibres)
    assert det.denominator == 1
    return e, int(det)


def invariant_factors(M):
    """invariant factors > 1 of the integer matrix M (Smith normal form)."""
    A = [[int(x) for x in row] for row in M]
    n, m = len(A), len(A[0])
    res = []
    t = 0
    while t < min(n, m):
        best = None
        bi = bj = None
        for i in range(t, n):
            for j in range(t, m):
                v = abs(A[i][j])
                if v and (best is None or v < best):
                    best, bi, bj = v, i, j
        if best is None:
            break
        A[t], A[bi] = A[bi], A[t]
        for row in A:
            row[t], row[bj] = row[bj], row[t]
        for i in range(t + 1, n):
            while A[i][t]:
                q = A[i][t] // A[t][t]
                for k in range(t, m):
                    A[i][k] -= q * A[t][k]
                if A[i][t]:
                    A[t], A[i] = A[i], A[t]
        for j in range(t + 1, m):
            while A[t][j]:
                q = A[t][j] // A[t][t]
                for i in range(t, n):
                    A[i][j] -= q * A[i][t]
                if A[t][j]:
                    for row in A:
                        row[t], row[j] = row[j], row[t]
        d = A[t][t]
        bad = None
        for i in range(t + 1, n):
            for j in range(t + 1, m):
                if A[i][j] % d:
                    bad = i
                    break
            if bad is not None:
                break
        if bad is not None:
            for k in range(t, m):
                A[bad][k] += A[t][k]
            A[t], A[bad] = A[bad], A[t]
            continue
        if d != 1 and d != -1:
            res.append(abs(d))
        t += 1
    return res


def scaled_matrices(e0, fibres):
    """(weights, edges, leaves, M, Mi, Ci, det): Ci = -M^{-1} (positive definite)."""
    weights, edges, leaves = build(e0, fibres)
    M = intersection_matrix(weights, edges)
    Mi = inverse(M)
    Ci = [[-x for x in row] for row in Mi]
    _, det = e_and_det(e0, fibres)
    return weights, edges, leaves, M, Mi, Ci, det


# ---------------------------------------------------------------- blocks, fingerprints, certificates
def label_scale(Mi):
    """N = lcm of the denominators of M^{-1}; N M^{-1} is integral and label keys live mod 2N."""
    N = 1
    for row in Mi:
        for x in row:
            N = N * x.denominator // gcd(N, x.denominator)
    return N


def label_period(Mi):
    """P = least positive integer with P M^{-1} e_0 integral."""
    P = 1
    for row in Mi:
        P = P * row[0].denominator // gcd(P, row[0].denominator)
    return P


def admissible_near(x, par):
    """the integers of parity par nearest to the rational x, excluding 0."""
    f = x.numerator // x.denominator
    c = f
    c += (par - c) % 2
    res = {c - 2, c, c + 2, c + 4}
    return [n for n in res if n != 0]


def block_data(e0, fibres, window=DEFAULT_WINDOW):
    """Exact blocks of the star (e0; fibres), truncated at the lowest exponent + window.

    Returns (det, blocks) where blocks maps a label key (tuple of ints mod 2N) to a tuple of
    (X, C4) sorted by X, with x = X/(4 det) and c = C4/4; zero blocks are omitted.
    """
    weights, edges, leaves = build(e0, fibres)
    s = len(weights)
    M = intersection_matrix(weights, edges)
    Mi = inverse(M)
    Ci = [[-x for x in row] for row in Mi]
    _, det = e_and_det(e0, fibres)
    N = label_scale(Mi)
    d = len(fibres)
    par = d % 2
    Ai = int(det * Ci[0][0])
    bi = [int(det * Ci[0][l]) for l in leaves]
    Kij = [[int(det * Ci[a][b]) for b in leaves] for a in leaves]
    tot = (3 * s + sum(weights)) * det
    G = [[int(-x * N) for x in row] for row in Ci]
    g0 = [G[r][0] for r in range(s)]
    gl = [[G[r][l] for r in range(s)] for l in leaves]
    data = []
    for eps in product((1, -1), repeat=d):
        L = sum(e * b for e, b in zip(eps, bi))
        Cc = sum(eps[a] * eps[b] * Kij[a][b] for a in range(d) for b in range(d))
        data.append((eps, L, Cc))
    NQ0 = None
    for eps, L, Cc in data:
        for n in admissible_near(-Fr(L, Ai), par):
            NQ = Ai * n * n + 2 * L * n + Cc
            if NQ0 is None or NQ < NQ0:
                NQ0 = NQ
    bound = NQ0 + 4 * det * window
    blocks = {}
    for eps, L, Cc in data:
        disc = L * L - Ai * (Cc - bound)
        if disc < 0:
            continue
        r = isqrt(disc)
        lo = (-L - r) // Ai - 2
        hi = (-L + r) // Ai + 2
        sgnfac = 1
        key0 = [0] * s
        for a in range(d):
            sgnfac *= -eps[a]
            ka = gl[a]
            for r_ in range(s):
                key0[r_] += eps[a] * ka[r_]
        n = lo + ((par - lo) % 2)
        while n <= hi:
            if n != 0:
                NQ = (Ai * n + 2 * L) * n + Cc
                if NQ <= bound:
                    X = -tot + NQ
                    if d == 3:
                        C4 = 2 * (1 if n > 0 else -1) * sgnfac
                    else:
                        C4 = abs(n) * sgnfac
                    kn = n % (2 * N)
                    key = tuple((kn * g0[r_] + key0[r_]) % (2 * N) for r_ in range(s))
                    blk = blocks.get(key)
                    if blk is None:
                        blocks[key] = {X: C4}
                    else:
                        blk[X] = blk.get(X, 0) + C4
            n += 2
    out = {}
    for key, blk in blocks.items():
        t = tuple(sorted((X, c) for X, c in blk.items() if c))
        if t:
            out[key] = t
    return det, out


def fingerprint(det, blocks):
    """SHA-256 of the multiset of all det blocks (zero blocks included)."""
    vals = sorted(blocks.values())
    zeros = det - len(vals)
    h = hashlib.sha256()
    h.update(f"{det}\n".encode())
    for blk in vals:
        h.update(";".join(f"{X}:{c}" for X, c in blk).encode())
        h.update(b"\n")
    h.update(f"0*{zeros}".encode())
    return h.hexdigest()


def certificate(e0, fibres):
    """The all-order periodicity certificate of D.6.1.

    Every term belongs to a family n = s m (s = +-1, m > 0, m = r mod 2P) and contributes
    factor * q^{pre + (Ai m^2 + 2 s L m + Cc)/(4 det)}.  Returns (det, period, pre, listed)
    where listed is the sorted multiset, over the labels, of the non-empty family multisets.
    """
    weights, edges, leaves = build(e0, fibres)
    s = len(weights)
    M = intersection_matrix(weights, edges)
    Mi = inverse(M)
    Ci = [[-x for x in row] for row in Mi]
    _, det = e_and_det(e0, fibres)
    N = label_scale(Mi)
    P = label_period(Mi)
    d = len(fibres)
    par = d % 2
    pre = Fr(-(3 * s + sum(weights)), 4)
    Ai = int(det * Ci[0][0])
    bi = [int(det * Ci[0][l]) for l in leaves]
    Kij = [[int(det * Ci[a][b]) for b in leaves] for a in leaves]
    G = [[int(-x * N) for x in row] for row in Ci]
    g0 = [G[r][0] for r in range(s)]
    gl = [[G[r][l] for r in range(s)] for l in leaves]
    base0 = [0] * s
    for a in range(d):
        ka = gl[a]
        for r_ in range(s):
            base0[r_] += ka[r_]
    fam = {}
    for sg in (1, -1):
        for m in range(1, 2 * P + 1):
            if m % 2 != par:
                continue
            n = sg * m
            kn = n % (2 * N)
            base = [(kn * g0[r_] + base0[r_]) % (2 * N) for r_ in range(s)]
            for eps in product((1, -1), repeat=d):
                key = list(base)
                for a in range(d):
                    if eps[a] == 1:
                        continue
                    ka = gl[a]
                    for r_ in range(s):
                        key[r_] = (key[r_] - 2 * ka[r_]) % (2 * N)
                L = sum(e * b for e, b in zip(eps, bi))
                Cc = sum(eps[a] * eps[b] * Kij[a][b] for a in range(d) for b in range(d))
                factor = 1
                for e in eps:
                    factor *= -e
                if d == 3:
                    factor *= sg
                entry = (d, m % (2 * P), Ai, 2 * sg * L, 4 * det * pre + Cc)
                key = tuple(key)
                c = fam.setdefault(key, {})
                c[entry] = c.get(entry, 0) + factor
    listed = []
    for key, c in fam.items():
        ent = tuple(sorted((e, v) for e, v in c.items() if v))
        if ent:
            listed.append(ent)
    listed.sort()
    return det, 2 * P, pre, listed


def certificate_digest(e0, fibres):
    det, period, pre, listed = certificate(e0, fibres)
    h = hashlib.sha256()
    h.update(f"{det}|{period}\n".encode())
    for ent in listed:
        h.update(";".join(f"{e}:{v}" for e, v in ent).encode())
        h.update(b"\n")
    return h.hexdigest()
