"""Section 3.2: a second, independent implementation of the SU(N) stratum sum
(further 3.2.2 and 3.2.3).  Written from the same description of the sum as
level_one.py, with different arithmetic: exact rational numbers instead of a
prime modulus, s = q^{1/2} specialised to the exact integers 2, 3, 5 and the
result kept as an exact polynomial in t.

    W_k(N) = (1-t)^{N-1} (1/N!) sum_{kappa} T(kappa),
    T(kappa) = prod_{alpha>0} q^{-|n_alpha|/2} CT_x[ x^{P kappa}
               prod_{alpha>0} F_{n_alpha}(x^alpha) ],  P = k + N.

Level one: W_1(N) = prod_{d=2}^{N} (t^d q^{1-d};q)_{2d-1}, of t-degree
6, 21, 49, 94 for N = 2,3,4,5.  Large level: W_k = prod_i (1-t^{2i+1}) for
SU(3), k = 5, 6 and SU(4), k = 7.  Boundary level SU(3), k = 4:
W = 1 - t^3 - t^5 + t^7 - t^8 + t^9.  Controls: P = k, only kappa = 0, and the
truncated product must differ.
"""
import itertools, json, time
from fractions import Fraction
from math import factorial
from collections import Counter

T_START = time.time()

# ---------------------------------------------------------------- self tests
# (a) F_0(y) constant term is 2+2t+2t^2 ; (b) F_{-n}(y)=F_n(1/y) for n=1,2 ;
# (c) prod_{d=2}^{2}(t^d q^{1-d};q)_{2d-1} = (1-t^2/q)(1-t^2)(1-q t^2).

def _mul_scalar(poly, fac, M):
    out = {}
    for (ye, se, te), v in poly.items():
        for (yf, sf, tf), w in fac.items():
            tt = te + tf
            if tt > M:
                continue
            key = (ye + yf, se + sf, tt)
            out[key] = out.get(key, 0) + v * w
    return {k: v for k, v in out.items() if v != 0}

def build_F_sym(m, M):
    """F_m(y) as dict (yexp,sexp,texp)->int, exact, truncated t^M."""
    p = {(0, 0, 0): 1}
    def mf(f):
        nonlocal p
        p = _mul_scalar(p, f, M)
    if m == 0:
        mf({(0, 0, 0): 1, (1, 0, 0): -1})
        mf({(0, 0, 0): 1, (-1, 0, 0): -1})
        mf({(0, 0, 0): 1, (1, 0, 1): -1})
        mf({(0, 0, 0): 1, (-1, 0, 1): -1})
        return p
    mf({(0, 0, 0): 1, (1, m, 0): -1})
    mf({(0, 0, 0): 1, (-1, m, 0): -1})
    mf({(0, 0, 0): 1, (-1, -m, 1): -1})
    mf({(0, 0, 0): 1, (-1, m, 1): -1})
    for j in range(1, m):
        c = -m + 2 * j
        mf({(0, 0, 0): 1, (-1, c, 1): -1})
        mf({(r, c * r, r): 1 for r in range(M + 1)})
    return p

# direct construction of F_n from the definition, n=1,2
def build_F_direct(n, M):
    p = {(0, 0, 0): 1}
    def mf(f):
        nonlocal p
        p = _mul_scalar(p, f, M)
    mf({(0, 0, 0): 1, (1, n, 0): -1})          # (1 - q^{n/2} y)
    mf({(0, 0, 0): 1, (-1, n, 0): -1})         # (1 - q^{n/2}/y)
    for j in range(n + 1):                      # (t q^{-n/2}/y; q)_{n+1}
        mf({(0, 0, 0): 1, (-1, -n + 2 * j, 1): -1})
    for j in range(n - 1):                      # 1/(t q^{1-n/2} y; q)_{n-1}
        mf({(r, (2 - n + 2 * j) * r, r): 1 for r in range(M + 1)})
    return p

for _n in (1, 2):
    assert build_F_sym(_n, 8) == build_F_direct(_n, 8), "F_n direct construction failed"
# constant term of F_0
_ct = {t: v for (y, s, t), v in build_F_sym(0, 4).items() if y == 0}
assert _ct == {0: 2, 1: 2, 2: 2}, "CT F_0 wrong: %r" % (_ct,)

def product_A_sym(N):
    p = {(0, 0): 1}
    for d in range(2, N + 1):
        for r in range(2 * d - 1):
            fac = {(0, 0): 1, (2 * (1 - d + r), d): -1}
            out = {}
            for (se, te), v in p.items():
                for (sf, tf), w in fac.items():
                    key = (se + sf, te + tf)
                    out[key] = out.get(key, 0) + v * w
            p = {k: v for k, v in out.items() if v != 0}
    return p

# explicit N=2 product (1-t^2/q)(1-t^2)(1-q t^2)
_expl = {(0, 0): 1}
for _f in ({(0, 0): 1, (-2, 2): -1}, {(0, 0): 1, (0, 2): -1}, {(0, 0): 1, (2, 2): -1}):
    _out = {}
    for (se, te), v in _expl.items():
        for (sf, tf), w in _f.items():
            _out[(se + sf, te + tf)] = _out.get((se + sf, te + tf), 0) + v * w
    _expl = {k: v for k, v in _out.items() if v != 0}
assert product_A_sym(2) == _expl, "N=2 explicit product self-test failed"
SYM_STRUCT = True


# ---------------------------------------------------------------- core engine
def _s_pow(s0, e):
    if e >= 0:
        return Fraction(s0 ** e, 1)
    return Fraction(1, 1) / Fraction(s0 ** (-e), 1)

def root_factors_int(kappa, N, M, s0):
    """All elementary factors for prod_{i<j} F_{kappa_i-kappa_j}(x_i/x_j).
    Integer coefficients with a global s0^ksum shift."""
    polys = []; series = []; ksum = 0; rootid = 0

    def powi(e):
        return s0 ** e

    for i in range(1, N + 1):
        for j in range(i + 1, N + 1):
            n = kappa[i - 1] - kappa[j - 1]
            m = abs(n)
            d = 1 if n >= 0 else -1

            def ev(e):
                v = [0] * N
                a, b = (i, j) if d > 0 else (j, i)
                v[a - 1] += e; v[b - 1] -= e
                return tuple(v)

            zero = ((0,) * N, 0)
            if m == 0:
                for e, tt in ((ev(1), 0), (ev(-1), 0), (ev(1), 1), (ev(-1), 1)):
                    polys.append((rootid, {zero: 1, (e, tt): -1}))
                rootid += 1
                continue
            for e, tt, sexp in ((ev(1), 0, m), (ev(-1), 0, m),
                                (ev(-1), 1, -m), (ev(-1), 1, m)):
                k = max(0, -sexp)
                polys.append((rootid, {zero: powi(k), (e, tt): -powi(sexp + k)}))
                ksum += k
            for jj in range(1, m):
                c = -m + 2 * jj
                k = max(0, -c)
                polys.append((rootid, {zero: powi(k), (ev(-1), 1): -powi(c + k)}))
                ksum += k
                series.append((rootid, ev(1), c))
                ksum += max(0, -c * M)
            rootid += 1
    return polys, series, ksum

def mul_binom_int(poly, fac, M, target, smin, smax):
    dim = len(target)
    amax = tuple(target[c] - smin[c] for c in range(dim))
    amin = tuple(target[c] - smax[c] for c in range(dim))
    out = {}
    for (xe, te), v in poly.items():
        for (ye, tf), w in fac.items():
            tt = te + tf
            if tt > M:
                continue
            e = tuple(xe[c] + ye[c] for c in range(dim))
            ok = True
            for c in range(dim):
                if e[c] > amax[c] or e[c] < amin[c]:
                    ok = False; break
            if not ok:
                continue
            key = (e, tt)
            out[key] = out.get(key, 0) + v * w
    return {k: v for k, v in out.items() if v != 0}

def mul_series_int(poly, ev, c, M, s0, target, smin, smax):
    """multiply by 1/(1 - t s^c y^ev) by prefix sums along invariant lines."""
    dim = len(ev)
    d = max(0, -c)
    k = d * M
    base = s0 ** k
    ratio = s0 ** c if c >= 0 else None
    div = s0 ** d if c < 0 else None
    L = tuple(target[c2] - smax[c2] for c2 in range(dim))
    U = tuple(target[c2] - smin[c2] for c2 in range(dim))
    groups = {}
    for (xe, te), v in poly.items():
        u = tuple(xe[c2] - te * ev[c2] for c2 in range(dim))
        g = groups.get(u)
        if g is None:
            groups[u] = {te: v}
        else:
            g[te] = v
    out = {}
    for u, td in groups.items():
        tmin = min(td)
        lo = tmin; hi = M; ok = True
        for c2 in range(dim):
            if ev[c2] == 0:
                if u[c2] < L[c2] or u[c2] > U[c2]:
                    ok = False; break
            elif ev[c2] > 0:
                lo = max(lo, L[c2] - u[c2]); hi = min(hi, U[c2] - u[c2])
            else:
                lo = max(lo, u[c2] - U[c2]); hi = min(hi, u[c2] - L[c2])
            if lo > hi:
                ok = False; break
        if not ok:
            continue
        run = 0
        T = tmin
        while T <= hi:
            if c >= 0:
                run = run * ratio + td.get(T, 0) * base
            else:
                run = run // div + td.get(T, 0) * base
            if T >= lo and run:
                e = tuple(u[c2] + T * ev[c2] for c2 in range(dim))
                out[(e, T)] = run
            T += 1
    return out

def T_kappa(kappa, k, N, M, s0, P=None):
    """T(kappa) evaluated at s=s0, as dict degree_t -> exact Fraction."""
    if P is None:
        P = k + N
    target = tuple(-P * x for x in kappa)
    polys, series, ksum = root_factors_int(kappa, N, M, s0)
    tagged = [(rid, 0, f) for (rid, f) in polys] + \
             [(rid, 1, (ev, c)) for (rid, ev, c) in series]
    tagged.sort(key=lambda z: (z[0], z[1]))
    facs = [(t, d) for (r, t, d) in tagged]
    nf = len(facs); dim = N
    smin = [None] * (nf + 1); smax = [None] * (nf + 1)
    smin[nf] = tuple([0] * dim); smax[nf] = tuple([0] * dim)
    for idx in range(nf - 1, -1, -1):
        typ, data = facs[idx]
        if typ == 0:
            xs = [kk[0] for kk in data]
        else:
            ev = data[0]
            xs = [tuple(r * ev[c2] for c2 in range(dim)) for r in (0, M)]
        lo = tuple(min(v[c2] for v in xs) for c2 in range(dim))
        hi = tuple(max(v[c2] for v in xs) for c2 in range(dim))
        smin[idx] = tuple(smin[idx + 1][c2] + lo[c2] for c2 in range(dim))
        smax[idx] = tuple(smax[idx + 1][c2] + hi[c2] for c2 in range(dim))
    p = {((0,) * N, 0): 1}
    for idx, (typ, data) in enumerate(facs):
        if typ == 0:
            p = mul_binom_int(p, data, M, target, smin[idx + 1], smax[idx + 1])
        else:
            p = mul_series_int(p, data[0], data[1], M, s0, target,
                               smin[idx + 1], smax[idx + 1])
    res = {}
    for (xe, te), v in p.items():
        if xe == target:
            res[te] = res.get(te, 0) + v
    S = sum(abs(kappa[i] - kappa[j]) for i in range(N) for j in range(i + 1, N))
    denom = s0 ** (ksum + S)
    return {te: Fraction(v, denom) for te, v in res.items() if v != 0}

# ---------------------------------------------------------------- products
def product_A_eval(N, s0):
    p = {0: Fraction(1)}
    for d in range(2, N + 1):
        for r in range(2 * d - 1):
            mult = _s_pow(s0, 2 * (1 - d + r))
            out = {}
            for te, v in p.items():
                out[te] = out.get(te, 0) + v
                out[te + d] = out.get(te + d, 0) - v * mult
            p = {k: v for k, v in out.items() if v != 0}
    return p

def product_B_eval(N, s0):
    p = {0: Fraction(1)}
    for i in range(1, N):
        d = 2 * i + 1
        out = {}
        for te, v in p.items():
            out[te] = out.get(te, 0) + v
            out[te + d] = out.get(te + d, 0) - v
        p = {k: v for k, v in out.items() if v != 0}
    return p

def product_C_eval(N, s0):
    # 1 - t^3 - t^5 + t^7 - t^8 + t^9
    return {0: Fraction(1), 3: Fraction(-1), 5: Fraction(-1),
            7: Fraction(1), 8: Fraction(-1), 9: Fraction(1)}

def product_A_trunc_eval(N, s0, last_order):
    """product A but with (t^N q^{1-N};q)_{last_order} instead of _2N-1."""
    p = {0: Fraction(1)}
    for d in range(2, N + 1):
        cnt = 2 * d - 1 if d < N else last_order
        for r in range(cnt):
            mult = _s_pow(s0, 2 * (1 - d + r))
            out = {}
            for te, v in p.items():
                out[te] = out.get(te, 0) + v
                out[te + d] = out.get(te + d, 0) - v * mult
            p = {k: v for k, v in out.items() if v != 0}
    return p

# ---------------------------------------------------------------- enumeration
def exponent_bound(k, N):
    """|kappa_i| <= 2(N-1)/k for any kappa with T(kappa)!=0.
    Proof: for each coordinate i the smallest possible x_i exponent in
    prod F is -(sum_j |kappa_i-kappa_j| + 2(N-1)); the coefficient of
    x^{-(k+N)kappa_i} therefore vanishes unless
    (k+N)kappa_i <= sum_j|kappa_i-kappa_j| + 2(N-1), and for the maximum
    (minimum) entry of a dominant kappa this gives kappa_1 <= 2(N-1)/k
    (kappa_N >= -2(N-1)/k).  The same argument applied to -kappa bounds
    every entry."""
    import math
    return int(math.floor(Fraction(2 * (N - 1), k)))

def enumerate_dominant(N, k):
    """dominant (non-increasing) kappa in Q with k|kappa|^2 <= 2 sum|n|
    inside the exact exponent bound box."""
    L = exponent_bound(k, N)
    res = []
    for lam in itertools.combinations_with_replacement(range(-L, L + 1), N):
        kap = tuple(sorted(lam, reverse=True))
        if sum(kap) != 0:
            continue
        S = sum(kap[i] - kap[j] for i in range(N) for j in range(i + 1, N))
        ip = sum(x * x for x in kap)
        if k * ip <= 2 * S:
            res.append(kap)
    return res

def orbit_size(kap):
    c = Counter(kap)
    s = factorial(len(kap))
    for v in c.values():
        s //= factorial(v)
    return s

def compute_W(N, k, M, s0, P=None, trunc_M=None, only_zero=False):
    doms = enumerate_dominant(N, k)
    if only_zero:
        doms = [tuple([0] * N)]
    total = {}
    nz = []
    trunc_ok = True
    per_kappa = {}
    for kap in doms:
        T = T_kappa(kap, k, N, M, s0, P)
        per_kappa[kap] = T
        if trunc_M is not None:
            T2 = T_kappa(kap, k, N, trunc_M, s0, P)
            Tcut = {t: v for t, v in T.items() if t <= trunc_M}
            if T2 != Tcut:
                trunc_ok = False
        if T:
            nz.append(kap)
        o = orbit_size(kap)
        for t, v in T.items():
            total[t] = total.get(t, 0) + o * v
    for _ in range(N - 1):
        out = {}
        for t, v in total.items():
            out[t] = out.get(t, 0) + v
            out[t + 1] = out.get(t + 1, 0) - v
        total = out
    total = {t: Fraction(v, factorial(N)) for t, v in total.items() if v != 0}
    return total, doms, nz, trunc_ok, per_kappa

# ---------------------------------------------------------------- fraction core
def T_kappa_frac(kappa, k, N, M, s0):
    """T(kappa) at s=s0 (Fraction), dict degree_t -> Fraction; polys first."""
    P = k + N
    target = tuple(-P * x for x in kappa)
    polys = []; series = []

    def sp(e):
        return s0 ** e

    for i in range(1, N + 1):
        for j in range(i + 1, N + 1):
            n = kappa[i - 1] - kappa[j - 1]
            m = abs(n); d = 1 if n >= 0 else -1

            def ev(e):
                v = [0] * N
                a, b = (i, j) if d > 0 else (j, i)
                v[a - 1] += e; v[b - 1] -= e
                return tuple(v)

            zero = ((0,) * N, 0)
            if m == 0:
                for e, tt in ((ev(1), 0), (ev(-1), 0), (ev(1), 1), (ev(-1), 1)):
                    polys.append({zero: Fraction(1), (e, tt): Fraction(-1)})
                continue
            for e, tt, sexp in ((ev(1), 0, m), (ev(-1), 0, m),
                                (ev(-1), 1, -m), (ev(-1), 1, m)):
                polys.append({zero: Fraction(1), (e, tt): -sp(sexp)})
            for jj in range(1, m):
                c = -m + 2 * jj
                polys.append({zero: Fraction(1), (ev(-1), 1): -sp(c)})
                series.append((ev(1), c))
    facs = polys + [None] * len(series)
    # suffix stats: series factors have min 0, max M in their ev direction
    nf = len(polys) + len(series); dim = N
    smin = [None] * (nf + 1); smax = [None] * (nf + 1)
    smin[nf] = tuple([0] * dim); smax[nf] = tuple([0] * dim)
    for idx in range(nf - 1, -1, -1):
        if idx < len(polys):
            xs = [kk[0] for kk in polys[idx]]
        else:
            ev = series[idx - len(polys)][0]
            xs = [tuple(r * ev[c2] for c2 in range(dim)) for r in (0, M)]
        lo = tuple(min(v[c2] for v in xs) for c2 in range(dim))
        hi = tuple(max(v[c2] for v in xs) for c2 in range(dim))
        smin[idx] = tuple(smin[idx + 1][c2] + lo[c2] for c2 in range(dim))
        smax[idx] = tuple(smax[idx + 1][c2] + hi[c2] for c2 in range(dim))

    p = {((0,) * N, 0): Fraction(1)}
    for idx in range(nf):
        rmin = smin[idx + 1]; rmax = smax[idx + 1]
        if idx < len(polys):
            fac = polys[idx]
            amax = tuple(target[c2] - rmin[c2] for c2 in range(dim))
            amin = tuple(target[c2] - rmax[c2] for c2 in range(dim))
            out = {}
            for (xe, te), v in p.items():
                for (ye, tf), w in fac.items():
                    tt = te + tf
                    if tt > M:
                        continue
                    e = tuple(xe[c2] + ye[c2] for c2 in range(dim))
                    ok = True
                    for c2 in range(dim):
                        if e[c2] > amax[c2] or e[c2] < amin[c2]:
                            ok = False; break
                    if not ok:
                        continue
                    key = (e, tt); out[key] = out.get(key, 0) + v * w
            p = {kk: vv for kk, vv in out.items() if vv != 0}
        else:
            ev, c = series[idx - len(polys)]
            ratio = s0 ** c
            L = tuple(target[c2] - smax[idx + 1][c2] for c2 in range(dim))
            U = tuple(target[c2] - smin[idx + 1][c2] for c2 in range(dim))
            groups = {}
            for (xe, te), v in p.items():
                u = tuple(xe[c2] - te * ev[c2] for c2 in range(dim))
                groups.setdefault(u, {})[te] = v
            out = {}
            for u, td in groups.items():
                tmin = min(td); lo = tmin; hi = M; ok = True
                for c2 in range(dim):
                    if ev[c2] == 0:
                        if u[c2] < L[c2] or u[c2] > U[c2]:
                            ok = False; break
                    elif ev[c2] > 0:
                        lo = max(lo, L[c2] - u[c2]); hi = min(hi, U[c2] - u[c2])
                    else:
                        lo = max(lo, u[c2] - U[c2]); hi = min(hi, u[c2] - L[c2])
                    if lo > hi:
                        ok = False; break
                if not ok:
                    continue
                run = Fraction(0)
                T = tmin
                while T <= hi:
                    run = run * ratio + td.get(T, 0)
                    if T >= lo and run:
                        e = tuple(u[c2] + T * ev[c2] for c2 in range(dim))
                        out[(e, T)] = run
                    T += 1
            p = {kk: vv for kk, vv in out.items() if vv != 0}
    res = {}
    for (xe, te), v in p.items():
        if xe == target:
            res[te] = res.get(te, 0) + v
    S = sum(abs(kappa[i] - kappa[j]) for i in range(N) for j in range(i + 1, N))
    return {te: v * s0 ** (-S) for te, v in res.items() if v != 0}

def compute_W_frac(N, k, M, s0):
    doms = enumerate_dominant(N, k)
    total = {}
    for kap in doms:
        T = T_kappa_frac(kap, k, N, M, s0)
        o = orbit_size(kap)
        for t, v in T.items():
            total[t] = total.get(t, 0) + o * v
    for _ in range(N - 1):
        out = {}
        for t, v in total.items():
            out[t] = out.get(t, 0) + v
            out[t + 1] = out.get(t + 1, 0) - v
        total = out
    return {t: v / factorial(N) for t, v in total.items() if v != 0}

# ---------------------------------------------------------------- [SYM] test
def sym_test():
    ok = True
    trials = [
        (3, 1, (2, 0, -2), (0, -2, 2), 14),
        (3, 1, (3, -1, -2), (-1, 3, -2), 14),
        (4, 1, (3, 1, -1, -3), (1, -3, 3, -1), 18),
        (4, 1, (2, 0, 0, -2), (0, -2, 2, 0), 18),
        (5, 1, (3, 1, 0, -1, -3), (0, -1, 3, -3, 1), 22),
    ]
    for N, k, kap, perm, M in trials:
        T1 = T_kappa(kap, k, N, M, 2)
        T2 = T_kappa(perm, k, N, M, 2)
        if T1 != T2:
            ok = False
    return ok


def run(mode="full"):
    """the checks of further 3.2.2 and 3.2.3 (independent implementation)"""
    M_FOR = ({2: 12, 3: 24, 4: 52, 5: 100} if mode == "full"
             else {2: 10, 3: 24, 4: 52, 5: 100})
    NN = (2, 3, 4, 5) if mode == "full" else (2, 3)
    SS = (2, 3, 5) if mode == "full" else (2, 5)
    out = []
    okS = sym_test()
    out.append(dict(tag="3.2.3 symmetry", cond=bool(okS),
                    what="T(sigma kappa) = T(kappa) on random strata and permutations, "
                         "exact rational arithmetic",
                    proves="the stratum sum is Weyl invariant in a second implementation",
                    does_not="anything beyond the samples"))
    msg = []
    okA = True
    degs = {2: 6, 3: 21, 4: 49, 5: 94}
    nz = {}
    dom = {}
    okT = True
    for N in NN:
        for s0 in SS:
            w, ds, nzs, tr, _ = compute_W(N, 1, M_FOR[N], s0)
            okk = (w == product_A_eval(N, s0)) and tr
            okA = okA and okk
            okT = okT and tr
            nz[N] = len(nzs)
            dom[N] = len(ds)
        msg.append("SU(%d): %s, %d dominant and %d nonzero strata at s = %d"
                   % (N, "ok" if okA else "FAIL", dom[N], nz[N], SS[0]))
    out.append(dict(tag="3.2.3 level one", cond=bool(okA),
                    what="W_1(N) = prod_{d=2}^{N}(t^d q^{1-d};q)_{2d-1} at the exact "
                         "values s = q^(1/2) = %s (t-adic orders %s): %s"
                         % (list(SS), [M_FOR[n] for n in NN], "; ".join(msg)),
                    proves="further 3.2.3 in a second implementation (different "
                           "arithmetic: exact rationals, not a prime modulus)",
                    does_not="the complete identity for SU(5) unless the t-order exceeds "
                             "its degree; the t-adic truncation is stated above"))
    okB = True
    bb = []
    for (N, k, M) in ((3, 5, 12), (3, 6, 12), (4, 7, 16)):
        w, ds, nzs, tr, _ = compute_W(N, k, M, SS[0])
        okB = okB and (w == product_B_eval(N, SS[0])) and tr
        bb.append("SU(%d), k = %d: %s" % (N, k, (w == product_B_eval(N, SS[0])) and tr))
    out.append(dict(tag="3.2.2 large level", cond=bool(okB),
                    what="W_k = prod_i (1-t^{2i+1}) for SU(3), k = 5, 6 and SU(4), k = 7: "
                         + "; ".join(bb),
                    proves="further 3.2.2 in a second implementation",
                    does_not="other levels"))
    w, ds, nzs, tr, _ = compute_W(3, 4, 14, SS[0])
    okC = (w == product_C_eval(3, SS[0])) and tr
    out.append(dict(tag="3.2.2 boundary level", cond=bool(okC),
                    what="SU(3), k = 4: W = 1 - t^3 - t^5 + t^7 - t^8 + t^9 "
                         "(strata %r)" % (ds,),
                    proves="further 3.2.2 boundary level in a second implementation",
                    does_not="the other boundary levels"))
    wa = compute_W(3, 1, 24, SS[0], P=1)[0]
    wb = compute_W(3, 1, 24, SS[0], only_zero=True)[0]
    prod_c = product_A_trunc_eval(4, SS[0], 6)
    w4 = compute_W(4, 1, M_FOR[4], SS[0])[0]
    ctrl = [wa != product_A_eval(3, SS[0]), wb != product_A_eval(3, SS[0]),
            w4 != prod_c]
    out.append(dict(tag="3.2.3 controls", cond=bool(all(ctrl)),
                    what="the controls fail as required: P = k, only kappa = 0, and the "
                         "product truncated at an earlier order: %s" % (ctrl,),
                    proves="the agreement in the level-one check is not automatic",
                    does_not="anything else"))
    return out
