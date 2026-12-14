"""Section 3.4: the mock side at k = 2 (further 3.4.1 and 3.4.2).

The k-fold sums of the paper (thm:bailey, conj:minus) at k = 2, for
Sigma(2,3,13) and Sigma(2,3,11):

    S = sum_m (-1)^m q^{m(m+1)/2} (qt;q)_m beta_m,
    beta_m = sum_{r<=m} (qt)^r q^{r^2} b_r/(q;q)_{m-r},

with b_r = 1/(q;q)_{2r} (Sigma(2,3,13)) or b_r = t^{-r} q^{r^2-r}/(q;q)_{2r}
(Sigma(2,3,11)); at k = 1 the same terms give Sigma(2,3,7) and Sigma(2,3,5).

3.4.1: the m-th term, mirrored by (q,t) -> (1/q,1/t) and evaluated at t = 1, is
a rational function of q whose order at q = 0 tends to -infinity; the orders
are computed here exactly (integer series).  3.4.2: the squarefree parts of
the discriminants of the three binary forms y^2/8 - x^2/(4p), 3p y^2 - x^2 and
(2n-1)^2 - 8m^2 (p = 11) are 22, 33 and 2.
"""
import sympy as sp


def series_ratio(num, dens, L):
    """(q;q)_num / prod (q;q)_d as an integer power series of length L"""
    s = [0] * L
    s[0] = 1
    for i in range(1, num + 1):
        for j in range(L - 1, i - 1, -1):
            s[j] -= s[j - i]
    for d in dens:
        for i in range(1, d + 1):
            for j in range(i, L):
                s[j] += s[j - i]
    return s


def tri(n):
    return n * (n + 1) // 2


def mirrored_order(kind, k, m):
    """order at q = 0 of the m-th term after q -> 1/q, t = 1 (exact)"""
    terms = []
    if k == 1:
        e0 = tri(m) + (m * m - m if kind == "-" else 0)
        terms.append((1, -e0 - tri(m) + tri(2 * m), (m, [2 * m])))
    else:
        for r in range(m + 1):
            e0 = tri(m) + r + r * r + (r * r - r if kind == "-" else 0)
            terms.append(((-1) ** (m - r), -e0 - tri(m) + tri(m - r) + tri(2 * r),
                          (m, [m - r, 2 * r])))
    lo = min(e for _, e, _ in terms)
    L = max(e for _, e, _ in terms) - lo + 80
    tot = [0] * L
    for sg, e, (a, b) in terms:
        ser = series_ratio(a, b, L)
        for j in range(L - (e - lo)):
            tot[j + e - lo] += sg * ser[j]
    nz = [j for j in range(L) if tot[j]]
    if not nz:
        raise RuntimeError("cancellation beyond the expansion length")
    return lo + nz[0]


def sqfree(n):
    n = abs(n)
    r = 1
    for p, e in sp.factorint(n).items():
        if e % 2:
            r *= p
    return r


def run(mode="full"):
    """the checks of 3.4.1 and 3.4.2"""
    M = 16 if mode == "full" else 10
    out = []
    for kind, name, want in (("+", "Sigma(2,3,13)", -159), ("-", "Sigma(2,3,11)", -79)):
        vals = [mirrored_order(kind, 2, m) for m in range(M + 1)]
        dec = all(min(vals[i + 1:i + 4]) < min(vals[:i + 1]) for i in range(2, M - 2))
        ok = dec and (vals[M] == want if mode == "full" else vals[M] < -20)
        out.append(dict(
            tag="3.4.1 " + name,
            cond=bool(ok),
            what="orders at q = 0 of the mirrored m-th terms at t = 1, m = 0..%d: %s"
                 % (M, vals),
            proves="the termwise mirror image of the k = 2 sum of %s has no q-adic "
                   "limit (a new minimum within every three steps from m = 2%s)"
                   % (name, "; order %d at m = %d" % (vals[M], M) if mode == "full" else ""),
            does_not="that the refined series itself diverges, or anything about a "
                     "non-termwise (resummed) mock side"))
    # negative control: at k = 1 the orders are nonnegative and increasing
    ok1 = True
    vals1 = {}
    for kind, name in (("+", "Sigma(2,3,7)"), ("-", "Sigma(2,3,5)")):
        vals1[name] = [mirrored_order(kind, 1, m) for m in range(M + 1)]
        ok1 = ok1 and min(vals1[name]) >= 0 and all(vals1[name][i + 1] > vals1[name][i]
                                                    for i in range(1, M))
    out.append(dict(
        tag="3.4.1 control k=1",
        cond=bool(ok1),
        what="the same orders at k = 1: %s" % (vals1,),
        proves="the divergence is a k >= 2 phenomenon: at k = 1 the mirrored terms "
               "converge (orders 0,1,4,9,... and 0,1,2,3,...)",
        does_not="anything about k >= 3"))
    # cross-check of the exponent bookkeeping, symbolically, for m <= 4
    q = sp.symbols("q")
    poch = lambda a, n: sp.prod([1 - a * q**i for i in range(n)]) if n > 0 else sp.Integer(1)
    okx = True
    for kind in "+-":
        for m in range(0, 5):
            f = sum((-1) ** m * q ** (tri(m) + r + r * r + (r * r - r if kind == "-" else 0))
                    * poch(q, m) / (poch(q, m - r) * poch(q, 2 * r)) for r in range(m + 1))
            g = sp.cancel(sp.together(f.subs(q, 1 / q)))
            n1, d1 = sp.fraction(g)
            o = (min(mm[0] for mm in sp.Poly(n1, q).monoms())
                 - min(mm[0] for mm in sp.Poly(d1, q).monoms()))
            okx = okx and o == mirrored_order(kind, 2, m)
    out.append(dict(
        tag="3.4.1 exponents",
        cond=bool(okx),
        what="the exponent bookkeeping agrees with a direct symbolic computation of "
             "the mirrored terms for m <= 4",
        proves="the reported orders are orders of the actual mirrored terms",
        does_not="order by order beyond m = 4"))
    # 3.4.2
    x, y = sp.symbols("x y")
    p_ = 11
    forms = {"Jagadale y^2/8 - x^2/(4p)": y**2 / 8 - x**2 / (4 * p_),
             "3p y^2 - x^2": 3 * p_ * y**2 - x**2,
             "(2n-1)^2 - 8m^2": x**2 - 8 * y**2}
    cls = {}
    for nm, f in forms.items():
        a = sp.Rational(sp.Poly(f, x, y).coeff_monomial(x**2))
        c = sp.Rational(sp.Poly(f, x, y).coeff_monomial(y**2))
        num, den = sp.fraction(-4 * a * c)
        cls[nm] = sqfree(num * den)
    out.append(dict(
        tag="3.4.2 discriminants",
        cond=sorted(cls.values()) == [2, 22, 33],
        what="squarefree classes of the discriminants of the three binary forms: %s"
             % ({k: v for k, v in cls.items()},),
        proves="the forms y^2/8 - x^2/(4p), 3p y^2 - x^2 and (2n-1)^2 - 8m^2 live over "
               "Q(sqrt 22), Q(sqrt 33) and Q(sqrt 2), which are three different real "
               "quadratic fields",
        does_not="that the forms are pairwise inequivalent as quadratic forms over Q "
                 "beyond what their discriminants show, nor any statement about the "
                 "mock side itself"))
    return out
