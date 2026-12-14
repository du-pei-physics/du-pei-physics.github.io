"""Uniqueness of the kernel equations (details B.5, Proposition prop:unique).

Unknowns: a symmetric kernel kappa(x,y) = sum c_ij x^i y^j with c_00 = 1 and boundary
b_i = c_i0, and rho = 1/phi = sum rho_r y^r with rho_0 = 1.  The equations are

  [E]  c_ab = sum_{m=0}^{min(a,b)} q^{m^2} sum_{i+r+j=m} c_{a-m,i} rho_r c_{j,b-m}   (a,b >= 1),
  [L]  sum_{i+j=n} q^{j(j-1)} t^{-j} (c_ji - c_{j-1,i}) = [w^n] (1-w)/rho,
  [W]  sum_{i+j=n} q^{(j-1)^2} t^{1-j} (c_ji - c_{j-2,i}) = theta q^{1/4} t^{1/2} [w^n] (1-w^2)/rho,
       theta = q^{3/4} t^{1/2}.

With q = s^4, t = u^2 every fractional power is rational, so all arithmetic is exact
(fractions.Fraction).  The script checks:
  [UNIQ1]  [L] determines rho order by order and [E] a symmetric kappa; two different
           boundaries give two different rules, and b = K~(.,0), rho = (1-Y)/R(Y) returns
           the kernel K~ and the true rho;
  [DET]    the 2x2 determinant of the [L],[W] system at order n is
           t^{1-n} q^{(n-1)^2} (q^n - 1), hence nonzero at the tested points;
  [UNIQ2]  [L] + [W] + [E] have the unique solution (K~, rho) through order N, at a generic t
           and at t = 1, q, q^2 (the points where the two equations can degenerate);
  [NC]     with the wrong q-power in [W] the solution misses (K~, rho).
Quick mode: N = 6.  Full mode: N = 8.
"""

import sys
import random
from fractions import Fraction as Fr

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from common import Report, full

N = 8 if full(sys.argv) else 6
REP = Report("Section B.5 (Proposition prop:unique)")
random.seed(7)

PROVES = {
    "UNIQ1": "the recursion [L] determines rho order by order and [E] then a symmetric kappa; two boundaries give two different rules, and the true boundary b = K~(.,0) returns (K~, rho)",
    "DET": "the determinant of the 2x2 system [L],[W] at order n is t^{1-n} q^{(n-1)^2}(q^n-1), so the system is invertible at the tested points",
    "UNIQ2": "the only solution of [L],[W],[E] through order N is the kernel pair (K~, rho), which is Proposition prop:unique (1)-(2) in the tested orders",
    "NC": "with the wrong q-power in [W] the solution is not (K~, rho), so the check distinguishes the correct equation",
}
DOES_NOT = {
    "UNIQ1": "it works order by order through N at the listed rational points; it does not prove convergence or uniqueness beyond N",
    "DET": "nothing about n > N; it is an exact identity at the tested points, not a proof of the formula for all n",
    "UNIQ2": "a truncated formal solution at finitely many rational (q,t); it does not prove Proposition prop:unique for all parameters",
    "NC": "a control only; it does not establish the positive statement",
}


def check(cond, name, tag):
    REP.check(bool(cond), name, PROVES[tag], DOES_NOT[tag])


class Pt:
    """rational point with q = s^Lq, t = u^Lt; qp(r) = q^r, tp(r) = t^r for rational r."""

    def __init__(self, s, Lq, u, Lt):
        self.s, self.Lq, self.u, self.Lt = Fr(s), Lq, Fr(u), Lt
        self.q = self.s ** Lq
        self.t = self.u ** Lt

    def qp(self, r):
        e = Fr(r) * self.Lq
        assert e.denominator == 1
        return self.s ** int(e)

    def tp(self, r):
        e = Fr(r) * self.Lt
        assert e.denominator == 1
        return self.u ** int(e)


def poch(a, q, n):
    p = Fr(1)
    for i in range(n):
        p *= 1 - a * q ** i
    return p


def s_mul(A, B, D):
    C = {}
    for ka, va in A.items():
        for kb, vb in B.items():
            if ka + kb <= D:
                C[ka + kb] = C.get(ka + kb, 0) + va * vb
    return {k: v for k, v in C.items() if v != 0}


def kernel_coeffs(q, t, D):
    """c[i][j] = [x^i y^j] K~(x,y) from K~ = (qy;q)_inf/(qty;q)_inf * 2phi1(1/t,y/t;qy;q,qtx)."""
    pref = {j: poch(1 / t, q, j) * (q * t) ** j / poch(q, q, j) for j in range(D + 1)}
    c = [[Fr(0)] * (D + 1) for _ in range(D + 1)]
    for n in range(D + 1):
        num = {0: Fr(1)}
        for i in range(n):
            num = s_mul(num, {0: Fr(1), 1: -q ** i / t}, D)
        den = {0: Fr(1)}
        for i in range(1, n + 1):
            den = s_mul(den, {j: q ** (i * j) for j in range(D + 1)}, D)
        fn = s_mul(num, den, D)
        fn = {k: v * poch(1 / t, q, n) * (q * t) ** n / poch(q, q, n) for k, v in fn.items()}
        fn = s_mul(fn, pref, D)
        for j, v in fn.items():
            c[n][j] += v
    return c


def R_coeffs(q, t, D):
    return [poch(1 / (q * t * t), q, j) * (q * t) ** j / poch(q, q, j) for j in range(D + 1)]


def inv_series(a, D):
    b = [Fr(0)] * (D + 1)
    b[0] = 1 / a[0]
    for n in range(1, D + 1):
        b[n] = -sum(a[k] * b[n - k] for k in range(1, n + 1)) / a[0]
    return b


def mul_list(a, b, D):
    return [sum(a[k] * b[n - k] for k in range(n + 1)) for n in range(D + 1)]


def E_fill(c, rho, n, q):
    for a in range(1, n):
        b = n - a
        tot = c[a][0] * c[0][b]
        for m in range(1, min(a, b) + 1):
            s = Fr(0)
            for i in range(m + 1):
                for r in range(m + 1 - i):
                    j = m - i - r
                    s += c[a - m][i] * rho[r] * c[j][b - m]
            tot += q ** (m * m) * s
        c[a][b] = tot


def resid_L(c, rho, n, q, t, N):
    lhs = Fr(0)
    for j in range(n + 1):
        i = n - j
        lhs += q ** (j * (j - 1)) * t ** (-j) * (c[j][i] - (c[j - 1][i] if j >= 1 else 0))
    inv = inv_series(rho[:n + 1] + [Fr(0)] * (N - n), N)
    rhs = inv[n] - (inv[n - 1] if n >= 1 else 0)
    return lhs - rhs


def resid_W(c, rho, n, q, t, N, q14, t12, wrong=False):
    theta = q14 ** 3 * t12
    lhs = Fr(0)
    for j in range(n + 1):
        i = n - j
        e = (j * (j - 1)) if wrong else (j - 1) ** 2
        lhs += q ** e * t ** (1 - j) * (c[j][i] - (c[j - 2][i] if j >= 2 else 0))
    inv = inv_series(rho[:n + 1] + [Fr(0)] * (N - n), N)
    rhs = theta * q14 * t12 * (inv[n] - (inv[n - 2] if n >= 2 else 0))
    return lhs - rhs


def solve_from_b(bvec, q, t, N):
    c = [[Fr(0)] * (N + 1) for _ in range(N + 1)]
    rho = [Fr(1)] + [Fr(0)] * N
    c[0][0] = Fr(1)
    for n in range(1, N + 1):
        c[n][0] = c[0][n] = bvec[n]
        E_fill(c, rho, n, q)
        rho[n] = Fr(0)
        r0 = resid_L(c, rho, n, q, t, N)
        rho[n] = -r0
        assert resid_L(c, rho, n, q, t, N) == 0
    return c, rho


def solve_LW(q, t, N, q14, t12, wrong=False):
    c = [[Fr(0)] * (N + 1) for _ in range(N + 1)]
    rho = [Fr(1)] + [Fr(0)] * N
    c[0][0] = Fr(1)
    dets = []
    for n in range(1, N + 1):
        def setv(bn, rn):
            c[n][0] = c[0][n] = bn
            rho[n] = rn
            E_fill(c, rho, n, q)
            return resid_L(c, rho, n, q, t, N), resid_W(c, rho, n, q, t, N, q14, t12, wrong)

        L00, W00 = setv(Fr(0), Fr(0))
        L10, W10 = setv(Fr(1), Fr(0))
        L01, W01 = setv(Fr(0), Fr(1))
        a11, a12, a21, a22 = L10 - L00, L01 - L00, W10 - W00, W01 - W00
        det = a11 * a22 - a12 * a21
        dets.append(det)
        if det == 0:
            return None, None, dets
        bn = (-L00 * a22 + a12 * W00) / det
        rn = (-a11 * W00 + a21 * L00) / det
        L, W = setv(bn, rn)
        assert L == 0 and W == 0
    return c, rho, dets


cases = [("generic t = 2/3", Pt(Fr(1, 2), 4, Fr(2, 3), 2)),
         ("generic t = 3/4", Pt(Fr(2, 5), 4, Fr(3, 4), 2)),
         ("t = 1", Pt(Fr(1, 2), 4, Fr(1), 2)),
         ("t = q", Pt(Fr(1, 2), 4, Fr(1, 4), 2)),
         ("t = q^2", Pt(Fr(1, 2), 4, Fr(1, 16), 2))]

for name, P in cases:
    q, t = P.q, P.t
    q14, t12 = P.qp(Fr(1, 4)), P.tp(Fr(1, 2))
    assert q14 ** 4 == q and t12 ** 2 == t
    Kt = kernel_coeffs(q, t, N)
    Rw = R_coeffs(q, t, N)
    rho_true = mul_list([Fr(1), Fr(-1)] + [Fr(0)] * (N - 1), inv_series(Rw, N), N)

    sols = []
    ok = True
    for trial in range(2):
        bvec = [Fr(1)] + [Fr(random.randint(-3, 3), random.randint(1, 4)) for _ in range(N)]
        c, rho = solve_from_b(bvec, q, t, N)
        okL = all(resid_L(c, rho, n, q, t, N) == 0 for n in range(N + 1))
        okE = True
        for a in range(N + 1):
            for b in range(N + 1 - a):
                tot = Fr(0)
                for m in range(0, min(a, b) + 1):
                    s = Fr(0)
                    for i in range(m + 1):
                        for r in range(m + 1 - i):
                            s += c[a - m][i] * rho[r] * c[m - i - r][b - m]
                    tot += q ** (m * m) * s
                if tot != c[a][b]:
                    okE = False
        sym = all(c[i][j] == c[j][i] for i in range(N + 1) for j in range(N + 1 - i))
        sols.append((c, rho))
        ok = ok and okL and okE and sym
    c, rho = solve_from_b([Kt[n][0] for n in range(N + 1)], q, t, N)
    ok = ok and rho == rho_true and all(c[i][j] == Kt[i][j] for i in range(N + 1) for j in range(N + 1 - i))
    ok = ok and sols[0][1] != sols[1][1]
    check(ok, "[UNIQ1] %s: random b gives a symmetric rule; two boundaries differ; b = K~(.,0) returns (K~,rho), order %d" % (name, N), "UNIQ1")

    c, rho, dets = solve_LW(q, t, N, q14, t12)
    okdet = all(dets[n - 1] == t ** (1 - n) * q ** ((n - 1) ** 2) * (q ** n - 1) for n in range(1, N + 1))
    check(okdet, "[DET] %s: determinant t^(1-n) q^((n-1)^2)(q^n-1), n <= %d" % (name, N), "DET")

    ok = c is not None and rho == rho_true and all(c[i][j] == Kt[i][j] for i in range(N + 1) for j in range(N + 1 - i))
    check(ok, "[UNIQ2] %s: [L]+[W]+[E] have the unique solution (K~,rho), order %d" % (name, N), "UNIQ2")

    cw, rw, _ = solve_LW(q, t, N, q14, t12, wrong=True)
    check((cw is None) or (rw != rho_true), "[NC] %s: wrong q-power in [W] does not reproduce (K~,rho)" % name, "NC")

print("")
sys.exit(0 if REP.finish() else 1)
