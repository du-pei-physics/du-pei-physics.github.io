"""C.2 - C.6: the kernel series, its Taylor coefficients, Proposition eq:product
(paper 3.10) in its three printed forms, the kernel form, and Rogers'
linearisation at integer degree.

All checks are exact: truncated power series in one (or two) variables with
rational coefficients at generic rational q, t, A, B.  The kernel is the one of
eq:kernel (paper 1.5), normalised by the constant (qt;q)_inf, which cancels in
every use below (cf. common.kernel_series).

Not checked here: eq:kernel itself (a definition), the derivation of the
F-normalisation of the kernel beyond C.2(a), and the identification of C.6 with
Rogers' formula for continuous q-ultraspherical polynomials (a citation).

Run:  python3 kernel_series.py [--full]
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import common as C
from common import Fr

rep = C.Report("C.2-C.6 kernel series and the product formula")

q = Fr(2, 7)
t = Fr(3, 5)
A = Fr(5, 11)
B = Fr(7, 13)
D = 8 if C.full(sys.argv) else 6


def Fser(Aval, D=D):
    """F_A(x) = sum_n (1/t)_n (A)_n / ((q)_n (qtA)_n) (qt x)^n   (eq:F)."""
    return [C.poch(q, 1 / t, n) * C.poch(q, Aval, n) / (C.poch(q, q, n) * C.poch(q, q * t * Aval, n))
            * (q * t) ** n for n in range(D + 1)]


def Fprime(Aval, D=D):
    """F'_A(x) = sum_n (qt)_n (A)_n / ((q)_n (A/t)_n) (x/t)^n   (C.6)."""
    return [C.poch(q, q * t, n) * C.poch(q, Aval, n) / (C.poch(q, q, n) * C.poch(q, Aval / t, n))
            * t ** (-n) for n in range(D + 1)]


def Rser(D=D):
    """R(x) = (x/t)_inf/(qt x)_inf."""
    return C.mul(C.Pinf(q, 1 / t, D), C.Pinf_inv(q, q * t, D), D)


def cprime(Cval, Aval, Bval, D=D):
    """the c'_k of eq:product (paper 3.10)."""
    return [t ** (-k) * C.poch(q, q * t, k) * C.poch(q, q * t * t * Aval, k) * C.poch(q, q * t * t * Bval, k)
            * C.poch(q, Cval * q ** k, k) /
            (C.poch(q, q, k) * C.poch(q, q * t * Aval, k) * C.poch(q, q * t * Bval, k)
             * C.poch(q, Cval * t * q ** k, k)) for k in range(D + 1)]


def bailey_alpha(a, beta, D=D):
    """the inverse Bailey transform of C.1 (War (2.4)), as printed."""
    out = []
    for n in range(D + 1):
        s = sum(C.poch(q, a, n + j) * (-1) ** (n - j) * q ** ((n - j) * (n - j - 1) // 2)
                / C.qfact(q, n - j) * beta[j] for j in range(n + 1))
        out.append((1 - a * q ** (2 * n)) / (1 - a) * s)
    return out


def is_bailey(a, alpha, beta, D=D):
    return all(beta[m] == sum(alpha[r] / (C.qfact(q, m - r) * C.poch(q, a * q, m + r))
                              for r in range(m + 1)) for m in range(D + 1))


# ==========================================================================
# C.2 (a)
# ==========================================================================
def kernel_edgehalf(q, t, D):
    """the eq:edgehalf form of the kernel, as a table of coefficients of x^i y^j."""
    px = C.mul(C.Pinf(q, 1 / t, D), C.Pinf_inv(q, q * t, D), D)          # (x/t)_inf/(qtx)_inf
    py = C.mul(C.Pinf(q, q, D), C.Pinf_inv(q, q * t, D), D)              # (qy)_inf/(qty)_inf
    rows = [[Fr(0)] * (D + 1) for _ in range(D + 1)]
    for n in range(D + 1):
        coef = C.mul(C.polypoch(q, q * t, n, D), C.inv(C.polypoch(q, q, n, D), D), D)   # (qty)_n/(qy)_n
        coef = [v * C.poch(q, q * t, n) / C.qfact(q, n) * t ** (-n) for v in coef]
        for j in range(D + 1):
            inner = C.mul(py, coef, D)[j]
            rows[n][j] += inner
    out = [[Fr(0)] * (D + 1) for _ in range(D + 1)]
    for a in range(D + 1):
        for b in range(D + 1):
            v = rows[a][b]
            if v == 0:
                continue
            for i in range(D + 1 - a):
                if px[i]:
                    out[a + i][b] += v * px[i]
    return out


rep.check(kernel_edgehalf(q, t, D) == C.kernel_branch(q, t, D),
          "C.2(a) Kt(x,y) = Kt(0,y)F_{y/t}(x) equals the eq:edgehalf form of the kernel, x^i y^j, i,j <= %d" % D,
          "the branch form C.2(a) and the second printed form of the kernel (eq:edgehalf) agree through degree %d" % D,
          "both sides keep only n <= %d of the inner sum, so this is consistency of two printed forms, not a proof; "
          "the sum of eq:kernel is not compared, because its constant term in x is an infinite sum (that is the content of C.2(a))" % D)

# ==========================================================================
# C.2 (b):  F_A(x) = R(x) * 2phi1(qt, qt^2A; qtA; q, x/t)
# ==========================================================================
phi21 = [C.poch(q, q * t, n) * C.poch(q, q * t * t * A, n)
         / (C.poch(q, q, n) * C.poch(q, q * t * A, n)) * (1 / t) ** n for n in range(D + 1)]
rep.check(Fser(A) == C.mul(Rser(), phi21, D),
          "C.2(b) F_A = R * 2phi1(qt, qt^2A; qtA; q, x/t), coefficients of x^0..x^%d, exact" % D,
          "the Heine form of F_A printed in C.2(b) holds at one rational (q,t,A)",
          "nothing at other parameters, and it does not re-derive Heine's transformation")

# ==========================================================================
# C.3: Taylor coefficients and Bailey partners
# ==========================================================================
beta_seed = [Fr(1) / C.qfact(q, 2 * m) for m in range(D + 1)]
a3 = A * t
alpha_seed = bailey_alpha(a3, beta_seed)
rep.check(is_bailey(a3, alpha_seed, beta_seed),
          "C.3 beta_m = 1/(q)_{2m} is a Bailey pair relative to a = At, m <= %d, exact" % D,
          "the pair used in C.3/C.4 satisfies the Bailey relation for m <= %d" % D,
          "nothing about a closed form of alpha for generic a")

ok = True
left_ser = [Fr(0)] * (D + 1)
for n in range(D + 1):
    cn = ((-1) ** n * q ** (-n * (n - 1) // 2) * C.poch(q, A * q ** n, n) * C.poch(q, q * t, n)
          * alpha_seed[n] / C.poch(q, a3 * q, 2 * n))
    Fn = Fser(A * q ** (2 * n), D)
    for j in range(D + 1 - n):
        left_ser[n + j] += cn * Fn[j]
for M in range(D + 1):
    rhs = sum(q ** j * C.poch(q, q ** (-M), j) * C.poch(q, A * q ** M, j) * C.poch(q, q * t, j)
              / C.qfact(q, j) * beta_seed[j] for j in range(M + 1))
    ok = ok and left_ser[M] == rhs
rep.check(ok,
          "C.3 [x^M] sum_n c_n x^n F_{Aq^{2n}} = sum_j q^j (q^{-M})_j(Aq^M)_j(qt)_j/(q)_j beta_j, M <= %d, exact" % D,
          "the Taylor-coefficient identity printed in C.3 holds for M <= %d for one Bailey pair" % D,
          "nothing beyond M = %d, and only one pair" % D)


def aqp(n):
    """(aq)_n with (aq)_{-1} = 1/(1-a), as in the proof of C.3."""
    return C.poch(q, a3 * q, n) if n >= 0 else 1 / (1 - a3)


def Sj_check(M, j):
    """the four equalities of the proof of C.3 that define S_j."""
    coef = Fr(0)
    for n in range(j, M + 1):
        al = ((1 - a3 * q ** (2 * n)) * aqp(n + j - 1) * (-1) ** (n - j)
              * q ** ((n - j) * (n - j - 1) // 2) / C.qfact(q, n - j))
        cn = ((-1) ** n * q ** (-n * (n - 1) // 2) * C.poch(q, A * q ** n, n) * C.poch(q, q * t, n)
              / C.poch(q, a3 * q, 2 * n) * al)
        u = ((q * t) ** (M - n) * C.poch(q, 1 / t, M - n) * C.poch(q, A * q ** (2 * n), M - n)
             / (C.qfact(q, M - n) * C.poch(q, q * t * A * q ** (2 * n), M - n)))
        coef += cn * u
    L = M - j
    ap = a3 * q ** (2 * j)
    kappa = (-1) ** j * q ** (-j * (j - 1) // 2) * (q * t) ** (-j) * C.poch(q, q * t, j) / C.poch(q, A, j)
    pref = C.poch(q, 1 / t, L) * C.poch(q, A, M + j) * kappa * aqp(2 * j - 1) / (C.qfact(q, L) * aqp(M + j))
    ssum = sum((1 - ap * q ** (2 * i)) * C.poch(q, ap, i) * C.poch(q, q ** (-L), i)
               * C.poch(q, A * q ** (M + j), i) * C.poch(q, q ** (j + 1) * t, i)
               / (C.qfact(q, i) * C.poch(q, ap * q ** (L + 1), i) * C.poch(q, t * q ** (1 - L), i)
                  * C.poch(q, A * q ** j, i)) * q ** (-i * j) for i in range(L + 1))
    Sj = pref * ssum
    closed = ((q * t) ** (-M) * C.qfact(q, M) / C.poch(q, A, M) * (-1) ** j * q ** (j * (j + 1) // 2 - M * j)
              * C.poch(q, q * t, j) * C.poch(q, A, M + j) / (C.qfact(q, M - j) * C.qfact(q, j)))
    final = (q ** j * C.poch(q, q ** (-M), j) * C.poch(q, A * q ** M, j) * C.poch(q, q * t, j)
             / C.qfact(q, j))
    sum65 = ((1 - ap) * C.poch(q, ap * q, L) * C.poch(q, q ** (-M), L)
             / (C.poch(q, t * q ** (1 - L), L) * C.poch(q, A * q ** j, L)))
    return (coef == (q * t) ** M * Sj, Sj == closed, (q * t) ** M * closed == final, ssum == sum65)


rep.check(all(all(Sj_check(M, j)) for M in range(D + 1) for j in range(M + 1)),
          "C.3 the four intermediate equalities defining S_j (proof of C.3), M <= %d, exact" % D,
          "the coefficient of beta_j, the closed form of S_j and the 6phi5 evaluation of its inner sum agree as printed",
          "nothing beyond M = %d; the 6phi5 sum itself is checked in C.1" % D)

# ==========================================================================
# C.4: eq:product in its three printed forms
# ==========================================================================
Cv = q * t * t * A * B
cP = cprime(Cv, A, B)
lhs = C.mul(C.mul(Fser(A), Fser(B), D), C.inv(Rser(), D), D)
rhs = [Fr(0)] * (D + 1)
for k in range(D + 1):
    Fk = Fser(Cv * q ** (2 * k), D)
    for j in range(D + 1 - k):
        rhs[k + j] += cP[k] * Fk[j]
rep.check(lhs == rhs,
          "C.4 (product form) F_A F_B / R = sum_k c'_k x^k F_{Cq^{2k}}, C = qt^2AB, x^0..x^%d, exact" % D,
          "eq:product (paper 3.10) holds in the F-form at one rational (q,t,A,B)",
          "nothing at other parameters, and nothing about convergence of the right side")

ok = True
for M in range(D + 1):
    racah = sum(C.poch(q, q ** (-M), j) * C.poch(q, Cv * q ** M, j) * C.poch(q, q * t, j) * C.poch(q, 1 / t, j)
                / (C.qfact(q, j) ** 2 * C.poch(q, q * t * A, j) * C.poch(q, q * t * B, j)) * q ** j
                for j in range(M + 1))
    ok = ok and lhs[M] == racah
rep.check(ok,
          "C.4 (q-Racah form) [x^M]F_AF_B/R = sum_j (q^{-M})_j(Cq^M)_j(qt)_j(1/t)_j q^j/((q)_j^2(qtA)_j(qtB)_j), M <= %d, exact" % D,
          "the q-Racah form printed in C.4 holds for M <= %d" % D,
          "nothing beyond M = %d" % D)

a4 = Cv * t
beta4 = [C.poch(q, 1 / t, m) / (C.qfact(q, m) * C.poch(q, q * t * A, m) * C.poch(q, q * t * B, m))
         for m in range(D + 1)]
rep.check(is_bailey(a4, bailey_alpha(a4, beta4), beta4),
          "C.4 (Bailey form) beta_m = (1/t)_m/((q)_m(qtA)_m(qtB)_m) is a Bailey pair relative to Ct, m <= %d, exact" % D,
          "the Bailey partner of F_AF_B/R relative to Ct is as printed, for m <= %d" % D,
          "nothing beyond m = %d, and no closed form of alpha" % D)

# ==========================================================================
# C.5: the kernel form, read in the F-normalisation of C.2(a)
# ==========================================================================
X = Fr(3, 8)
Y = Fr(4, 9)
Xi = q * t * X * Y                     # Xi_k = t C q^{2k} = qt X Y q^{2k}
ok = (Xi / t == q * X * Y)   # Xi_k/t = C q^{2k} with C = qXY = qt^2 (X/t)(Y/t)
l5 = C.mul(C.mul(Fser(X / t, D), Fser(Y / t, D), D), C.inv(Rser(), D), D)
cP5 = cprime(q * X * Y, X / t, Y / t, D)
r5 = [Fr(0)] * (D + 1)
for k in range(D + 1):
    Fk = Fser(Xi / t * q ** (2 * k), D)
    for j in range(D + 1 - k):
        r5[k + j] += cP5[k] * Fk[j]
rep.check(ok and l5 == r5,
          "C.5 (kernel form) Kt(Z,X)Kt(Z,Y)/R(Z) = sum_k c_k Z^k Kt(Z,Xi_k) with Xi_k = qtXYq^{2k}, Z^0..Z^%d, exact" % D,
          "with C.2(a) and the printed definition of Xi_k, the kernel form used in B.3 Step 2 is the product formula C.4",
          "it is a restatement of C.4 through C.2(a); the constants Kt(0,.) cancel and are not computed")

# ==========================================================================
# C.6: Rogers' linearisation at integer degree
# ==========================================================================
ok = True
for m in range(0, 5):
    for n in range(0, 5):
        Av, Bv = q ** (-m) / (q * t * t), q ** (-n) / (q * t * t)
        cP6 = cprime(q ** (-m - n) / (q * t * t), Av, Bv, D)
        l6 = C.mul(Fprime(q ** (-m), D), Fprime(q ** (-n), D), D)
        r6 = [Fr(0)] * (D + 1)
        for k in range(D + 1):
            Fk = Fprime(q ** (-m - n) * q ** (2 * k), D)
            for j in range(D + 1 - k):
                r6[k + j] += cP6[k] * Fk[j]
        ok = ok and l6 == r6
rep.check(ok,
          "C.6 F'_{q^{-m}} F'_{q^{-n}} = sum_k c'_k x^k F'_{q^{-m-n}q^{2k}}, m,n <= 4, exact",
          "Rogers' linearisation holds in the form of C.6 for m,n <= 4 at one rational (q,t)",
          "nothing for m,n > 4; the identification with continuous q-ultraspherical polynomials is cited, not checked")

print("")
sys.exit(0 if rep.finish() else 1)
