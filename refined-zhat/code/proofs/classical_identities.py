"""C.1 (classical identities) and the list of identities used in B.3.2.

Each identity is checked in the form printed on the details page (section C.1,
and the list "Identities used" of B.3.2) at a generic rational value of the
parameters.  The DLMF locator of each is named in the title of its check; the
locators themselves were read at the source and are cited, not checked here.

Two kinds of check, and every check says which kind it is:

  * "exact": the identity is compared coefficientwise in a series variable, so
    each comparison is an equality of exact rationals.  Used only where every
    coefficient of every side is a *finite* sum (terminating sums, or a product
    of one Theta-type factor with a geometric factor).
  * "60 digits": a single infinite sum, evaluated with mpmath at 60 digits at
    sample points; the truncation is checked by comparing two truncation
    lengths (they must agree to 45 digits).

What the checks do not do: they do not prove any of the identities in general,
they verify one specialisation each (finitely many coefficients, or one
numerical point); and no check decides which DLMF formula is the right
generalisation of the printed one.

Run:  python3 classical_identities.py [--full]
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mpmath as mp

import common as C
from common import Fr

mp.mp.dps = 60
rep = C.Report("C.1 classical identities")

# generic rational parameters
q = Fr(2, 7)
t = Fr(3, 5)
a0 = Fr(5, 11)     # free parameters of the non-terminating identities
b0 = Fr(4, 9)
c0 = Fr(-3, 7)
D = 8 if C.full(sys.argv) else 6


def phi(q, nums, dens, z, n):
    """sum_{k=0}^{n} prod(nums : q-Pochhammer) / prod(dens) * z^k /(q)_k."""
    s = Fr(0)
    for k in range(n + 1):
        term = Fr(1)
        for x in nums:
            term *= C.poch(q, x, k)
        for x in dens:
            term /= C.poch(q, x, k)
        s += term / C.qfact(q, k) * z ** k
    return s


# ==========================================================================
# (QB) the q-binomial theorem, DLMF 17.2.37
#      sum_i (a)_i z^i/(q)_i = (az)_inf/(z)_inf
# ==========================================================================
lhs = [C.poch(q, a0, i) / C.qfact(q, i) for i in range(D + 1)]
rhs = C.mul(C.Pinf(q, a0, D), C.Pinf_inv(q, 1, D), D)
rep.check(lhs == rhs,
          "(QB) q-binomial theorem [DLMF 17.2.37], coefficients of z^0..z^%d, exact" % D,
          "the printed (QB) holds at one rational q and one rational a, coefficientwise in z",
          "nothing about other q or a; z is formal, so convergence is not tested")

# ==========================================================================
# (E) the q-binomial inversion, the case c = 0 of DLMF 17.6.3, in both forms
# ==========================================================================
rep.check(all(a0 ** n / C.qfact(q, n) ==
              sum((-1) ** i * q ** (i * (i + 1) // 2 - n * i) * C.poch(q, a0, i)
                  / (C.qfact(q, i) * C.qfact(q, n - i)) for i in range(n + 1))
              for n in range(D + 1)),
          "(E) coefficient form of the q-binomial inversion [DLMF 17.6.3 at c=0], n <= %d, exact" % D,
          "the inversion identity printed in B.3.2 holds exactly for n <= %d" % D,
          "nothing beyond n = %d" % D)

lhs_w = C.Pinf_inv(q, a0, D)          # 1/(x w)_inf, x = a0 kept as a parameter
rhs_w = [Fr(0)] * (D + 1)
for i in range(D + 1):
    ser = C.Pinf_inv(q, q ** (-i), D)                          # 1/(w q^{-i})_inf in w
    coef = (-1) ** i * q ** (-i * (i - 1) // 2) * C.poch(q, a0, i) / C.qfact(q, i)
    for e in range(D + 1 - i):
        rhs_w[i + e] += coef * ser[e]
rep.check(lhs_w == rhs_w,
          "(E) w-form 1/(xw)_inf = sum_i (-1)^i q^{-i(i-1)/2}(x)_i w^i/((q)_i(wq^{-i})_inf), w^0..w^%d, exact" % D,
          "the printed w-form of (E) holds coefficientwise in w, x kept as a parameter",
          "nothing about convergence of the right side for general x")

# ==========================================================================
# (CV) the q-Chu-Vandermonde sum, DLMF 17.6.2, terminating
# ==========================================================================
rep.check(all(phi(q, [q ** (-n), b0], [c0], c0 * q ** n / b0, n) ==
              C.poch(q, c0 / b0, n) / C.poch(q, c0, n) for n in range(D + 1)),
          "(CV) q-Chu-Vandermonde [DLMF 17.6.2], n <= %d, exact" % D,
          "the printed (CV) holds exactly for n <= %d at one rational (q,b,c)" % D,
          "nothing beyond n = %d" % D)

# ==========================================================================
# (T3) transformation of terminating 3phi2 series, DLMF 17.9.10
# ==========================================================================
d0, e0 = Fr(6, 11), Fr(-5, 9)


def t3(n, b, c, d, e):
    left = phi(q, [q ** (-n), b, c], [d, e], d * e * q ** n / (b * c), n)
    right = (C.poch(q, e / c, n) / C.poch(q, e, n) *
             phi(q, [q ** (-n), c, d / b], [d, c * q ** (1 - n) / e], q, n))
    return left == right


rep.check(all(t3(n, b0, c0, d0, e0) for n in range(D + 1)),
          "(T3) terminating 3phi2 transformation [DLMF 17.9.10], n <= %d, exact" % D,
          "the printed (T3) holds exactly for n <= %d at one rational point" % D,
          "nothing beyond n = %d, and only one point" % D)

# ==========================================================================
# (S6) the terminating very-well-poised 6phi5 sum, DLMF 17.7.16 with d = q^{-n}
# ==========================================================================
def s6(n, a, b, c):
    s = Fr(0)
    for k in range(n + 1):
        num = ((1 - a * q ** (2 * k)) * C.poch(q, a, k) * C.poch(q, b, k)
               * C.poch(q, c, k) * C.poch(q, q ** (-n), k))
        den = ((1 - a) * C.qfact(q, k) * C.poch(q, a * q / b, k)
               * C.poch(q, a * q / c, k) * C.poch(q, a * q ** (n + 1), k))
        s += num / den * (a * q ** (n + 1) / (b * c)) ** k
    return s


rep.check(all(s6(n, a0, b0, c0) ==
              C.poch(q, a0 * q, n) * C.poch(q, a0 * q / (b0 * c0), n)
              / (C.poch(q, a0 * q / b0, n) * C.poch(q, a0 * q / c0, n)) for n in range(D + 1)),
          "(S6) terminating very-well-poised 6phi5 sum [DLMF 17.7.16], n <= %d, exact" % D,
          "the printed (S6) holds exactly for n <= %d at one rational (q,a,b,c)" % D,
          "nothing beyond n = %d" % D)

# ==========================================================================
# (S4) Sears' transformation of balanced 4phi3 series, DLMF 17.9.14
# ==========================================================================
def s4_data(n):
    """a,b,c,d,e,f with d e f = a b c q^{1-n} (balancedness)."""
    a, b, c = Fr(3, 8), Fr(5, 7), Fr(-2, 9)
    e, f = Fr(7, 12), Fr(-4, 11)
    return a, b, c, a * b * c * q ** (1 - n) / (e * f), e, f


def s4(n, a, b, c, d, e, f):
    left = phi(q, [q ** (-n), a, b, c], [d, e, f], q, n)
    right = (a ** n * C.poch(q, e / a, n) * C.poch(q, f / a, n) / (C.poch(q, e, n) * C.poch(q, f, n)) *
             phi(q, [q ** (-n), a, d / b, d / c], [d, a * q ** (1 - n) / e, a * q ** (1 - n) / f], q, n))
    return left == right


rep.check(all(s4(n, *s4_data(n)) for n in range(min(D, 6) + 1)),
          "(S4) Sears' balanced 4phi3 transformation [DLMF 17.9.14], n <= 6, exact",
          "the printed (S4) holds exactly for n <= 6 at one balanced rational point",
          "nothing beyond n = 6, and nothing for unbalanced parameters")

# ==========================================================================
# (BP) Bailey pairs: the inverse transform, and the unit pair
# ==========================================================================
def bailey_inverse(a, beta, D):
    """alpha from beta by the inverse Bailey transform (War (2.4), as printed in C.1)."""
    alpha = []
    for n in range(D + 1):
        s = Fr(0)
        for j in range(n + 1):
            pf = C.poch(q, a, n + j)
            s += pf * (-1) ** (n - j) * q ** ((n - j) * (n - j - 1) // 2) / C.qfact(q, n - j) * beta[j]
        alpha.append((1 - a * q ** (2 * n)) / (1 - a) * s)
    return alpha


def is_bailey(a, alpha, beta, D):
    """beta_m = sum_{r<=m} alpha_r/((q)_{m-r}(aq)_{m+r}) for m <= D."""
    return all(beta[m] == sum(alpha[r] / (C.qfact(q, m - r) * C.poch(q, a * q, m + r))
                              for r in range(m + 1)) for m in range(D + 1))


a_b = Fr(5, 12)
beta_rand = [Fr(k * k + 3, 2 * k + 5) for k in range(D + 1)]
alpha_rand = bailey_inverse(a_b, beta_rand, D)
rep.check(is_bailey(a_b, alpha_rand, beta_rand, D),
          "(BP) the inverse Bailey transform inverts the Bailey relation, m <= %d, exact" % D,
          "the printed inverse transform [War (2.4)] gives back beta from alpha for m <= %d" % D,
          "nothing about convergence; the pair is arbitrary and the relation is a finite sum")

unit_alpha = [(1 - a_b * q ** (2 * n)) / (1 - a_b) * C.poch(q, a_b, n) * (-1) ** n
              * q ** (n * (n - 1) // 2) / C.qfact(q, n) for n in range(D + 1)]
rep.check(is_bailey(a_b, unit_alpha, [Fr(1)] + [Fr(0)] * D, D),
          "(BP) the unit pair is a Bailey pair relative to a, m <= %d, exact" % D,
          "the unit pair used in C.2/C.3 is a Bailey pair for m <= %d" % D,
          "nothing beyond m = %d" % D)

# ==========================================================================
# (BL) Bailey's lemma: the chain step preserves Bailey pairs
#      (alpha,beta) -> (a^n q^{n^2} alpha_n, sum_{r<=m} a^r q^{r^2} beta_r/(q)_{m-r})
# ==========================================================================
def chain_step(a, alpha, beta, D):
    al = [a ** n * q ** (n * n) * alpha[n] for n in range(D + 1)]
    be = [sum(a ** r * q ** (r * r) * beta[r] / C.qfact(q, m - r) for r in range(m + 1))
          for m in range(D + 1)]
    return al, be


al, be = alpha_rand, beta_rand
okchain = True
for N in range(1, (4 if C.full(sys.argv) else 3) + 1):
    al, be = chain_step(a_b, al, be, D)
    okchain = okchain and is_bailey(a_b, al, be, D)
rep.check(okchain,
          "(BL)/(eq:chain) each chain step maps a Bailey pair to a Bailey pair, 1..3 steps, m <= %d, exact" % D,
          "the step printed as eq:chain (paper 5.8) is an instance of Bailey's lemma",
          "nothing about the summed form (checked numerically below) and nothing about convergence")

# ==========================================================================
#  50-digit checks of the non-terminating identities
# ==========================================================================
qm = mp.mpf(3) / 10
tm = mp.mpf(5) / 9


def Pinf_mp(x, N=600):
    """(x;q)_inf = prod_{i<N}(1 - x q^i), tail of size |q|^N."""
    r = mp.mpf(1)
    for i in range(N):
        r *= 1 - x * qm ** i
    return r


def two_truncations(term, n1, n2):
    """(sum of the first n1 terms, sum of the first n2 terms)."""
    s1 = mp.mpf(0)
    s2 = mp.mpf(0)
    for k in range(n2):
        v = term(k)
        s2 += v
        if k < n1:
            s1 += v
    return s1, s2


def agrees(term, n1=200, n2=400, tol=-45):
    s1, s2 = two_truncations(term, n1, n2)
    return abs(s1 - s2) < mp.mpf(10) ** tol, s2


# (H2) Heine's second transformation [DLMF 17.6.7]
def h2(a, b, c, z):
    lterm = lambda k: (mp.qp(a, qm, k) * mp.qp(b, qm, k) / (mp.qp(qm, qm, k) * mp.qp(c, qm, k))) * z ** k
    pref = (Pinf_mp(c / b) * Pinf_mp(b * z)) / (Pinf_mp(c) * Pinf_mp(z))
    rterm = lambda k: (mp.qp(a * b * z / c, qm, k) * mp.qp(b, qm, k)
                       / (mp.qp(qm, qm, k) * mp.qp(b * z, qm, k))) * (c / b) ** k
    ok1, s1 = agrees(lterm)
    ok2, s2 = agrees(rterm)
    return ok1 and ok2 and abs(s1 - pref * s2) < mp.mpf(10) ** -45


rep.check(h2(mp.mpf(2) / 7, mp.mpf(5) / 3, mp.mpf(-4) / 9, mp.mpc(1, 1) / 5),
          "(H2) Heine's second transformation [DLMF 17.6.7], 60 digits, one complex (a,b,c,z)",
          "the printed (H2) holds to 45 digits at one point, |q| = 3/10, both sums truncated twice",
          "nothing at other points, and no proof: it is a numerical equality of infinite sums")


# (H3) Heine's third transformation [DLMF 17.6.8]
def h3(a, b, c, z):
    lterm = lambda k: (mp.qp(a, qm, k) * mp.qp(b, qm, k) / (mp.qp(qm, qm, k) * mp.qp(c, qm, k))) * z ** k
    pref = Pinf_mp(a * b * z / c) / Pinf_mp(z)
    rterm = lambda k: (mp.qp(c / a, qm, k) * mp.qp(c / b, qm, k)
                       / (mp.qp(qm, qm, k) * mp.qp(c, qm, k))) * (a * b * z / c) ** k
    ok1, s1 = agrees(lterm)
    ok2, s2 = agrees(rterm)
    return ok1 and ok2 and abs(s1 - pref * s2) < mp.mpf(10) ** -45


rep.check(h3(mp.mpf(2) / 7, mp.mpf(5) / 3, mp.mpf(-4) / 9, mp.mpc(1, 1) / 5),
          "(H3) Heine's third transformation [DLMF 17.6.8], 60 digits, one complex (a,b,c,z)",
          "the printed (H3) holds to 45 digits at one point",
          "nothing at other points, and no proof")


# (F) the 1phi1 sum [DLMF 17.5.5]
def f11(b, c):
    lterm = lambda k: (mp.qp(b, qm, k) / (mp.qp(qm, qm, k) * mp.qp(c, qm, k))) * (-1) ** k \
        * qm ** (k * (k - 1) // 2) * (c / b) ** k
    ok1, s1 = agrees(lterm)
    s2, _ = two_truncations(lambda k: Pinf_mp(c / b) / Pinf_mp(c), 1, 2)
    return ok1 and abs(s1 - s2) < mp.mpf(10) ** -45


rep.check(f11(mp.mpf(5) / 3, mp.mpf(-4) / 9),
          "(F) the 1phi1 sum [DLMF 17.5.5], 60 digits",
          "the printed (F) holds to 45 digits at (b,c) = (5/3,-4/9)",
          "nothing at other (b,c); the form of (F) used in B.3.3 has a running variable and is not covered")

def f_term(c, b):
    """the terminating case b = q^{-6} of (F), compared with (c/b)_inf/(c)_inf."""
    lhs = mp.mpf(0)
    for k in range(7):
        p = mp.mpf(1)
        for i in range(k):
            p *= 1 - b * qm ** i
        lhs += p / (mp.qp(qm, qm, k) * mp.qp(c, qm, k)) * (-1) ** k * qm ** (k * (k - 1) // 2) * (c / b) ** k
    return lhs, Pinf_mp(c / b) / Pinf_mp(c)


l0, r0 = f_term(mp.mpf(-3) / 7, qm ** (-6))
rep.check(abs(l0 - r0) < mp.mpf(10) ** -45,
          "(F) the terminating case b = q^{-6}, 60 digits",
          "the terminating specialisation of (F) (the case used in B.3.3) agrees to 45 digits with (c/b)_inf/(c)_inf",
          "nothing about the non-terminating case at other b, and no proof")


# (J0) Jackson's transformation at c = 0 [DLMF 17.9.1 with c = 0]
def j0(a, b, z):
    lterm = lambda k: (mp.qp(a, qm, k) * mp.qp(b, qm, k) / mp.qp(qm, qm, k)) * z ** k
    pref = Pinf_mp(a * z) / Pinf_mp(z)
    rterm = lambda k: (mp.qp(a, qm, k) / (mp.qp(qm, qm, k) * mp.qp(a * z, qm, k))) \
        * (-1) ** k * qm ** (k * (k - 1) // 2) * (b * z) ** k
    ok1, s1 = agrees(lterm)
    ok2, s2 = agrees(rterm)
    return ok1 and ok2 and abs(s1 - pref * s2) < mp.mpf(10) ** -45


rep.check(j0(mp.mpf(2) / 7, mp.mpf(3) / 7, mp.mpc(1, -1) / 5),
          "(J0) Jackson's transformation at c = 0 [DLMF 17.9.1], 60 digits",
          "the printed (J0) holds to 45 digits at one point, with the parameter values used for the Habiro form",
          "nothing at other points, and no proof")


# (S6_inf) the c,d -> infinity limit of the very-well-poised 6phi5 [DLMF 17.7.15]
def s6inf_printed(a, b, n=300):
    """the left side of the printed (S6_inf) and its right side (a)_inf/(aq/b)_inf."""
    def term(k):
        return ((1 - a * qm ** (2 * k)) * mp.qp(a, qm, k) * mp.qp(b, qm, k)
                / (mp.qp(qm, qm, k) * mp.qp(a * qm / b, qm, k)) * qm ** (k * (k - 1)) * (a * qm / b) ** k)
    return mp.fsum([term(k) for k in range(n)]), Pinf_mp(a) / Pinf_mp(a * qm / b)


def s6inf_limit(a, b, cd, n=300):
    """the same limit taken on 17.7.15 itself, at c = d = cd."""
    def term(k):
        num = (1 - a * qm ** (2 * k)) * mp.qp(a, qm, k) * mp.qp(b, qm, k) * mp.qp(cd, qm, k) ** 2
        den = mp.qp(qm, qm, k) * mp.qp(a * qm / b, qm, k) * mp.qp(a * qm / cd, qm, k) ** 2
        return num / den * (a * qm / (b * cd * cd)) ** k
    return mp.fsum([term(k) for k in range(n)])


l0, r0 = s6inf_printed(mp.mpf(2) / 7, mp.mpf(5) / 3)
dev10 = abs(s6inf_limit(mp.mpf(2) / 7, mp.mpf(5) / 3, mp.mpf(10) ** 10) - r0)
dev20 = abs(s6inf_limit(mp.mpf(2) / 7, mp.mpf(5) / 3, mp.mpf(10) ** 20) - r0)
rep.check(abs(l0 - r0) < mp.mpf(10) ** -45 and dev10 < mp.mpf(10) ** -11 and dev20 < mp.mpf(10) ** -21,
          "(S6_inf) the c,d -> infinity limit of the very-well-poised 6phi5 [DLMF 17.7.15], c = d = 10^10 and 10^20",
          "the printed (S6_inf) is the c,d -> infinity limit of 17.7.15, and its value is (a)_inf/(aq/b)_inf to 45 digits; "
          "the truncated evaluations c = d = 10^10 and 10^20 agree only to 11 and 21 digits (the error is O(1/c))",
          "it is a numerical limit at one (a,b), not a proof")


# ==========================================================================
# (BL) the summed form used in B.3.3: rho_1 = qt, rho_2 -> infinity,
#   sum_m (-1)^m q^{m(m-1)/2} A^m (qt)_m beta_m
#     = ((A)_inf/(aq)_inf) sum_n (-1)^n q^{n(n-1)/2} A^n (qt)_n/(A)_n alpha_n ,
# checked at 60 digits for a Bailey pair with beta_m = 1/(q)_m (one chain step
# of the unit pair), which is non-trivial, for the two genera used in B.3.3.
# ==========================================================================
def summed_form(a, A, n1=60, n2=120):
    """both sides of the summed form, with alpha the N = 1 chain step of the unit pair."""
    def alpha(n):
        return (a ** n * qm ** (n * n) * (1 - a * qm ** (2 * n)) / (1 - a)
                * mp.qp(a, qm, n) * (-1) ** n * qm ** (n * (n - 1) // 2) / mp.qp(qm, qm, n))

    def lhs(n):
        s = mp.mpf(0)
        for m in range(n):
            s += (-1) ** m * qm ** (m * (m - 1) // 2) * A ** m * mp.qp(qm * tm, qm, m) / mp.qp(qm, qm, m)
        return s

    def rhs(n):
        s = mp.mpf(0)
        for k in range(n):
            s += (-1) ** k * qm ** (k * (k - 1) // 2) * A ** k * mp.qp(qm * tm, qm, k) / mp.qp(A, qm, k) * alpha(k)
        return s
    l1, l2 = lhs(n1), lhs(n2)
    r1, r2 = rhs(n1), rhs(n2)
    pref = Pinf_mp(A) / Pinf_mp(a * qm)
    return (abs(l1 - l2) < mp.mpf(10) ** -40 and abs(r1 - r2) < mp.mpf(10) ** -40
            and abs(l2 - pref * r2) < mp.mpf(10) ** -40)


rep.check(summed_form(qm * tm, qm) and summed_form(qm * tm * tm, qm * tm),
          "(BL) summed form with rho_1 = qt, rho_2 -> oo: genus 1 (a=qt, A=q) and genus 2 (a=qt^2, A=qt), 60 digits",
          "the summed form of Bailey's lemma printed in B.3.3 holds to 40 digits for a non-trivial Bailey pair",
          "it does not re-derive the summed form from (BL), nor does it check the choice rho_1 = qt")

print("")
sys.exit(0 if rep.finish() else 1)
