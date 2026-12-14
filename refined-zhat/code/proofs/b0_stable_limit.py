"""Stable limits of the coloured invariants (details B.0.1, Proposition prop:stable).

Setting: formal q-series truncated at q^D.  A = q^(2g-1) t^(2g-2), a = A t = (qt)^(2g-1),
f_m = (-1)^m q^(m(m-1)/2) A^m (qt;q)_m,  S^(N) = sum_m f_m beta^(N)_m,
beta^(N+1)_m = sum_{r<=m} a^r q^(r^2) beta^(N)_r / (q;q)_(m-r) (the chain of the paper),
S_inf = (A;q)_inf / (A t q;q)_inf.
All arithmetic is exact: integer and rational Laurent polynomials in t, truncated q-series.

Checks (each prints PASS/FAIL, what it proves and what it does not):
  [UNIT]   the unit seed gives S_inf (the identity (U) of the page), t symbolic, g = 1..4;
  [EULER]  Euler's identity and the finite identity used in the proof of (U);
  [TREF+]  right-handed trefoil family: ord(S^(N) - S_inf) >= 2N for N = 0..9, t symbolic;
  [TREF-]  left-handed family with the conjectured seed: the same bound;
  [LEMMA]  random seeds at the edge of the hypothesis beta_m = ... + O(q^(-m(m-1)/2-(2g-1)m-C0)), g = 1,2,3, C0 = 0,3;
  [TRUNC]  the same orders at two working precisions;
  [NEG]    controls that must fail: beta_0 = 2, the wrong product, and a limit without powers of t.
"""

import sys
import random
from fractions import Fraction as Fr

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from common import Report

REP = Report("Section B.0.1 (stable limits, Proposition prop:stable)")

PROVES = {
    "UNIT": "the unit seed reproduces the product limit (A;q)_inf/(Atq;q)_inf exactly through q^29, with t symbolic",
    "EULER": "Euler's identity and the finite q-binomial identity used in the proof of (U) hold exactly through q^29",
    "TREF+": "the right-handed trefoil family stabilises at least as fast as 2gN, through q^25 with t symbolic",
    "TREF-": "the left-handed family with the conjectured seed obeys the same stable-limit bound",
    "LEMMA": "the order bound 2gN-C0 of the lemma holds for the tested random seeds at the edge of its hypothesis",
    "TRUNC": "the observed orders do not change when the working precision is raised, so they are not truncation artefacts",
    "NEG": "the control fails as it must, so the corresponding check has discriminating power",
}
DOES_NOT = {
    "UNIT": "one seed only (the unit seed), and a truncation, not a proof of the infinite identity",
    "EULER": "nothing about convergence; the identities are checked as formal series through q^29",
    "TREF+": "t symbolic only as a Laurent polynomial through q^25; this is not the general k-stability theorem",
    "TREF-": "the left-handed seed is the conjectured one; the check tests the consequence, not the conjecture",
    "LEMMA": "one random seed per (g,C0) and N <= 5, so it illustrates the bound rather than proving it for all seeds",
    "TRUNC": "it does not exclude a cancellation that would appear only beyond the larger working precision",
    "NEG": "controls only; a failing control does not by itself establish the positive statement",
}


def report(tag, ok, msg):
    REP.check(bool(ok), "[%s] %s" % (tag, msg), PROVES[tag], DOES_NOT[tag])

class Sym:
    """Laurent polynomials in t with integer coefficients, as dicts {t-exponent: int}"""
    name = "t symbolic"

    @staticmethod
    def mono(c, j):
        return {j: c} if c else {}

    @staticmethod
    def add(x, y, s=1):
        z = dict(x)
        for j, c in y.items():
            z[j] = z.get(j, 0) + s * c
            if z[j] == 0:
                del z[j]
        return z

    @staticmethod
    def mul(x, y):
        z = {}
        for i, a in x.items():
            for j, b in y.items():
                z[i + j] = z.get(i + j, 0) + a * b
        return {k: v for k, v in z.items() if v}

    @staticmethod
    def iszero(x):
        return not x


class Num:
    """rational numbers, t specialised to a rational value"""
    def __init__(self, t):
        self.t = Fr(t)
        self.name = f"t = {t}"

    def mono(self, c, j):
        return Fr(c) * self.t ** j

    @staticmethod
    def add(x, y, s=1):
        return x + s * y

    @staticmethod
    def mul(x, y):
        return x * y

    @staticmethod
    def iszero(x):
        return x == 0


# ---------------------------------------------------------------- truncated Laurent series in q: {q-exponent: coefficient}
class Series:
    def __init__(self, ring, W):
        self.R, self.W = ring, W          # working precision: coefficients of q^e with e >= W are dropped

    def clean(self, d):
        return {e: c for e, c in d.items() if e < self.W and not self.R.iszero(c)}

    def mono(self, c, qe, te):
        return self.clean({qe: self.R.mono(c, te)})

    def _add(self, x, y, s):
        z = dict(x)
        for e, c in y.items():
            if e in z:
                z[e] = self.R.add(z[e], c, s)
            else:
                z[e] = c if s == 1 else self.R.mul(self.R.mono(s, 0), c)
        return self.clean(z)

    def mul(self, x, y):
        if not x or not y:
            return {}
        z = {}
        lo_y = min(y)
        for e1, c1 in x.items():
            if e1 + lo_y >= self.W:
                continue
            for e2, c2 in y.items():
                e = e1 + e2
                if e >= self.W:
                    continue
                p = self.R.mul(c1, c2)
                z[e] = self.R.add(z[e], p) if e in z else p
        return self.clean(z)

    def one(self):
        return self.mono(1, 0, 0)

    def one_minus(self, qe, te):
        """1 - q^qe t^te"""
        return self._add(self.one(), self.mono(1, qe, te), -1)

    def inv_one_minus(self, qe, te):
        """1/(1 - q^qe t^te), qe >= 1"""
        assert qe >= 1
        return self.clean({qe * i: self.R.mono(1, te * i) for i in range(0, (self.W // qe) + 1)})

    def poch(self, qe, te, n):
        """(q^qe t^te; q)_n"""
        r = self.one()
        for j in range(n):
            r = self.mul(r, self.one_minus(qe + j, te))
        return r

    def inv_poch(self, qe, te, n):
        r = self.one()
        for j in range(n):
            r = self.mul(r, self.inv_one_minus(qe + j, te))
        return r

    def poch_inf(self, qe, te):
        r = self.one()
        j = 0
        while qe + j < self.W:
            r = self.mul(r, self.one_minus(qe + j, te))
            j += 1
        return r

    def inv_poch_inf(self, qe, te):
        r = self.one()
        j = 0
        while qe + j < self.W:
            r = self.mul(r, self.inv_one_minus(qe + j, te))
            j += 1
        return r

    def ord(self, x):
        return min(x) if x else None


def S_inf(S, g):
    return S.mul(S.poch_inf(2 * g - 1, 2 * g - 2), S.inv_poch_inf(2 * g, 2 * g - 1))


def f_m(S, g, m):
    # (-1)^m q^(m(m-1)/2) A^m (qt;q)_m
    return S.mul(S.mono((-1) ** m, m * (m - 1) // 2 + (2 * g - 1) * m, (2 * g - 2) * m), S.poch(1, 1, m))


def chain(S, g, beta, M):
    """one step of the chain relative to a = (qt)^(2g-1), for m = 0..M"""
    out = []
    for m in range(M + 1):
        acc = {}
        for r in range(m + 1):
            if not beta[r]:
                continue
            term = S.mul(S.mono(1, r * r + (2 * g - 1) * r, (2 * g - 1) * r), beta[r])
            term = S.mul(term, S.inv_poch(1, 0, m - r))
            acc = S._add(acc, term, 1)
        out.append(acc)
    return out


def S_of(S, g, beta, M):
    acc = {}
    for m in range(M + 1):
        if beta[m]:
            acc = S._add(acc, S.mul(f_m(S, g, m), beta[m]), 1)
    return acc


def mmax(g, W, C0=0):
    m = 0
    while (m + 1) * m // 2 + (2 * g - 1) * (m + 1) - C0 < W + 2:
        m += 1
    return m


# ---------------------------------------------------------------- [UNIT] and [EULER]
D = 30
for g in (1, 2, 3, 4):
    S = Series(Sym, D)
    M = mmax(g, D)
    lhs = {}
    for m in range(M + 1):
        term = S.mul(f_m(S, g, m), S.inv_poch(1, 0, m))
        term = S.mul(term, S.inv_poch(2 * g, 2 * g - 1, m))           # 1/(aq;q)_m, aq = q^(2g) t^(2g-1)
        lhs = S._add(lhs, term, 1)
    diff = S._add(lhs, S_inf(S, g), -1)
    report("UNIT", not diff, f"g = {g}: sum_m f_m/((q;q)_m (aq;q)_m) = (A;q)_inf/(Atq;q)_inf through q^{D - 1} ({Sym.name})")

S = Series(Sym, D)
# Euler: (z;q)_inf with z = q^1 t^1 (so that it is a q-series); compare with the sum
lhs = S.poch_inf(1, 1)
rhs = {}
for j in range(0, D + 1):
    rhs = S._add(rhs, S.mul(S.mono((-1) ** j, j * (j - 1) // 2 + j, j), S.inv_poch(1, 0, j)), 1)
ok_e = not S._add(lhs, rhs, -1)
# finite identity: sum_{m+j=n} (x;q)_m x^j /((q;q)_m (q;q)_j) = 1/(q;q)_n, at x = q t (q-series)
ok_f = True
for n in range(0, 9):
    acc = {}
    for m in range(n + 1):
        j = n - m
        term = S.mul(S.poch(1, 1, m), S.mono(1, j, j))
        term = S.mul(term, S.mul(S.inv_poch(1, 0, m), S.inv_poch(1, 0, j)))
        acc = S._add(acc, term, 1)
    ok_f = ok_f and not S._add(acc, S.inv_poch(1, 0, n), -1)
report("EULER", ok_e and ok_f, f"Euler's identity at z = qt and sum_(m+j=n) (x;q)_m x^j/((q;q)_m (q;q)_j) = 1/(q;q)_n at x = qt, n <= 8, "
                               f"through q^{D - 1}")


# ---------------------------------------------------------------- [TREF+], [TREF-]
def family(ring, W, seed, NT, g=1):
    S = Series(ring, W)
    M = mmax(g, W)
    beta = [seed(S, m) for m in range(M + 1)]
    Sinf = S_inf(S, g)
    out = []
    for N in range(NT + 1):
        diff = S._add(S_of(S, g, beta, M), Sinf, -1)
        out.append(S.ord(diff))
        beta = chain(S, g, beta, M)
    return out


def seed_plus(S, m):
    return S.inv_poch(1, 0, 2 * m)


def seed_minus(S, m):
    return S.mul(S.mono(1, m * m - m, -m), S.inv_poch(1, 0, 2 * m))


DT, NT = 26, 9
ords = family(Sym, DT, seed_plus, NT)
okp = all(o is None or o >= 2 * N for N, o in enumerate(ords))
report("TREF+", okp, f"right-handed trefoil family, {Sym.name}, through q^{DT - 1}: ord(S^(N) - S_inf) for N = 0..{NT}: {ords} "
                     f"(bound 2gN = 2N; None = no difference below q^{DT})")
print(f"       observed orders minus (2N + 3): {[None if o is None else o - (2 * N + 3) for N, o in enumerate(ords)]}")
ords_m = family(Sym, DT, seed_minus, NT)
okm = all(o is None or o >= 2 * N for N, o in enumerate(ords_m))
report("TREF-", okm, f"left-handed family with the conjectured seed, {Sym.name}: ord(S^(N) - S_inf), N = 0..{NT}: {ords_m}")

# ---------------------------------------------------------------- [LEMMA] random seeds at the edge of the hypothesis
NL = 5
for g in (1, 2, 3):
    for C0 in (0, 3):
        M0 = 5
        E = max(m * (m - 1) // 2 + (2 * g - 1) * m + C0 for m in range(M0 + 1))
        Dg = 2 * g * NL - C0 + 6                          # the bound to test, plus some room
        results = {}
        for W in (Dg + E + C0 + 8, Dg + E + C0 + 20):      # two working precisions for [TRUNC]
            for tv in (Fr(2, 3), Fr(-5, 7)):
                ring = Num(tv)
                S = Series(ring, W)
                random.seed(100 * g + C0)                   # the same seed at both precisions and both t
                beta0 = [S.one()]
                for m in range(1, M0 + 1):
                    low = -(m * (m - 1) // 2 + (2 * g - 1) * m + C0)
                    poly = {}
                    for i in range(4):
                        c = random.randint(1, 5) if i == 0 else random.randint(-5, 5)
                        poly = S._add(poly, S.mono(c, low + i, random.randint(-3, 3)), 1)
                    beta0.append(poly)
                M = mmax(g, W, C0)
                beta = beta0 + [{} for _ in range(M - M0)]
                Sinf = S_inf(S, g)
                ords = []
                for N in range(NL + 1):
                    if N >= 1:
                        diff = S._add(S_of(S, g, beta, M), Sinf, -1)
                        diff = {e: c for e, c in diff.items() if e < Dg}
                        ords.append(min(diff) if diff else None)
                    beta = chain(S, g, beta, M)
                results[(W, tv)] = ords
        ws = sorted({w for w, _ in results})
        same = all(results[(ws[0], tv)] == results[(ws[1], tv)] for tv in (Fr(2, 3), Fr(-5, 7)))
        ok = all(o is None or o >= 2 * g * (N + 1) - C0 for ords in results.values() for N, o in enumerate(ords))
        report("LEMMA", ok, f"g = {g}, C0 = {C0}: ord(S^(N) - S_inf) for N = 1..{NL} at t = 2/3, -5/7: "
                            f"{results[(ws[0], Fr(2, 3))]}, {results[(ws[0], Fr(-5, 7))]} (bound 2gN - C0; None = none below q^{Dg})")
        report("TRUNC", same, f"g = {g}, C0 = {C0}: the same orders at working precisions {ws[0]} and {ws[1]}")

# ---------------------------------------------------------------- [NEG] negative controls (must fail)
# (i) beta_0 = 2: the limit is 2 S_inf
S = Series(Sym, DT)
M = mmax(1, DT)
beta = [S.mul(S.mono(2 if m == 0 else 1, 0, 0), seed_plus(S, m)) for m in range(M + 1)]
Sinf = S_inf(S, 1)
o_i = []
for N in range(6):
    o_i.append(S.ord(S._add(S_of(S, 1, beta, M), Sinf, -1)))
    beta = chain(S, 1, beta, M)
fails_i = not all(o is None or o >= 2 * N for N, o in enumerate(o_i))
report("NEG", fails_i, f"(i) seed with beta_0 = 2: ord(S^(N) - S_inf) = {o_i}; the bound "
                       f"{'fails, as it must' if fails_i else 'holds (BAD)'}")


# (ii) the trefoil family against the g = 2 product
def against(target):
    S = Series(Sym, DT)
    M = mmax(1, DT)
    beta = [seed_plus(S, m) for m in range(M + 1)]
    o = []
    for N in range(6):
        o.append(S.ord(S._add(S_of(S, 1, beta, M), target(S), -1)))
        beta = chain(S, 1, beta, M)
    return o


o_ii = against(lambda S: S_inf(S, 2))
fails_ii = not all(o is None or o >= 2 * N for N, o in enumerate(o_ii))
report("NEG", fails_ii, f"(ii) trefoil family against (q^3t^2;q)_inf/(q^4t^3;q)_inf: orders {o_ii}; "
                        f"{'no convergence, as it must' if fails_ii else 'converges (BAD)'}")
o_iii = against(lambda S: S.mul(S.poch_inf(1, 0), S.inv_poch_inf(2, 0)))
fails_iii = not all(o is None or o >= 2 * N for N, o in enumerate(o_iii))
report("NEG", fails_iii, f"(iii) trefoil family against (q;q)_inf/(q^2;q)_inf (no powers of t): orders {o_iii}; "
                         f"{'no convergence, as it must' if fails_iii else 'converges (BAD)'}")

print("")
sys.exit(0 if REP.finish() else 1)
