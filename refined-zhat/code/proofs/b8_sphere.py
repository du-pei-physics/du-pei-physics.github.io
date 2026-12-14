"""The sphere identity and the twisted sum of details B.8 (Proposition prop:sphere).

Part 1 (SU(2), numerical, mpmath at 50 digits): with H(w) = 1/((tqw;q)(tq/w;q)),
  Mc_lam = sum_n q^{(p+2)n^2+(lam+1)n}(g_{m_n}-g_{m_n+1}), m_n = lam/2+(p+2)n, M_lam = Mc_lam/(tq;q),
and M_lam(1/q,1/t), M_lam(1/q,t) from the termwise mirror,
  [WK1]     the Weyl-Kac character of L(1,0) equals sum_m q^{m^2} w^m/(q;q);
  [FGT-CT]  the closed form of M_lam is (1/2) CT[Haar * Weyl-Kac * arc factors];
  [P1]      M_0 = 1/(q^2 t^2;q) at p = 1;
  [SPH]     GPPV (3.31) = sum_lam M_lam(q,t) M_lam(1/q,1/t);
  [TOP]     sum_lam M_lam(q,t) M_lam(1/q,t) = (t^2/q;q)_3, 1-t^4, 1-t^3 for p = 1, 2, >= 3;
  [NC]      controls: M(1/q,t) in the index, level p+1 modules, a dropped module.

Part 2 (exact, fractions.Fraction): the twisted sum of B.8.5, sector by sector, against the
printed integrand of [GPPV, (3.43)]:
  [DEF]     T^top_k from the series of Step 1 equals the page's closed expression, and T^top_-k = T^top_k;
  [VAL]     the values printed on the page (T^top_0 = 2(1+t+t^2), ...);
  [GPPV]    (1/2) CT_y of the (3.43) integrand at monopole number m, with (3.44), equals
            (1/2)(1-t) T^top_m;
  [SUM]     the sum over |m| <= 3 equals (t^2/q;q)_3 (p=1), 1-t^4 (p=2), 1-t^3 (p>=3).

Quick mode: p <= 4, 2 points, L = 192, |m| <= 10, NT = 10.  Full mode: p <= 7, 3 points,
L = 384, |m| <= 16, and the full twisted range p <= 4.
"""

import sys
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from common import Report, full
import b8_twisted

FULL = full(sys.argv)
mp.mp.dps = 50 if FULL else 30
L = 384 if FULL else 192
NMAX_MOD = 8
J_MOD = 40 if FULL else 20
PMAX = 7 if FULL else 4
NPOINTS = 3 if FULL else 2
NMAX_SECTOR = 16 if FULL else 10
REP = Report("Section B.8 (Proposition prop:sphere and the twisted sum)")

def poch(a, q, n=None):
    """(a;q)_n, n = None for infinity (product until terms are below precision)."""
    r = mp.mpc(1)
    if n is not None:
        for i in range(n):
            r *= 1 - a * q**i
        return r
    x = mp.mpc(a)
    eps = mp.mpf(10) ** (-mp.mp.dps - 5)
    while abs(x) > eps:
        r *= 1 - x
        x *= q
    return r


NODES = [mp.expjpi(2 * (mp.mpf(k) + mp.mpf(1) / 2) / L) for k in range(L)]


def coeffs(F):
    """Laurent coefficients c_l, |l| < L/2, of F on |w| = 1 by the trapezoid rule."""
    vals = [F(w) for w in NODES]

    def c(l):
        return sum(v * w**(-l) for v, w in zip(vals, NODES)) / L
    return c


def CT(F, r=1):
    """Constant term of F, by the trapezoid rule on the circle |w| = r inside the annulus of convergence."""
    return sum(F(r * w) for w in NODES) / L


def qpoch_list(q, n):
    r = [mp.mpc(1)]
    for i in range(1, n + 1):
        r.append(r[-1] * (1 - q**i))
    return r


def modules(p, q, t, nmax=NMAX_MOD, J=J_MOD):
    """M_lam(q,t), M_lam(1/q,1/t), M_lam(1/q,t) for lam = 0, 2, .., 2 floor(p/2).
    g_l, gv_l are the Laurent coefficients of H, Hv by Euler's series (q-binomial theorem), summed to J terms."""
    P = p + 2
    qq = qpoch_list(q, 2 * J + P * (nmax + 1) + 4)

    def g(l):  # [w^l] 1/((tqw;q)(tq/w;q)) = sum_j (tq)^(2j+|l|)/((q;q)_j (q;q)_(j+|l|))
        l = abs(l)
        return sum((t * q)**(2 * j + l) / (qq[j] * qq[j + l]) for j in range(J))

    def gv(l, tt):  # [w^l] (w/tt;q)(1/(tt w);q)
        sgn = 1
        if l < 0:
            l = -l
        return sum((-1) ** l * q**((l + j) * (l + j - 1) // 2 + j * (j - 1) // 2) * tt**(-(l + 2 * j)) / (qq[l + j] * qq[j]) for j in range(J))

    out = []
    for lam in range(0, 2 * (p // 2) + 1, 2):
        Mc = Mcv = Mcvi = mp.mpc(0)
        for n in range(-nmax, nmax + 1):
            m = lam // 2 + P * n
            e = P * n * n + (lam + 1) * n
            Mc += q**e * (g(m) - g(m + 1))
            Mcv += q**(-e) * (gv(m, t) - gv(m + 1, t))
            Mcvi += q**(-e) * (gv(m, 1 / t) - gv(m + 1, 1 / t))
        out.append((lam, Mc / poch(t * q, q), poch(1 / t, q) * Mcv, poch(t, q) * Mcvi))
    return out


def gppv_index(p, q, t, eps=mp.mpf(10) ** (-45), mmax=NMAX_SECTOR):
    """GPPV (3.31), summing the monopole sectors m = 0, +-1, +-2, ... until both sectors +-m are below eps in modulus."""
    tot = mp.mpc(0)
    pre = poch(1 / t, q) / poch(q * t, q)
    sizes = []
    for a in range(0, mmax + 1):
        vals = []
        for m in ((0,) if a == 0 else (a, -a)):
            def F(w, m=m, a=a):
                return (w**(p * m) * (t * q)**(-2 * a) * (1 - q**a * w) * (1 - q**a / w)
                        * poch(q**a * w / t, q) * poch(q**a / (t * w), q) / (poch(q**(a + 1) * t * w, q) * poch(q**(a + 1) * t / w, q)))
            # the sector is of size |q|^(p a^2) |tq|^(-2a); on |w| = 1 the integrand is of size |tq|^(-2a), and the constant term
            # would be lost in cancellation for large a. The circle |w| = |q|^a (m > 0) resp. |q|^-a (m < 0) lies in the annulus
            # |tq| |q|^a < |w| < 1/(|tq| |q|^a) of the Laurent expansion and avoids the cancellation.
            r = abs(q) ** (a if m > 0 else -a)
            vals.append(pre * CT(F, r) / 2)
        tot += sum(vals)
        sizes.append(max(abs(v) for v in vals))
        if a >= 2 and sizes[-1] < eps:
            break
    return tot, sizes


def weyl_kac(p, lam, q, w, nmax=6):
    P = p + 2
    num = mp.mpc(0)
    for n in range(-nmax, nmax + 1):
        m = lam // 2 + P * n
        num += q**(P * n * n + (lam + 1) * n) * (w**m - w**(-m - 1))
    return num / (poch(1 / w, q) * poch(q * w, q) * poch(q, q))


PROVES = {
    "WK1": "the Weyl-Kac quotient used for L(1,0) reproduces the basic character sum at points of the unit circle",
    "FGT-CT": "the closed form of M_lam equals the constant term of the Haar times Weyl-Kac times arc-factor integrand for the tested p and labels",
    "P1": "the p = 1 module M_0 equals 1/(q^2 t^2;q) at the tested points",
    "SPH": "GPPV (3.31) equals the sum_lam M_lam(q,t) M_lam(1/q,1/t) over the integrable modules",
    "TOP": "the twisted sum sum_lam M_lam(q,t) M_lam(1/q,t) equals (t^2/q;q)_3, 1-t^4, 1-t^3 for p = 1, 2, >= 3",
    "NC": "the controls fail as required, so the sphere and twisted identities are sensitive to the index and to the module set",
}
DOES_NOT = {
    "WK1": "one q and seven points of the circle; it checks the normalisation of the Weyl-Kac quotient",
    "FGT-CT": "finitely many p, labels and points; it does not prove the closed form of M_lam",
    "P1": "p = 1 only, numerical at the tested points",
    "SPH": "numerical, p <= %d and finitely many points; the sectors are truncated when small, not summed exactly" % 4,
    "TOP": "numerical at the same points; it checks B.8.5 in the SU(2) case only",
    "NC": "controls only; they do not establish the positive statement",
}


def report(tag, cond, msg):
    REP.check(bool(cond), "[%s] %s" % (tag, msg), PROVES[tag], DOES_NOT[tag])

def run_numeric():
    points = [(mp.mpf('0.3'), mp.mpf('0.7')), (mp.mpf('0.25'), mp.mpf('-0.6')),
              (mp.mpf('0.3') * mp.expjpi(mp.mpf('0.13')), mp.mpf('0.8') * mp.expjpi(mp.mpf('-0.21')))][:NPOINTS]
    tol = mp.mpf(10) ** (-30) if FULL else mp.mpf(10) ** (-10)

    # [WK1]
    q, t = points[0]
    worst = 0
    for w in NODES[:7]:
        lhs = weyl_kac(1, 0, q, w)
        rhs = sum(q**(m * m) * w**m for m in range(-12, 13)) / poch(q, q)
        worst = max(worst, abs(lhs - rhs))
    report("WK1", worst < tol, f"Weyl-Kac quotient for L(1,0) = sum_m q^(m^2) w^m/(q;q) at 7 points of the circle: {mp.nstr(worst, 3)}")

    # [FGT-CT] and [P1]
    worst = 0
    for (q, t) in points[:2]:
        for p in range(1, PMAX + 1):
            mods = modules(p, q, t)
            for (lam, M, _, _) in mods:
                ct = CT(lambda w: (1 - w) * (1 - 1 / w) * weyl_kac(p, lam, q, w) * poch(q, q) * poch(q * w, q) * poch(q / w, q)
                        / (poch(t * q, q) * poch(t * q * w, q) * poch(t * q / w, q))) / 2
                worst = max(worst, abs(ct - M))
    report("FGT-CT", worst < tol, f"closed form of M_lam = (1/2) CT[Haar * Weyl-Kac * arc factors], p = 1..4, all lam, 2 points: worst {mp.nstr(worst, 3)}")
    worst = 0
    for (q, t) in points:
        M0 = modules(1, q, t)[0][1]
        worst = max(worst, abs(M0 - 1 / poch(q * q * t * t, q)))
    report("P1", worst < tol, f"p = 1: M_0 = 1/(q^2 t^2;q) at 3 points: worst {mp.nstr(worst, 3)}")

    # [SPH], [TOP], [NC]
    worst_s = worst_t = 0
    nc1 = nc2 = nc3 = mp.inf
    tails = 0
    mused = 0
    for (q, t) in points:
        for p in range(1, PMAX + 1):
            mods = modules(p, q, t)
            I, sizes = gppv_index(p, q, t)
            tails = max(tails, sizes[-1])
            mused = max(mused, len(sizes) - 1)
            s = sum(M * Mv for (_, M, Mv, _) in mods)
            worst_s = max(worst_s, abs(I - s))
            tw = sum(M * Mt for (_, M, _, Mt) in mods)
            target = (1 - t**2 / q) * (1 - t**2) * (1 - q * t**2) if p == 1 else (1 - t**4 if p == 2 else 1 - t**3)
            worst_t = max(worst_t, abs(tw - target))
            nc1 = min(nc1, abs(I - sum(M * Mt for (_, M, _, Mt) in mods)))
            mods1 = modules(p + 1, q, t)
            nc2 = min(nc2, abs(I - sum(M * Mv for (_, M, Mv, _) in mods1)))
            if len(mods) > 1:
                nc3 = min(nc3, abs(target - sum(M * Mt for (_, M, _, Mt) in mods[:-1])))
        print(f"      (q, t) = ({mp.nstr(q, 6)}, {mp.nstr(t, 6)}): I_3 = {mp.nstr(gppv_index(3, q, t)[0], 15)}", flush=True)
    report("SPH", worst_s < tol, f"GPPV (3.31) (sectors summed until |sector| < 1e-45; up to |m| = {mused}; last sector {mp.nstr(tails, 2)}) = sum_lam M_lam(q,t) M_lam(1/q,1/t), p = 1..4, 2 points: worst {mp.nstr(worst_s, 3)}")
    report("TOP", worst_t < tol, f"sum_lam M_lam(q,t) M_lam(1/q,t) = (t^2/q;q)_3, 1 - t^4, 1 - t^3 (p = 1, 2, >= 3), p = 1..4, 2 points: worst {mp.nstr(worst_t, 3)}")
    report("NC", min(nc1, nc2, nc3) > mp.mpf('1e-12'),
           f"controls fail as they must: M(1/q,t) in the index {mp.nstr(nc1, 3)}; level p+1 modules {mp.nstr(nc2, 3)}; a dropped module {mp.nstr(nc3, 3)}")


run_numeric()
b8_twisted.main(REP)
print("")
sys.exit(0 if REP.finish() else 1)
