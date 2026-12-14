"""Section 3.1.2: the one-chamber series of the E8 plumbing (Sigma(2,3,5)) and of
the star [-1;-2;-3;-7] (Sigma(2,3,7)), computed from the definition by the
independent engine e8eng.py, compared with the paper's closed forms.

Checks (further 3.1.2):
  (a) the u^0..u^9 coefficients of S_E8 through q^130 are the closed form ONE
      (904 nonzero coefficients); a control with q^{n(3n+1)/2} fails;
  (b) S_E8 = the closed form P235 through q^240 at t = 3, 5, 1/7, 1;
  (c) the same engine reproduces P237 for Sigma(2,3,7) through q^240;
  (d) the exact Laurent-polynomial route and the numerical route agree.
The engine is written from the definition only (the integral (1.2)-(1.5) and
the expansion (3.1)-(3.2)); nothing is read from a table.
"""
import numpy as np

import e8eng as E
import poincare as P
import qlib as QL

LP = (3000017, 3000013)              # primes for the Laurent-polynomial route


def trees():
    e8 = E.Tree("E8", [-2] * 8, [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7)])
    t237 = E.Tree("Sigma(2,3,7)", [-1, -2, -3, -7], [(0, 1), (0, 2), (0, 3)])
    return e8, t237


def u_expansion(tr, N, p, shift=None):
    """the u-expansion of S through q^N, modulo p (Laurent polynomial route)"""
    E.LMAX = p
    S = E.L_S(tr, N)
    E.LMAX = None
    if not S:
        return {}
    tmax = max(S)
    out = {}
    for n in range(tmax - min(S) + 1):
        out[n] = S.get(tmax - n, np.zeros(N + 1, dtype=np.int64)) % p
    return out


def run(mode="full"):
    out = []
    e8, t237 = trees()
    N_U = 130 if mode == "full" else 60
    N_S = 240 if mode == "full" else 80
    # ---- (a) the u-expansion against ONE
    res = {}
    for p in LP:
        res[p] = u_expansion(e8, N_U, p)
    one = {p: P.one_u(N_U, p) for p in LP}
    bad = {}
    for p in LP:
        bad[p] = 0
        for n in range(10):
            a = res[p].get(n)
            b = one[p].get(n)
            L = N_U + 1
            aa = np.zeros(L, dtype=np.int64) if a is None else a[:L]
            bb = np.zeros(L, dtype=np.int64) if b is None else b[:L]
            bad[p] += int((aa != bb).sum())
    nz = sum(1 for n in range(10) for v in res[LP[0]].get(n, []) if v)
    out.append(dict(
        tag="3.1.2 u-expansion",
        cond=bad[LP[0]] == 0 and bad[LP[1]] == 0,
        what="the one-chamber series of the E8 plumbing, computed from the definition "
             "in the Laurent-polynomial route, equals ONE = sum_n q^{2n^2}(u q^{-n};q)_n/"
             "(q;q)_{2n} in every coefficient of u^0..u^9 through q^%d "
             "(%d nonzero coefficients in the data): %d and %d mismatches modulo %d "
             "and %d" % (N_U, nz, bad[LP[0]], bad[LP[1]], LP[0], LP[1]),
        proves="3.1.2 (a) at this truncation: the conjectured closed form and the "
               "plumbing series agree where they are compared",
        does_not="agreement beyond q^%d, nor anything about u^10 and higher; the "
                 "arithmetic is modular (two primes) and the coefficients are determined "
                 "exactly only below 4.5e12 (the largest here is about 1.3e9)" % N_U))
    # control: the exponent n(3n+1)/2 instead of n(3n-1)/2
    sh = lambda n: 2 * n * n + n
    badc = 0
    for p in LP[:1]:
        one_c = P.one_u(N_U, p, shift=sh)
        for n in range(10):
            a = res[p].get(n)
            b = one_c.get(n)
            L = N_U + 1
            aa = np.zeros(L, dtype=np.int64) if a is None else a[:L]
            bb = np.zeros(L, dtype=np.int64) if b is None else b[:L]
            badc += int((aa != bb).sum())
    out.append(dict(
        tag="3.1.2 control",
        cond=badc > 0,
        what="the control with q^{n(3n+1)/2} in place of q^{n(3n-1)/2} is not the "
             "plumbing series: %d mismatches" % badc,
        proves="the comparison of the check above can fail (the data are not trivially "
               "matched by any q-series)",
        does_not="anything else"))
    # ---- (b), (c) the numerical route at four values of t
    tl = [("3", 3), ("5", 5), ("1/7", None), ("1", 1)]

    def tvals(p):
        return [(lab, (pow(7, p - 2, p) if v is None else v % p)) for lab, v in tl]

    p1 = E.PRIMES[0]
    mism = {}
    for lab, tv in tvals(p1):
        Sm, _ = E.S_numeric(e8, tv, p1, N_S)
        Cf = E.P_formula(tv, p1, N_S, "235")
        mism[lab] = sum(1 for k in range(N_S + 1) if Sm[k] != Cf[k])
    out.append(dict(
        tag="3.1.2 E8 closed form",
        cond=all(v == 0 for v in mism.values()),
        what="S_E8 = sum_m c_m(q,t)(qt)^{-(dt,M^{-1}m)} q^{-(m,M^{-1}m)} equals P235 "
             "through q^%d at t = 3, 5, 1/7, 1 modulo %d: mismatches %s"
             % (N_S, p1, mism),
        proves="3.1.2 (b) at t = 3, 5, 1/7, 1 and this truncation (the comparison with "
               "the closed form at four transcendental-looking points of the t-line is "
               "the strongest statement about S as a function of t that is checked here)",
        does_not="the identity as an identity in t (four specialisations only), nor "
                 "beyond q^%d" % N_S))
    mism237 = {}
    for lab, tv in tvals(p1):
        Sm, _ = E.S_numeric(t237, tv, p1, N_S)
        Cf = E.P_formula(tv, p1, N_S, "237")
        mism237[lab] = sum(1 for k in range(N_S + 1) if Sm[k] != Cf[k])
    out.append(dict(
        tag="3.1.2 Sigma(2,3,7)",
        cond=all(v == 0 for v in mism237.values()),
        what="the same engine reproduces the closed form P237 on [-1;-2;-3;-7] through "
             "q^%d at t = 3, 5, 1/7, 1: mismatches %s" % (N_S, mism237),
        proves="3.1.2 (c): the engine is not tuned to one example (a theorem of the "
               "paper is reproduced by the code that only knows the definition)",
        does_not="anything beyond q^%d" % N_S))
    # control: P237 on the E8 tree and the wrong exponent
    ctrl = {}
    for which in ("235b", "237"):
        found = 0
        for lab, tv in tvals(p1):
            Sm, _ = E.S_numeric(e8, tv, p1, min(N_S, 120))
            Cf = E.P_formula(tv, p1, min(N_S, 120), which)
            found += sum(1 for k in range(min(N_S, 120) + 1) if Sm[k] != Cf[k])
        ctrl[which] = found
    out.append(dict(
        tag="3.1.2 controls",
        cond=all(v > 0 for v in ctrl.values()),
        what="the controls P235b and P237 do not match the E8 series: %s mismatches"
             % (ctrl,),
        proves="the agreement of the checks above is not automatic",
        does_not="nothing else"))
    # ---- (d) the two routes agree (exact at N = 30)
    S30 = E.L_S(e8, 30)
    ok = True
    for lab, tv in tvals(p1):
        ev = [0] * 31
        for tp, arr in S30.items():
            v = pow(tv, tp, p1) if tp >= 0 else pow(pow(tv, -tp, p1), p1 - 2, p1)
            for k in range(min(31, len(arr))):
                if arr[k]:
                    ev[k] = (ev[k] + v * int(arr[k])) % p1
        Sm, _ = E.S_numeric(e8, tv, p1, 30)
        ok = ok and ev == Sm
    mx = max(int(np.abs(a).max()) for a in S30.values())
    out.append(dict(
        tag="3.1.2 routes",
        cond=bool(ok),
        what="the exact Laurent-polynomial route at N = 30 (largest coefficient %d) "
             "evaluated at t = 3, 5, 1/7, 1 equals the numerical route at every "
             "coefficient" % mx,
        proves="the two independent expansions of the engine agree; in particular the "
               "modular Laurent route of the first check computes the same series",
        does_not="that both routes are right (they share the tree factorisation)"))
    return out
