# `data/certificates` — `q`-Gosper and row certificates

Certificates that a difference equation of `../operators/` holds, in a form that is checked by a
finite number of polynomial identities rather than by a truncated series.

## Files

| file | content | statement it supports |
|---|---|---|
| `sigma237_row.json` | row certificate for the order-4 equation of `Sigma(2,3,7)`: the row form of the operator, its target recurrence `p_N`, and the per-summand closure identity | details B.7; paper Theorem 7 (5.27) |
| `sigma2313_gosper.json` | the eight coefficient polynomials `c_j` of the relation among the insertion sums `S^{[j]}` of `Sigma(2,3,13)`, and an exact `q`-Gosper certificate `T(Z)` for it | details F.3.1, F.3.2, F.3.3; further §3.3.4(a) |
| `sigma2313_order7_cert.json.gz` | the 21 fraction-free numerators `N_n = D_n u_n` of the `q`-Gosper certificate of the order-7 equation of `Sigma(2,3,13)` | details F.5; further 3.3.4(a) |

## Schema

`sigma237_row.json`

* `statement` — the definitions in words: `T(q,t) = S(q,t)/(qt;q)_inf = sum_N e_N t^N/(q;q)_N`,
  `e_N = sum_n c_n q^{(n+1)N}` with `c_n = (-1)^n q^{n(n+1)/2}/(q;q)_{2n}`, the row
  `[t^N] (1-qt) sum_j b_j T(q,q^j t)/(qt;q)_j = -q^6 p_N/(q;q)_{N-4}`, the recurrence
  `p_N = e_N - q^2(1+q)e_{N-2} + q^{N+1} e_{N-3} + q^5 e_{N-4}` (rows `N < 4` vanish), and the
  closure `c_n (z_n^2-q^2)(z_n^2-q^3) + q^4 z_n c_{n-1} = 0`, `z_n = q^{n+1}`, `c_{-1} = 0`.
* `target` — `p_N` written as a map `"d" -> [[q-exp, z-exp, coeff],...]`, the coefficient of
  `e_{N-d}` (`z = q^N`; note `b_3 = q^{N+1} = z q`).
* `row_coefficients` — the same map for the coefficient `c_d(q,z)` of `e_{N-d}/(q;q)_{N-d}` in
  `[t^N] L_T` computed from the operator (`L_T = (1-qt) sum_j b_j T(q,q^j t)/(qt;q)_j`).
  The checked identity is `c_d(q,z) = -q^6 b_d(q,z) prod_{i=d}^{3}(1 - z q^{-i})` for
  `d = 0,2,3,4` and `c_d = 0` otherwise.  The factors are strings because they are rationals
  in the `q`-exponent sense (they are integers).

`sigma2313_gosper.json`

* `relation` — `sum_{j=0}^{7} c_j(q,t) S^{[j]}(q,t) = 0` and the definition of
  `S^{[j]} = sum_{m>=r>=0} (-1)^m q^{m(m+1)/2-jm}(qt;q)_m t^r q^{r(r+1)}/((q;q)_{m-r}(q;q)_{2r})`.
* `coefficients` — the eight polynomials as `{"j": j, "terms": [[q-exp, t-exp, coeff],...]}`.
* `certificate` — the objects of the proof, as formulas: `tau_j(M,r)`, `F(M,r) = sum_{j,i}
  c_{j,i} tau_j(M-i,r) = tau_0(M,r) R(Q,Z)`, the explicit `R`, `A(Z) = qQ^2-qQZ`,
  `B(Z/q) = (1-Z^2/q)(1-Z^2)`, `T(Z) = -q^9 (Q-1)(Q-q)(Q-q^2) Z^{-7}`, the identity
  `R = A(Z) T(qZ) - B(Z/q) T(Z)`, and the telescoping conclusion with its two boundary terms.
* `classical_limit.curve` — `P(t,x) = -sum_j c_j(1,t) x^j`, the curve of details F.3.3.

## What the checks prove

* `sigma237_row.json`: the two identities are exact identities of Laurent polynomials
  (verified with sympy, cross-multiplied, no truncation).  Together they say that the operator's
  `N`-th row is `-q^6 p_N/(q;q)_{N-4}` for **arbitrary** coefficients `e_N`, so the difference
  equation is equivalent to the four-term recurrence `p_N = 0`; the closure identity is a
  per-summand statement.  What is **not** re-checked here: the summation of the closure over `n`
  (the step from the closure to `p_N = 0` for all `N`).  A direct evaluation of `p_N` from the
  closed form of `c_n` did not reproduce the vanishing recorded on the pages, so that step is
  left as a statement of details B.7 and not as a checked one.
* `sigma2313_gosper.json`: `R = A T(qZ) - B(Z/q) T(Z)` is a single identity of Laurent polynomials
  in `q, Q, Z` (verified with sympy).  With `G(M,r) = B(Z/q)T(Z) f(M,r)` it gives
  `F(M,r) = G(M,r+1) - G(M,r)`; `G(M,0) = 0` (the factor `1-Z^2`) and `G(M,M+1) = 0` (as
  `1/(q;q)_{M-r} = 0` at `r = M+1`).  Hence `sum_r F(M,r) = 0`, i.e. the relation holds for the
  coefficients of `t^M` for **every** `M >= 0` — a proof, not a check to finite order, of the
  relation among the insertion sums `S^{[j]}`.

## The order-7 certificate of `Sigma(2,3,13)`

`sigma2313_order7_cert.json.gz` stores the `q`-Gosper witness of the **order-7 equation of
`Sigma(2,3,13)` itself** (the operator of `../operators/sigma2313_order7.json`) as an exact
identity.  For `Q = q^M`, `X = q^r`, `psi_M = sum_{r=0}^M f(M,r)` with
`f(M,r) = q^M/(q;q)_M (-1)^r q^{r(r+1)/2+rM}/((q;q)_{2r}(q;q)_{M-r})`, the operator applied
to `f` is

`Lambda = sum_{j,i} b_{j,i}(q) Q^j q^{-ji-i} X^{-i} prod_{l<i}(1-Q q^{-l})(1-Q X^{-1}q^{-l})`,

and the certificate is the identity `Lambda = A(X)U(qX) - B(X/q)U(X)` with
`A(X) = -qQ(X-Q)`, `B(X) = (1-qX^2)(1-q^2X^2)` and `U = sum_{n=-24}^{-4} u_n X^n`.
Writing `D_n = prod_{k=-24}^{n}(q^{k+1}Q^2-1)` and `N_n = D_n u_n`, the file stores the 21
polynomials `N_n` (`n = -24..-4`, 64,176 monomials in total; 338,566 bytes gzip, 970,237 bytes raw);
`u_n = N_n/D_n`.  The four coefficients at `X^{-3},...,X^0` vanish identically.  The
telescoping boundary terms vanish because `B(X/q)` contains `1-X^2` (`G(M,0) = 0` at `X=1`)
and `A(X)` contains `X-Q` (at `r=M`, `X=Q`, the step to `r=M+1` vanishes, and
`1/(q;q)_{-1} = 0`).  Hence the equation holds for every `M` outside the pole set
`{2,...,11}` of `u_n(q^M)`.

Schema: `dataset`, `kind`, `manifold`, `operator` (the table file), `statement` (the formulas),
`lo`/`hi` (`-24`/`-4`), `counts` (`n -> number of monomials`), and `numerators`, a list of
`{"n": n, "terms": [[q-exp, Q-exp, coeff], ...]}`.  Coefficients are integers; the exponents
are signed integers (Laurent in `q`, polynomial in `Q`).

`../../code/operators/cert2313_exact.py` checks the stored file directly (`2313-cert-stored`:
the 21 identities of the recurrence for `N_n` plus the four vanishing coefficients, no
re-derivation; a perturbed stored numerator is rejected by `2313-cert-stored-control`),
re-derives it from the operator and checks the four consistency conditions
exactly (`2313-cert-exact`, with its perturbed-operator control `2313-cert-control` and a
modular cross-check `2313-cert-modp`), and verifies the two boundary terms
(`2313-cert-endpoints`).  The exceptional set `M = 2..11` is covered by the exact initial-value
check `2313-initial-exact` (`M = 0..40` in `--full`, `M = 0..15` in `--quick`), so together the
two checks prove the equation for every `M >= 0`.  What is **not** re-checked here: the
minimality of the order (it follows from the irreducibility of the classical curve, checked by
`2313-classical`), and the operator table itself, which is an input found by the modular search
of further 3.3.4(a).  The file is regenerated by
`cd code/operators && python3 cert2313_exact.py --write-cert`.

## How to regenerate

```
cd code/operators
python3 build_operators.py              # writes both files (~5 s)
python3 verify_operators.py --quick     # checks them (~25 s)
```
