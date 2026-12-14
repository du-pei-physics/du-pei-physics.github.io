# `data/operators` — difference equations in `t`

Linear `q`-difference equations `sum_j b_j(q,t) S(q, q^j t) = 0` for refined series `S(q,t)`
of Seifert manifolds, and their `q -> 1` limits.

Conventions: `q` and `t` are the refinement variables; the shift is `sigma: t -> q t`;
`(a;q)_n = prod_{i=0}^{n-1}(1-a q^i)`; `1/(q;q)_n = 0` for `n < 0`.
Manifolds are written as normalised Seifert invariants `[e0, [[a1,b1],...]]` with `0 <= b_i < a_i`,
for the negative-definite plumbing of details H.1 (Euler number `e = e0 + sum_i b_i/a_i < 0`):
`Sigma(2,3,7) = [-1, [[2,1],[3,1],[7,1]]]`, `Sigma(2,3,13) = [-1, [[2,1],[3,1],[13,2]]]`,
`Sigma(2,5,7) = [-1, [[2,1],[5,1],[7,2]]]`, `Sigma(2,3,5) = [-2, [[2,1],[3,2],[5,4]]]` (the
negative `E_8` plumbing). `|H1| = |e0 a1a2a3 + sum_i b_i a_j a_k| = 1` for all four, and
`verify_operators.py` checks each stored record against the H.1 plumbing (`manifolds`).

## Files

| file | content | statement it supports |
|---|---|---|
| `sigma237_order4.json` | order-4 equation of `Sigma(2,3,7)`, exact integer coefficients | paper Theorem 7, eq. (5.27); details B.7 and B.0 |
| `sigma235_order3.json` | order-3 equation of `Sigma(2,3,5)`, exact integer coefficients | paper eq. (5.29); further §3.3 |
| `sigma2313_order7.json` | order-7 equation of `Sigma(2,3,13)`, exact integer coefficients, `deg_t <= 12`, `deg_q <= 43` | further §3.3.4(a); further §3.3.1; details F.5 (order exactly 7) |
| `sigma257_order7.json` | order-7 relation of `Sigma(2,5,7)` through `t`-degree 16, **modulo two primes** at a fixed `q = q0`, with the coefficient data it is checked on | further §3.3.4(a) (the computed order-7 relation) |
| `classical_limits.json` | `q -> 1` limit `sum_j b_j(1,t) y^j = c(t) P(t,y)` of each operator, factorised | paper eqs. (5.30)-(5.33); further §3.3, §3.3.4(a) |

## Schema

A record is one JSON object.

* `dataset` — always `"operators"`.
* `kind` — what kind of statement the record holds.
* `manifold` — `name`, `seifert` = `[e0, [[a,b],...]]`, `h1_order` = `|H1|`, `h1_invariants`,
  `convention`.
* `series` — `expression` (the closed form the equation applies to, as text), `t_degrees`
  (which powers of `t` occur: nonnegative, or nonpositive for `Sigma(2,3,5)`), `source`.
* `operator.form` — the equation, e.g. `sum_{j=0}^{4} b_j(q,t) S(q, q^j t) = 0`; for
  `Sigma(2,3,13)` also `sum_j b_j(q,t) (qt;q)_j S(q,q^j t) = 0`, which is the same equation
  because `(qt;q)_j (q^{j+1}t;q)_inf = (qt;q)_inf` — both forms are recorded.
* `operator.order` — the largest `j`.
* `operator.max_t_degree`, `max_q_degree`, `min_q_degree` — degrees of the coefficient
  polynomials in `t` and in `q` (`min_q_degree` may be negative).
* `operator.normalisation` — how the (homogeneous) equation is fixed: integers, no common factor,
  etc.  Any non-zero rational multiple of the coefficient vector gives the same equation.
* `operator.coefficients` — a list of records `{"j": j, "t": d, "q0": m, "c": [c_0,...,c_K]}`
  meaning the term `q^{m+k} t^d` of `b_j` has coefficient `c_k`.  Read it as
  `b_j(q,t) = sum_{(d,m,c) in coefficients with j} t^d q^m (c_0 + c_1 q + ... )`.
  Rationals would appear as strings `"p/q"`; here all coefficients are integers.
* `operator.source` — where the equation comes from (paper/notes section, search).
* `supports` — the statements of the pages the record supports.

For `sigma257_order7.json` the operator is a **modular specialisation**: `operator.primes` is a
map `"<prime>" -> {"q0": q0, "b": {"j": [[i, coeff], ...]}, "annihilates_to": 140, "nullity":
{"J,I": dim}}`, where `b[j][i]` is the coefficient of `q0^{j(M-i)}`-weighted `G_{M-i}`, i.e. the
value at `q = q0` of `b_j`'s `t^i` coefficient.  `psi_data.values["<prime>"]` holds
`psi_N = [t^N] G`, `N = 0..140`, in `F_p`; `minimality` records the dimension of the space of
relations in the boxes `(J,I)`.

`classical_limits.json`: `curves.<manifold>.C` is `sum_j b_j(1,t) y^j` written as
`[[y-degree, t-degree, coeff],...]`; `factorisation` lists the irreducible factors as strings
(the content `c(t)` is the factor free of `y`), `y_degree` its `y`-degree.

## How to regenerate

```
cd code/operators
python3 build_operators.py         # ~5 s, rewrites every file here except the two tables
python3 verify_operators.py --quick   # ~25 s
python3 verify_operators.py --full    # about 20 minutes
```

`build_operators.py` contains the two operators printed in the paper as literals and computes
`classical_limits.json` and the certificates from the tables.  The two tables
`sigma2313_order7.json` (found by the modular search described in further §3.3.4(a)) and
`sigma257_order7.json` (found by the modular search of further §3.3.4(a)) are the primary data of
this folder; `build_operators.py` reads them and rewrites everything else.  Neither operator can be
*derived* here: a derivation is the search (hundreds of specialisations `q = q0` plus reconstruction),
so the tables are published and checked instead — `verify_operators.py` applies them to the series
recomputed from the closed forms.

## The order-3 equation of `Sigma(2,3,5)`

The stored table `sigma235_order3.json` is the order-3 equation printed in the paper (5.29), with
`b_0 = (1+qt)(1-q^3t^2)`. Applied to the series printed with it,
`S(q,t) = sum_m (-1)^m q^{m(3m-1)/2} t^{-m} (qt;q)_m/(q;q)_{2m}`, it gives zero to the stated order
(`235-operator`); the control (adding 1 to one coefficient of `b_1`) gives a non-zero residual.

## What the checks do and do not prove

`verify_operators.py` recomputes `S` from the closed forms of the paper and applies the stored
operators: residual zero for `Sigma(2,3,7)` through `q^40, t^8` (quick) / `q^150, t^20` (full) and
for `Sigma(2,3,5)` in the corresponding `t`-range, and for the coefficients `psi_M` of
`Sigma(2,3,13)` for `M = 0..8` (quick) / `0..30` (full).  That is a check to a finite order, not a
proof.  For `Sigma(2,3,13)` the proof of the order-7 equation is the exact `q`-Gosper certificate
`../certificates/sigma2313_order7_cert.json.gz` (witness `U = sum_{n=-24}^{-4} u_n(q,Q) X^n`),
checked by `code/operators/cert2313_exact.py` (`2313-cert-exact`, `2313-cert-stored`), with the
values `M = 0..40`, which contain the poles `M = 2..11` of the certificate, checked exactly
(`2313-initial-exact`); `2313-gosper` repeats the consistency conditions at random points modulo
a prime as an independent cross-check.  The certificate `../certificates/sigma2313_gosper.json`
is that of a different identity, the relation among the insertion sums of details F.3.2.  The
certificate of `details B.7` for the order-4 equation is stored in
`../certificates/sigma237_row.json`.  The `Sigma(2,5,7)` relation is shown only modulo two primes,
on data computed in the plumbing model (it is not recomputable from the closed form inside this
dataset).
