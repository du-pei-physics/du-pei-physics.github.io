# `code/operators`

Python 3 with `sympy` only (no Sage, no scipy).  Exact arithmetic throughout: integers and
`fractions.Fraction` for series and certificates, `sympy` for polynomial identity checks.

```
qlib.py                exact Laurent polynomials in several variables and truncated power series
build_operators.py     writes data/operators/* and data/certificates/* except the two primary tables
verify_operators.py    --quick (~40 s) / --full (about 21 min on a laptop, measured)
cert2313_exact.py      exact q-Gosper certificate of the order-7 equation of Sigma(2,3,13)
```

## Running

```
cd code/operators
python3 build_operators.py
python3 verify_operators.py --quick      # a few minutes on a laptop
python3 verify_operators.py --full       # larger truncations, same checks
```

`build_operators.py` reads the two primary tables
`../../data/operators/sigma2313_order7.json` and `../../data/operators/sigma257_order7.json`
(the coefficient tables found by the modular searches of further §3.3.4(a)) and rewrites every
other file of the two data folders.  `verify_operators.py` recomputes everything from the
definitions: the series from the closed forms of the paper, the `q -> 1` limits, the row
coefficients of the certificate, the `q`-Gosper identity, and the modular relation of
`Sigma(2,5,7)` applied to the stored coefficient data.  It does not import `build_operators.py`.

`--quick` / `--full` differ only in the truncations:

| quantity | quick | full |
|---|---|---|
| `Sigma(2,3,7)`: `q`-degree, `t`-degree | 40, 8 | 150, 20 |
| `Sigma(2,3,5)`: `q`-degree, `m` | 40, 10 | 150, 24 |
| `Sigma(2,3,13)`: `M`, `q`-degree | 8, 60 | 30, 240 |
| closure identity `n` | 12 | 20 |
| insertion sums: `t`-degree, `q`-degree | 7, 14 | 11, 28 |
| `Sigma(2,5,7)`: nullity boxes | 3 of 4 | all 4 |

Both modes were run to completion; every check passes.

## What each check proves

Every check prints one line saying what it establishes and what it leaves open; the same
information is in `../../data/operators/README.md` and `../../data/certificates/README.md`.  In
short: the annihilation of the series is checked to a finite order (all four manifolds), the
`q`-Gosper identity of details F.3.2 and the row identity of details B.7 are exact polynomial
identities (no truncation), the `q`-Gosper certificate of the order-7 equation of `Sigma(2,3,13)`
is an exact Laurent-polynomial identity (`2313-cert-exact`) whose stored witness is verified
directly (`2313-cert-stored`), the exceptional initial values `M = 0..40` are checked exactly
(`2313-initial-exact`), the manifold records are compared with the plumbings of details H.1
(`manifolds`), and the two truncation-dependent steps are marked as such in the output.
