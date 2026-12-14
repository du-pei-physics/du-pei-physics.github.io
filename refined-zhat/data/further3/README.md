# data/further3 — the checks of further section 3

This folder holds no tables.  Every number of `further/3_qser.html` §3 that is
reproduced here is recomputed at run time from one of three public sources:

* `code/zhat.py`, the bundle's engine for the refined series of a plumbing, and
  `code/further3/e8eng.py`, a second engine written from the definitions
  (1.2)–(1.5) and (3.1)–(3.2) of the paper, for the one-chamber series of the
  E8 plumbing and of the star `[-1;-2;-3;-7]`;
* the paper's closed forms, which are the *objects of comparison* — the
  one-line sum (eq:S235) of 3.1, the closed form (1.9) of Σ(2,3,7), the level-one
  product of 3.2.3 and the three sums of 3.1.9 — and the polynomials and labels
  printed on the page itself (the table of 3.3.1);
* `data/operators/classical_limits.json` (the classical limits of the
  `t`-difference equations), for the `t = 1` fibres of 3.3.1.

The two private inputs of the earlier scripts are therefore not needed: the
one-chamber series of the E8 plumbing through q^130 is recomputed here by
`e8eng.py` (the Laurent-polynomial route, modulo two primes), and the coloured
one-chamber series of Σ(2,3,7) is **not** recomputed to q^198 — see "what is not
reproduced" below.

## Files

| file | content |
|---|---|
| `code/further3/qlib.py` | truncated q-series over Z/p (numpy int64), modulo two primes below 2^20 |
| `code/further3/poincare.py` | 3.1.1, 3.1.3, 3.1.5, 3.1.6, 3.1.7, 3.1.8: the q-series identities of the one-line sum (eq:S235) |
| `code/further3/e8eng.py` | the independent engine: `S_numeric(tree,t,p,N)` (numerical t) and `L_S(tree,N)` (Laurent polynomial in t) |
| `code/further3/e8ind.py` | 3.1.2: E8 against the closed form, Σ(2,3,7) as a positive control, the u-expansion through q^130 |
| `code/further3/s237.py` | 3.1.9: the three one-line sums, the shift identity, the mirror images, the t = 1 mock thetas |
| `code/further3/level_one.py` | 3.2.2, 3.2.3: the strata sum over the roots (modulo 2^61−1), level one, large and boundary level |
| `code/further3/level_one_ind.py` | 3.2.2, 3.2.3: a second implementation in exact rational arithmetic |
| `code/further3/charvar.py` | 3.3.1, 3.3.2: the character variety, the curves at t = 1, the Galois interpolation |
| `code/further3/k2mock.py` | 3.4.1, 3.4.2: the orders of the mirrored k = 2 terms, the three quadratic fields |
| `code/further3/verify_further3.py` | the entry point (`--quick`, `--full`, `--list`, `--only`) |

## Truncations

`--full` uses the truncations printed on the page; `--quick` smaller ones.
The page's number is given first where the two differ.

| statement | check tag | full | quick |
|---|---|---|---|
| 3.1.1 | `3.1.1 two forms` | n ≤ 12, symbolic | n ≤ 8 |
| 3.1.2 | `3.1.2 u-expansion` | u^0..u^9 through q^130 | q^60 |
| 3.1.2 | `3.1.2 E8 closed form`, `3.1.2 Sigma(2,3,7)` | q^240 at t = 3, 5, 1/7, 1 (page: q^240, modulo primes near 2^27, with a CRT reconstruction of the q^240 coefficient at t = 3; here q^240 modulo one prime) | q^80 |
| 3.1.3 | `3.1.3 u-expansion` | u^14, q^400 | q^120 |
| 3.1.5 | `3.1.5 t=1` | q^400 | q^120 |
| 3.1.5 | `3.1.5 residues` | q^200 | q^100 |
| 3.1.6 | `3.1.6 gluing` | n ≤ 30, exact | n ≤ 30, exact |
| 3.1.7 | `3.1.7 mirror`, `3.1.7 sectors` | n ≤ 10 symbolic, q^400 | q^120 |
| 3.1.8 | `3.1.8 Wilson line` | n ≤ 7 symbolic, q^300 | q^100 |
| 3.1.9 | `3.1.9 t=1` | q^300 | q^100 |
| 3.1.9 | `3.1.9 shift` | q^170 | q^60 |
| 3.1.9 | `3.1.9 plumbing series` | q^20 (page: q^198, not reached) | q^14 |
| 3.2.3 | `3.2.3 level one`, `3.2.3 pruning` | SU(2), SU(3) complete; SU(4) mod t^30, SU(5) mod t^16, two values of q^{1/2} | SU(4) mod t^16, SU(5) mod t^9 |
| 3.2.2 | `3.2.2 large level`, `3.2.2 boundary level` | complete | complete |
| 3.2.3 | second implementation `3.2.3 level one` | N = 2..5, t-orders 12, 24, 52, 100, s = 2, 3, 5 | N = 2, 3 only, s = 2, 5 |
| 3.3.1 | `3.3.1 Sigma(...)`, `3.3.1 ... roots` | five spheres + Σ(2,3,19) | Σ(2,3,5), (2,3,7), (2,3,13) |
| 3.3.2 | `3.3.1/2 ... counts`, `3.3.2 ... Galois` | five spheres + Σ(2,3,19) | three spheres |
| 3.4.1 | `3.4.1 Sigma(...)` | m ≤ 16 | m ≤ 10 |
| 3.4.2 | `3.4.2 discriminants` | exact | exact |

## How to run

```
python3 code/further3/verify_further3.py --quick      # about 3 minutes
python3 code/further3/verify_further3.py --full       # about 11 minutes (measured)
python3 code/further3/verify_further3.py --only 3.1.7 --full
```

The verifier needs `numpy`, `sympy` and `mpmath`, and the bundle's
`code/zhat.py` and `data/operators/classical_limits.json` (it finds them
relative to its own file).  Measured on the machine of the run: `--quick`
about 3 minutes, `--full` about 11 minutes, under 1 GB of memory.

## What the checks prove, and what they do not

* The q-series identities of 3.1 are checked **modulo two primes** (1000003 and
  1000033) rather than in exact integer arithmetic; a nonzero difference could
  in principle vanish modulo both (probability below 1e-12 per coefficient).
  The identities of 3.1.6 are exact integers, and the mirror images of 3.1.7,
  3.1.8, 3.1.9 are symbolic (sympy).
* Every check is a truncation: nothing here proves an identity at all orders.
* 3.1.2: the u^0..u^9 coefficients are determined exactly only below 4.5e12
  (the largest one is about 1.3e9); the comparison at t = 3, 5, 1/7, 1 is a
  comparison at four specialisations of t, at one prime, and the exact recovery
  of the q^240 coefficient at t = 3 by CRT (which the page reports) is not
  reproduced.
* 3.1.3: the coefficient of u^N starts at q^0, q^0, q^1, q^2, q^4, q^7, ...,
  q^57, q^67 for N = 0..14, so a truncation at q^60 does not reach u^14.  The
  full mode uses q^400, where every coefficient through u^14 is tested; the
  check message states the truncation.
* 3.1.5: the identification of ONE(q,1) with the false theta function of
  Σ(2,3,5), and the identification of the two products with Slater's 62 and 95,
  are cited on the page and not proved here; only the q-series identities are.
* 3.1.7, 3.1.8: Watson's relation χ_0 = 2F_0 − φ_0(−q) and the paper's Wilson
  line statement are cited, not proved; the truncations are as in the table.
* **3.1.9 is only partially reproduced.**  The three one-line sums are checked
  against the coloured one-chamber series of `[-1;-2;-3;-7]` for c = 0 only.
  For c = 1, 2 the page's truncation q^198 is out of reach of `code/zhat.py`
  (about 34 s at q^40, so hours at q^198), and the colour convention of
  `code/zhat.py` (a shift of the label at the coloured vertex, Theorem 3 of the
  paper) did not reproduce the factors w_1, w_2 of 3.1.9 at low order in this
  implementation; that comparison is therefore missing, not failed.  What is
  checked for c = 1, 2 is the shift identity, the termwise mirrors and the
  three mock theta functions at t = 1.
* 3.2: the truncation in t is stated in every message.  The complete identity
  for SU(4) (degree 49) and SU(5) (degree 94) rests on the second
  implementation, whose t-orders are 52 and 100 (full mode) at three exact
  values of q^{1/2}.  The page's third implementation (SU(4) to t^49 and SU(5)
  to t^94 at q^{1/2} = 2, 3) is not reproduced.
* 3.3: the irreducibility of the m_M, the label sets and the polynomial f are
  the page's claims; the checks compute the character variety independently and
  compare.  The periods (the numerical labelling of the sheets for
  Σ(2,3,13) and Σ(2,5,7)) are not recomputed: the check that exactly n_M
  bijections give a rational f shows that a Galois-equivariant labelling exists,
  not which one the periods give.  The t-dependence of the classical curve is
  not checked, only its t = 1 fibre.  For Σ(2,3,11) and Σ(2,5,7) there is no
  classical limit in the bundle, so their rows are checked through the
  characters only.
* 3.3.3 and the general conjecture of 3.3.4 are not checked here (the curves of
  Σ(2,3,13) and Σ(2,5,7) are taken from the page), and of 3.3.4(a) only the
  value c(1) = −125 of the factor c(t) appears, as the constant of the t = 1
  fibre of Σ(2,3,13).
* 3.4: only the orders of the first m ≤ 16 terms and the three discriminants
  are checked; no statement is made about a resummed mock side.
