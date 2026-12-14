# `data/` — the numbers on the pages, as files

This folder holds the data behind the computed statements that details §K of the online notes
for the paper *On Refined BPS Invariants of 3-Manifolds* lists, in exact, plain formats (JSON
Lines, CSV, JSON), together with the scripts of `code/` that regenerate them and the verifiers
that recompute them from the definitions. Every table can be read without running our code, and
checked, to the extent its README states, by running the verifier.

Not every number on the pages is here, and not every file is regenerated independently:

* **Recorded, not recomputed:** the four-fibre refined level table `census/fourfib_refined.csv`
  (235 pairs). The verifier checks it for consistency and recomputes the 14 short pairs.
* **Primary inputs, not derived:** the order-7 tables `operators/sigma2313_order7.json` (proved
  by the exact `q`-Gosper certificate `certificates/sigma2313_order7_cert.json.gz` and the exact
  values `M = 0..40`) and `operators/sigma257_order7.json` (modulo two primes only). They were
  found by searches that are not part of this folder.
* **Not included:** the block of `B` in the pair statement;
  the coloured (Wilson-line) series of F.3.0; the orders of F.5 for `Sigma(2,3,11)`,
  `Sigma(2,3,19)`, `Sigma(2,3,25)` and `Sigma(2,3,31)`; and the computations of the further
  results page outside its section 3 (section 3 is checked in `further3/`, whose README lists
  what is not reproduced there).

* `index.json` — the machine-readable index: dataset, files, schema field by field, the page
  statements it supports, the script, the command, the verifier and its runtimes.
* `MANIFEST.json` — SHA-256 and size of every published file (data and code), for integrity.
* `code/verify.py` — one entry point: `--selftest`, `--quick`, `--full`.
* Each dataset folder has a `README.md` with its schema, conventions, regeneration command and the
  statements it supports; this file is the overview.

## Conventions

* **Rationals** are strings `"p/q"` (a bare integer when `q = 1`); no floating point except in the
  numerical tables (`asymptotics`, `roots_of_unity`), where the dataset README states the precision.
* **Series** are `"delta"` plus `"terms": [[i, j, c], ...]`, meaning `c q^(delta+i) t^j`.
* **Manifolds** are normalised Seifert invariants `[e0, [[a1,b1], ...]]` and/or a plumbing
  `(weights, edges)`, with `|H_1|` and its invariant factors.
* **Paper numbers** are cited as printed: equations `(1.1)`, `(3.1)`, `(5.27)`; sections of the
  details page by letter: `D.3.1`, `F.3.2`.
* Everything is produced by Python 3 with the standard library, `sympy`, `mpmath` and `numpy`; no
  Sage, no `scipy`. Series and certificates are exact (`int`, `fractions.Fraction`, `sympy`).

## Index of datasets

Sizes are on disk (uncompressed except where noted) and include the scripts.

| dataset | what it is | size | statements on the pages |
|---|---|---|---|
| `series/` | refined `Zhat_a(M_3;q,t)` and unrefined `Zhat_a(q)` series of the plumbed 3-manifolds displayed: the five Brieskorn spheres of H.1, `Sigma(2,3,7)` through `q^{25/2}`, the two chambers of the tree of (3.23), the two label sums of the pair A, B of (1.12)-(1.13) and the spin block of A of (1.14) | 71 kB | H.1, H.2, (1.12)-(1.14), (3.23) |
| `census/` | the 41,729 negative-definite Seifert plumbings of the range of D.1 (3 and 4 fibres), their blocks `Zhat_a(q)` of (1.1), the 92 groups of manifolds with equal multisets of blocks (260 pairs), the periodicity certificate, the labelled test, the refined separation at `t = 1/2` | 1.16 MB (0.9 MB gzipped table) | D.1-D.7, D.6.1, (1.1), (3.18), (3.19) |
| `operators/` | the difference equations in `t` that the refined series satisfy: order 4 for `Sigma(2,3,7)` (5.27), order 3 for `Sigma(2,3,5)` (5.29), order 7 for `Sigma(2,3,13)` and `Sigma(2,5,7)`, the `q -> 1` limits | 95 kB | B.6, F.3.2, F.4, (5.27)-(5.29) |
| `certificates/` | the `q`-Gosper certificate of the relation of F.3.2 and the row certificate of the order-4 equation (B.7) | 11 kB | B.7, F.3.2 |
| `roots_of_unity/` | constant terms `CT_g`, the Gauss reciprocity of E.3.2, the dictionary of E.4.2, the split into refined Chern-Simons and wall terms, the frozen values of E.5.1 and the counterexamples outside the hypothesis (H) | 216 kB | E.3-E.5 |
| `asymptotics/` | the refined Witten invariants of the three Brieskorn spheres at large level and the fits of their asymptotics (support at `b = 1`, magnitude law, phases, the fibres over `t = 1`) | 580 kB | G.1-G.5, (5.32), (5.33) |
| `proofs/` | the inventory of the 146 exact and numerical checks behind the proofs: stable limits, Bailey form, seed identity, uniqueness, star identity, recursion of `Sigma(2,3,7)`, sphere and twisted tests, classical identities | 222 kB | B.0.1, B.3.3-B.3.6, B.5-B.8, C.1-C.6 |
| `further3/` | no data files: the checks of further section 3 (the Poincare sphere in three modules, the E8 plumbing against the closed forms, `Sigma(2,3,7)` with Wilson lines, level one for SU(2)-SU(5), the character variety at `t = 1`, the `k = 2` mock side), recomputed at run time | README only | further 3.1-3.4 |

Total: 2.9 MB.

## What each dataset proves, and what it leaves open

The verifiers print this per check; the table is the short version. `code/verify.py --quick` runs
all of them (`--full` at the larger truncations).

| dataset | proves | does not prove |
|---|---|---|
| `series` | the stored series agree with a fresh computation from (1.2)-(1.5) and (3.1)-(3.2), including multi-vertex trees; the engine's two routes agree; `t = 1` is the unrefined series (1.1); the closed forms (1.9), (2.4), (5.19) and Theorem 6 are met | the identities at all orders; the block of B in the pair statement |
| `census` | the table is exactly the enumeration of D.1 in its range; rows' plumbing, `e`, `|H_1|` are consistent; blocks reproduced from (1.1); groups are the certificate classes; the certificate holds; all 260 labelled tests are complete; 25 three-fibre refined witnesses reproduced | no coincidence beyond the block cutoff (window 24); the four-fibre refined blocks are not recomputed (the level table is checked, 14 pairs recomputed); that the range is the intended one |
| `operators` | the order-3 equation of `Sigma(2,3,5)` (5.29), the order-4 equation of `Sigma(2,3,7)` and the order-7 equation of `Sigma(2,3,13)` annihilate the series to the stated orders; the `q -> 1` limits factor as printed; the certificates are exact Laurent-polynomial identities | the equations at all orders; the `q`-Gosper certificate of the order-7 equation of `Sigma(2,3,13)` is not reproduced |
| `roots_of_unity` | `CT_g`, the Gauss reciprocity, the dictionary, the split into refined Chern-Simons and wall terms, the frozen values inside (H) and the counterexamples outside it | the finite part of the radial expansion; the limits of the wall ratio printed on the page (the stored values at K <= 482 approach them); the series behind the frozen value (one route) |
| `asymptotics` | the invariants agree with the star formula at sampled levels; the amplitudes are reproduced by an independent fit; the support at `b = 1`, the magnitude law with the paper's `Y`, `Y_alpha(1) = 24 pi^2 a_alpha(2)/a_alpha(1)` | the fit model itself (exponents, labels, `CS` are inputs); the phases where `beta > 1/2`; the periods of (5.35) |
| `proofs` | the listed statements of B.0-B.8 and C.1-C.6 at their stated truncations or exactly | (3.29) for all `k` (checked for `k <= 60`); the torus knots outside the listed ones; the generic-`t` conjecture; the non-simply-laced analogue of B.8 |
| `further3` | the identities of further 3.1-3.4 at the truncations of its README (q-series modulo two primes), two implementations of the level-one sums | exactness of the q-series identities; the coloured plumbing series of 3.1.9 for `c = 1, 2`; the periods of 3.3.2; 3.3.3-3.3.4 |

## How to regenerate and verify

```
python3 code/verify.py --selftest     # this installation: hashes, index, engine (seconds)
python3 code/verify.py --quick        # every dataset at laptop truncation (about 15 minutes)
python3 code/verify.py --full         # every dataset at full truncation (see the per-dataset runtimes)
```

Per dataset (the same commands that `verify.py` runs):

| dataset | regenerate (write the files) | verify |
|---|---|---|
| `series` | `python3 code/series/make_series.py` (about 3 min) | `python3 code/series/verify_series.py --quick` (5 min) / `--full` (about 5 min) |
| `census` | `python3 code/census/make_census.py --full` (about 30 min) | `python3 code/census/verify_census.py --quick` (1 min) / `--full` (about 33 min) |
| `operators`, `certificates` | `python3 code/operators/build_operators.py` (reads the two primary operator tables) | `python3 code/operators/verify_operators.py --quick` (25 s) / `--full` (about 20 min) |
| `roots_of_unity` | `python3 code/roots_of_unity/build_roots_of_unity.py` | `python3 code/roots_of_unity/verify_roots_of_unity.py --quick` (2 s) / `--full` (about 70 s) |
| `asymptotics` | `python3 code/asymptotics/build_asymptotics.py` (about 110 s cold) | `python3 code/asymptotics/verify_asymptotics.py --quick` (1 s) / `--full` (3 s) |
| `proofs` | `python3 code/proofs/verify_proofs.py --table` (the inventory is written by the checks) | `python3 code/proofs/verify_proofs.py --quick` (4 min) / `--full` (about 17 min) |
| `further3` | nothing to write (recomputed at run time) | `python3 code/further3/verify_further3.py --quick` (3 min) / `--full` (about 11 min) |

The engine `code/zhat.py` computes `Zhat_a(M_3;q,t)` for any negative-definite plumbing tree; the
`series` dataset is its output and its own verifier checks it against the paper's closed forms.
See `code/README.md` for which dataset keeps its own implementation and why.

## Files and integrity

`MANIFEST.json` lists every file under `data/` and `code/` (except itself) with its SHA-256 and
size; `code/verify.py --selftest` checks the list against the disk and reports any file that is
missing, changed or not listed. `index.json` says which statements each dataset supports.

Weights: `data/census/seifert_manifolds.csv.gz` is gzip (41,729 rows); everything else is plain
text. Nothing in these files is specific to a machine, a user or a date: paths are relative to the
folder that contains `data/` and `code/`, and paper numbers are the printed ones.
