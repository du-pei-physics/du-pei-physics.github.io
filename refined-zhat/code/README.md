# `code/` — the scripts that regenerate and verify `data/`

Python 3 (3.8 or later) with the standard library, `sympy`, `mpmath` and `numpy`. No Sage, no
`scipy`. Series and certificates are exact (`int`, `fractions.Fraction`, `sympy`); floats appear
only in the numerical datasets (`asymptotics`, `roots_of_unity`), at the precision stated there.

All commands are written from the folder that contains `data/` and `code/` (the folder of these
pages); the scripts locate their data relative to their own file, so their working directory does
not matter.

## Entry point

```
python3 code/verify.py --selftest     # installation: imports, hashes of MANIFEST.json, index, engine (seconds)
python3 code/verify.py --quick        # every dataset at laptop truncation (about 15 minutes)
python3 code/verify.py --full         # every dataset at full truncation (about 95 minutes)
python3 code/verify.py --list         # the datasets and their runtimes
python3 code/verify.py --only census --quick
```

`--selftest` checks the Python environment, that every file listed in `data/MANIFEST.json` is
present with its SHA-256 and size and that nothing under `data/` or `code/` is unlisted, that
`data/index.json` points at files that exist, and that the engine's two routes agree on two trees
(and with the unrefined series at `t = 1`). `--quick` and `--full` run the per-dataset verifiers in
turn, stream their output, and print for each dataset what its checks prove and what they leave
open. The exit status is 0 only if every check passed; a failing check is a finding about the data
or the page and is repeated in the summary.

## Layout

```
zhat.py            the engine: Zhat_a(M_3;q,t) for any negative-definite plumbing tree, from
                   (1.2)-(1.5) (the lattice form) and (3.1)-(3.2) (the m-sum), with the
                   unrefined series (1.1), both chambers of a vertex, and H_1
verify.py          --selftest / --quick / --full for everything
series/            make_series.py, verify_series.py            (dataset series)
census/            censuslib.py, affine.py, refined.py, make_census.py, verify_census.py
operators/         qlib.py, build_operators.py, verify_operators.py   (operators, certificates)
roots_of_unity/    rtu_core.py, rtu_state_sum.py, build_roots_of_unity.py, verify_roots_of_unity.py
asymptotics/       as_core.py, build_asymptotics.py, verify_asymptotics.py
proofs/            common.py, qseries.py, kernel_series.py, the check scripts, verify_proofs.py
further3/          the checks of further section 3 (poincare, e8eng, e8ind, s237, level_one,
                   level_one_ind, charvar, k2mock), verify_further3.py
```

Each script's docstring states what it writes or checks and which paper equations it uses.

## The engine and the datasets that keep their own computation

`zhat.py` is the engine: the refined series of any negative-definite tree, its two independent
routes and the unrefined limit. It also has a Wilson-line insertion: the monic
P_lambda(z_v;q,qt) with the label shifted by lambda at v, which with the paper's mathsf t = qt
reproduces (4.1) at end vertices of chains and the torus-knot statement (4.4) at interior
vertices (checked exactly for the trefoil and the end vertices, lambda = 1, 2). The `series` dataset is its output and
imports it; nothing else duplicates it in the sense of computing the same `(q,t)` series for the
same manifolds. The other folders compute different objects, or the same object in a normalisation
that is part of what they test:

* **`census/`** computes the blocks of (1.1) per label in integer form (`X = 4|H_1|x`,
  `C4 = 4c`) and, in `refined.py`, the refined blocks of (3.1)-(3.2) at a *fixed rational* `t`,
  decomposed into `t^gamma q^delta` times a power series. `zhat.py` returns the `(q,t)` series per
  label with the prefactor `q^{(2-gamma)/4}` and the `(z-1/z)` chamber normalisation, so
  reproducing the census's per-label `(gamma, delta, {k: coefficient})` records from it needs a
  renormalisation layer that is exactly the layer the census is testing; the census block code is
  therefore kept as the independent implementation. Its cost is not the issue (`block_data` takes
  about 8 ms per four-fibre manifold, so the 41,729-row table is a few minutes; the four-fibre
  *refined* enumeration is the slow part and is out of reach for 13-26 vertices, which is why the
  four-fibre level table of D.5 is a recorded exact comparison, see `data/census/README.md`). A
  coefficient-by-coefficient equality of `censuslib.block_data` with `zhat.unrefined_series` was
  **not** established here: the two label normalisations differ, and the comparison is left open.
* **`operators/`** recomputes the series of `Sigma(2,3,7)`, `Sigma(2,3,5)` and `Sigma(2,3,13)`
  from the paper's closed forms (1.9), (5.19) and the recursion of Theorem 6 — the objects the
  difference equations act on. That is deliberate: the claim is that the operators annihilate the
  series as printed, not the engine's output. The same closed forms are also checked inside
  `series/verify_series.py` (`cf_theorem6`), so the two public implementations must and do agree
  where they overlap.
* **`proofs/`** needs the *open* series of a tree at a vertex, `[Y^M] Phi` of B.3.3, which tracks
  an extra variable and is a different object from `Zhat_a`; `qseries.py` and `kernel_series.py`
  implement it and are kept.
* **`roots_of_unity/`** evaluates blocks, Gauss sums and the refined Chern-Simons invariants at
  roots of unity with the Hurwitz regularisation of E.3; `zhat.py` is a formal `(q,t)` series and
  does not do this. Different object; kept.
* **`asymptotics/`** computes the Aganagic-Shakirov refined invariants at `q = e(1/N)` from the
  star formula of section G; different object; kept.

## Verification, per dataset

| dataset | verifier | quick | full |
|---|---|---|---|
| series | `series/verify_series.py` | 5 min | about 5 min |
| census | `census/verify_census.py` | 1 min | about 33 min |
| operators, certificates | `operators/verify_operators.py` | 25 s | about 20 min |
| roots_of_unity | `roots_of_unity/verify_roots_of_unity.py` | 2 s | about 70 s |
| asymptotics | `asymptotics/verify_asymptotics.py` | 1 s | 3 s |
| proofs | `proofs/verify_proofs.py` | 4 min (146 checks) | about 17 min |
| further3 | `further3/verify_further3.py` | about 3 min | about 11 min |

The full runtimes were measured in a complete `--full` run on a laptop, in which every check
passed.

## Reproducing a dataset from scratch

The command for each dataset is in `data/README.md` and in the dataset README; the two primary
operator tables (`data/operators/sigma2313_order7.json`, `sigma257_order7.json`) are inputs found
by the modular searches described in the notes, and `build_operators.py` rewrites every other file
of `operators/` and `certificates/` from them. The census full build takes about 30 minutes; the
series build about 3.
