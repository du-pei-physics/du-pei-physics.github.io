# Refined Witten asymptotics: `data/asymptotics/`

Numbers behind details **§G** (refined Witten asymptotics of the five Brieskorn spheres
Σ(2,3,5), Σ(2,3,7), Σ(2,3,11), Σ(2,3,13), Σ(2,5,7) via Aganagic–Shakirov's refined
Chern–Simons theory).

Conventions (details §G):

* Level `K`, refinement parameter `b = β+1`, `N = K+2b`, `q = e(1/N)`, `t = q^b`.
* `τ(K,b)` = the refined invariant divided by `S_{00}`; `τ_inv = κ^{-V}τ` with `V` the
  number of vertices of the star plumbing and `κ = e^{-2πic_b/8}`, `c_b = K(2b+1)/N`.
* Star-plumbing data of the five spheres (used as input):
  Σ(2,3,5): `e0=-2`, legs `[-2],[-2,-2],[-2,-2,-2,-2]`;
  Σ(2,3,7): `e0=-1`, legs `[-2],[-3],[-7]`;
  Σ(2,3,11): `e0=-2`, legs `[-2],[-2,-2],[-2,-2,-2,-2,-3]`;
  Σ(2,3,13): `e0=-1`, legs `[-2],[-3],[-7,-2]`;
  Σ(2,5,7): `e0=-1`, legs `[-2],[-5],[-4,-2]`.
* Flat connections: label `m`, `CS(α) = -m²/(4P)`, `P = p1p2p3`; the label sets are
  Σ(2,3,5): 1,7; Σ(2,3,7): 1,5,11; Σ(2,3,11): 1,5,7,13,19; Σ(2,3,13): 1,5,7,11,17,23;
  Σ(2,5,7): 1,3,9,11,13,23 (the classification, taken as input; the table of G.1 says
  which of them contribute).
* Fit model: `τ_inv(N) = Σ_α e^{2πiN CS(α)}N^{s_α}Σ_{k<nk}a_{α,k}N^{-k}` with
  `s_irr = 3/2+2β`, `s_triv = 0`, `nk = 4`, unweighted least squares.
* Numerical precision: complex128 (double); the fit residuals are stored, and the
  agreement with the printed statements is at the level stated per table (`fits.csv`).

## Files

### `invariants.csv`
The refined invariants themselves.

| field | meaning |
|---|---|
| `sphere` | `Sigma(p1,p2,p3)` |
| `beta` | β (string: `0`, `1/4`, `1/3`, `1/2`, `2/3`, `1`, `2`; `b = β+1`) |
| `K` | level, 300…599 |
| `N` | `K + 2b` |
| `tau_re`, `tau_im` | `τ_inv(N)` (double precision) |

Grid: the three spheres Σ(2,3,5), Σ(2,3,7), Σ(2,3,11) at β = 0, 1/4, 1/3, 1/2, 2/3, 1, 2,
and Σ(2,3,13), Σ(2,5,7) at β = 0, 1 (7500 rows).

### `fits.csv`
The amplitudes of the asymptotic expansion.

| field | meaning |
|---|---|
| `sphere`, `beta` | as above |
| `label` | `m`, with `0` for the trivial connection |
| `CS` | `-m²/(4P)` |
| `power` | `s_α` |
| `a_re`, `a_im`, `a_abs`, `a_arg` | the fitted leading amplitude `a_α` and its modulus/argument |
| `residual`, `residual_relative` | `‖Mc-z‖/‖z‖` and the pointwise relative version |

### `g1_amplitudes.csv`
Details **G.1** at `b=1`: which connections contribute.

| field | meaning |
|---|---|
| `sphere`, `label` | |
| `a_abs` | `|a_α|/|a_θ|` at `b=1` |
| `a_arg` | argument of `a_α/a_θ` |
| `present` | the component is found present (`a_abs > 1e-3`) |
| `printed_present` | what the table of G.1 prints |

The present/absent pattern agrees with G.1 for all five spheres, and `|a_θ| = 1` for all of
them. The *phase* of `a_θ` is a normalisation convention (a global factor per sphere leaves
the fit unchanged): the computed phases are ≈0 for Σ(2,3,5) (printed +1), ≈0 for Σ(2,3,7)
(printed −1) and ≈0 for Σ(2,3,11) (printed e^{-3πi/4}).

### `g2_magnitude.csv`
Details **G.2**, the magnitude law
`|a_α(b)/a_α(1)| = (2π)^{-2β}/Γ(2β+2)·|Y_α(1)|^β`.

| field | meaning |
|---|---|
| `sphere`, `beta`, `label` | |
| `ratio` | the fitted `|a_α(b)/a_α(1)|` |
| `law` | the right side, with `|Y_α(1)|` from the printed fibre over `t=1` |
| `rel_dev` | `|ratio/law - 1|` |

Fibres used: paper **(5.33)** for Σ(2,3,5) (`Y²+3Y+1`), paper **(5.32)** for Σ(2,3,7)
(`Y³-4Y²+3Y+1`), details **G.5** for Σ(2,3,13) and Σ(2,5,7). Worst `rel_dev`: 6.8e-6 for
β ≤ 1 (page: ≤1.5e-5 at β=1, ≤2e-5 at rational β); at β = 2 my window `K ≤ 599` is too
short and the deviation reaches 0.15 (page: 6.1e-4 with N up to 1000). Σ(2,3,11) has no
printed fibre, so it is absent from this table.

### `g3_phases.csv`
Details **G.3**, the phases.

| field | meaning |
|---|---|
| `sphere`, `beta`, `label` | |
| `theta` | `arg(a_α(b)/a_α(1))/(πβ)`, i.e. `[Y<0]+2k_α` modulo `2/β` |
| `Y_neg` | whether `Y_α(1)<0` |

For Σ(2,3,5) the measured `theta` is 1 for the label 1 and 3, −3, −1 (i.e. the same class
mod 2/β) for the label 7 at β = 1/4, 1/3, 1/2 — consistent with `k_α = 0` and `k_α = 1`, the
values printed in G.3, and with the magnitude law of G.2 (deviations ≤7e-6). At β = 2/3 the
label 7 gives `theta = 0`, a half-integer value of `k_α`, and at β = 1 `theta` is fixed only
modulo 2, which carries no information about `k_α`. So this dataset reproduces the part of
G.3 that β ≤ 1/2 determines and does **not** reproduce the printed `k_α mod 6` table.

### `g5_fibres.csv`
Details **G.5**: `Y_α(1) = 24π²a_α(2)/a_α(1)` read off the data at β = 1.

| field | meaning |
|---|---|
| `sphere`, `label` | |
| `Y_re`, `Y_im`, `Y_abs` | the fitted value |
| `root_re`, `root_im`, `root_abs` | the nearest root of the printed fibre over `t=1` |
| `dev` | `|Y - root|` |

All 12 present labels of Σ(2,3,5), Σ(2,3,7), Σ(2,3,13), Σ(2,5,7) reproduce a root to
≤1.1e-5 (relative).

## Regeneration

```
python3 code/asymptotics/build_asymptotics.py            # all files, about 110 s
python3 code/asymptotics/build_asymptotics.py --quick    # 40-level window, 1 s
python3 code/asymptotics/verify_asymptotics.py --quick   # 0.4 s
python3 code/asymptotics/verify_asymptotics.py --full    # 3 s
```

The builder caches the invariants in `cache_invariants.npz` (outside `data/`) so that the
tables can be rebuilt in a second without recomputing; a cold run is the 110 s above.

## Which page statements this supports

* details **§G.1**: present/absent components and `|a_θ|=1` — `g1_amplitudes.csv`.
* details **§G.2**: the magnitude law with one constant — `g2_magnitude.csv`.
* details **§G.5**: `Y_α(1) = 24π²a_α(2)/a_α(1)` against the fibre over `t=1` —
  `g5_fibres.csv`.
* the classical curves are those of the paper: **(5.32)** for Σ(2,3,7), **(5.33)** for
  Σ(2,3,5); the periods `W_α = -∫log y dt/t` of **(5.35)** (`eq:periods`) are *not* in this
  dataset (see "Gaps" below).
* details **§G.3** (the phase table `k_α`) is present as `g3_phases.csv` but not reproduced.

## Gaps and findings

* `τ_inv` is computed with double precision; the fit residual is ≈1e-8 at β=0 and larger at
  β=2. The page quotes 1.1e-9 over `N ∈ [300,1000]`; my window stops at `N=602`, which is
  the main reason my β=2 numbers are worse.
* Σ(2,3,11) has no printed fibre over `t=1` in the paper or on the page, so G.2 and G.5
  are only checked on the other four spheres.
* The periods (5.35) are not computed: they need the classical curve for all five spheres
  and the `t`-dependence of `y`, which the pages only give for Σ(2,3,5) and Σ(2,3,7).
