# data/series — refined and unrefined series of plumbed 3-manifolds

The two-variable series `Zhat_a(M_3;q,t)` of the paper *On Refined BPS Invariants of
3-Manifolds*, computed exactly from the definitions for the plumbings that the
details page displays, together with the unrefined series `Zhat_a(M_3;q)` of the
same manifolds when needed to state a chamber.

* code: `code/zhat.py` (the engine) and `code/series/make_series.py` (writes these files)
* verifier: `code/series/verify_series.py` (`--quick`, `--full`)
* everything below is exact: integers, `fractions.Fraction`, no floating point in
  the computation (floats occur only in the pruning bounds of the lattice
  enumeration, which are checked in exact integer arithmetic).

## Files

| file | size | content |
|---|---|---|
| `brieskorn.jsonl` | 5.2 kB | the five Brieskorn spheres of details §H.1, refined series through q^8 |
| `sigma237.jsonl` | 0.9 kB | Σ(2,3,7) through q^{25/2} |
| `chambers.jsonl` | 2.0 kB | the tree of paper (3.23): the refined series at t = 1 and its two chambers |
| `pair_labels.jsonl` | 1.2 kB | the pair A, B of (1.12)–(1.13): the sum of the 49 labelled series at t = 1 |
| `pair_spin_block.jsonl` | 0.9 kB | the pair A, B: the spin-structure block of A, i.e. equation (1.14), through q^{11/2} |

JSON Lines: one JSON object per line, no trailing commas.

## Schema

Every record has `name`, `manifold` and the series in the field `series_absolute`
(or `series` for the unrefined/t = 1 records, with the same layout).

### `manifold`

| field | meaning |
|---|---|
| `vertices` | the weights `a_v` of the plumbing, as strings, in the order used by `edges` |
| `edges` | the edges `[u, v]` of the tree (0-based indices into `vertices`) |
| `degrees` | `d_v = #{edges at v}` |
| `determinant` | `det M` of the linking matrix `M` (`M_vv = a_v`, `M_uv = 1` for an edge) |
| `H1_order` | `|H1(M_3;Z)| = |det M|`, the number of labels |
| `H1_invariant_factors` | the invariant factors `> 1` of `H1 = Z^s / M Z^s`, ascending |

The plumbing determines the Seifert invariants: a leg `(b_1,...,b_k)` read from the
centre outwards gives `alpha/omega = b_1 - 1/(b_2 - 1/(...))` with `b_i = -a_i`.

### series

```json
"series_absolute": {"delta": "1/2", "terms": [["0", "0", "1"], ["1", "0", "-1"], ...]}
```

`terms` is a list `[i, j, c]` meaning `c q^(delta + i) t^j`, exactly as in the
plan's convention; `i`, `j`, `c` are strings holding rationals (`"p/q"`, or `"p"`
when integral), and `delta` is a rational string. `i` is usually integral; it is
not when the series lives on a coarser q-grid (`pair_labels.jsonl`, where the
exponents lie in `(1/14)Z`). `t` is the second variable of the series (the paper's
`t`); the Macdonald parameter of the paper, written `𝗍 = qt`, does **not** appear
in these files.

Other fields: `gamma` (paper (3.3)), `prefactor_q` (`(2-gamma)/4`, the exponent of
the monomial `q^((2-gamma)/4)` in (3.1)/(3.5)), `label`, `truncation`,
`external_check`, `note`, `chamber`, `colour`.

**Absolute versus reduced.** `series_absolute` is `Zhat_a` itself, i.e. it
includes the prefactor `q^((2-gamma)/4)` of (3.1). `brieskorn.jsonl` also carries
`series_reduced` `= q^{-(2-gamma)/4} series_absolute`, which is the reduced series
`S_{M_3}` of (3.5) — this is what details §H.1 prints, and its to order term is 1.

**Normalisation and conventions.**

* `w_v = z_v^2`, `R(w) = (w/t;q)_inf/(qt w;q)_inf`, vertex factor
  `Phi(z)^{1-d} (z-1/z)^{2-d} = z^{d-2} (-1)^d (1-w) R(w)^{1-d}` (equation (1.4) of the paper).
* Edge kernel as in (1.5), expanded as
  `Kt(x,y) = (qt;q)_inf sum_n (qt)^n/(q;q)_n (x/t;q)_n (y/t;q)_n (q^{n+1}xy;q)_inf / ((qtx;q)_inf (qty;q)_inf)`.
* The constant term `∮_0` of (1.2) is the expansion at `z_v -> 0`, i.e. the
  w-degrees of the vertex and edge factors are non-negative; the theta function
  is (1.3). The equivalent sum over `m >= 0` is (3.1)–(3.2), used by default.
* Labels: `a` is a vector with `a_v ≡ d_v - 2 (mod 2)`, modulo `2M Z^s`; for an
  integral homology sphere it is unique and the default label is `a = dtilde`.
* `t = 1` means setting the second variable to 1 in `series_absolute`, which must
  reproduce the unrefined series (1.1) with the same chamber (checked).

## How to regenerate

```
python3 code/series/make_series.py        # about 2 minutes
```

and to check the files against a fresh computation from the definitions

```
python3 code/series/verify_series.py --quick   # 4.5 minutes (measured)
python3 code/series/verify_series.py --full    # about 5 minutes (measured)
```

The verifier prints PASS/FAIL per check, one line on what each check proves and
what it does not, and a `DISCREPANCY` line where the numbers printed in details
§H.1 disagree with the paper's closed forms (see the findings below).

## What the data support on the pages

| page statement | paper | data |
|---|---|---|
| details §H.1, the five Brieskorn spheres | (1.9), (3.1)–(3.5), Theorem 6, (5.19) | `brieskorn.jsonl` |
| details §H.2, "Σ(2,3,7): (1.9)" | (1.9) | `sigma237.jsonl` |
| details §H.2, "two chambers ... (3.23)" | (1.1), (3.23) | `chambers.jsonl` |
| details §H.2, "the pair A, B: (1.14), (3.18), (3.19)" | (1.13)–(1.14), (3.18), (3.19) | `pair_labels.jsonl` (the sums), `pair_spin_block.jsonl` (the block of A) |
| details §H.1, "at t = 1 each series reduces to the unrefined Zhat" | (1.1), (1.6) | all five records |

## Findings

1. **The table of details §H.1 is reproduced exactly.** All five rows (every
   printed coefficient of the reduced series `S` of (3.5), through `q^8`) are
   reproduced from the printed plumbings by `verify_series.py`, together with the
   two prose statements of §H.1: that the `t = 1` reduction is the unrefined
   series, and that the `t = 1` series of Σ(2,3,5) is `1-q-q^3-q^7+q^8+q^{14}+...`.
2. **The pair A, B: the sums and the block of A are reproduced, the block of B is not.**
   The two sums over the 49 labels both start with `q^{-17/14}` and differ first
   at `q^{-1/2}`, where their coefficients are `-(t^{-2/7}+1+t^{1/7})` for `A` and
   `-(t^{-2/7}+t^{-1/7}+t^{2/7})` for `B`, as the details page states; at `t = 1`
   the two sums coincide through the computed order. The spin-structure block of
   (1.14) is reproduced for `A`: it is the block with the label
   `a = -dtilde + 2c`, `c = (0,1,0,0,1,1,0,0,0,0,0,0)` in the labelling by the 49
   classes of `Z^s/MZ^s`, and it equals
   `-t^{-4/7}(1-t)(q^{5/2}+2(1-t)q^{7/2}+(2-t)^2q^{9/2}+2(1-t)(3-t)q^{11/2})`
   exactly (`pair_spin_block.jsonl`; checked in `verify_series.py`). Note that the
   class-`0` label `a = -dtilde` is **not** the spin block: its series is the
   trivial `q^{-17/14}(1+O(q))`. The block of `B` (`-t^{3/7}(1-t)(q^{9/2}-...)`)
   was **not** reproduced: the same `c` gives the empty block for `B`, and
   scanning all 49 labels at the required order costs about 40 minutes.
3. **Wilson lines.** The engine has the insertion of Theorem 3, but its normalisation has not
   been checked against (4.1) and (1.17); no Wilson-line series are published here.
4. **The engine error that `code/zhat.py` corrects.** The earlier draft used the
   *parent's* degree as the degree of the edge kernel at a vertex,
   `M_u(y) = [w^{W_u}](A_u prod_c M_c) K[W_u](y)`, which is right at `t = 1` (where
   the kernel is 1) but wrong for every multi-vertex tree: the kernel contributes
   w-powers at **both** of its ends, so the degree constraint is
   `deg A_v + sum of the kernel degrees at v = W_v`, i.e.
   `M_u(y) = sum_i y^i [w^{W_u}](A_u(w) prod_c M_c(w) Kt(w,y))`. With the old rule
   the refined series of Σ(2,3,7) came out as `1+(1-t)q^2+...` instead of
   `1-q-(1-t)q^2-...`.
