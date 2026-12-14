# Census of negative-definite Seifert plumbings (details §D)

## What it is

The enumeration behind details §D and the summary page's census: every negative-definite star
plumbing with three or four exceptional fibres, `e0` in {-1,-2,-3}, orders `2 <= alpha_i <= 13`
and `|H_1| <= 200` (details D.1), its blocks `Zhat_a(q)` (paper eq. (1.1)) truncated, the groups
of manifolds whose multisets of blocks coincide (D.3), an all-order periodicity certificate for
each group (D.6.1), the labelled test (D.3.1) and the exact refined separation of the 25
three-fibre pairs at `t = 1/2` (D.4), with the level table of the 235 four-fibre pairs (D.5).

**The search range, exactly.** Fibres are unordered, `1 <= omega_i < alpha_i` and
`gcd(alpha_i, omega_i) = 1`; the star is negative definite iff `e = e0 + sum omega_i/alpha_i < 0`,
and then `|H_1| = |det M| = -e prod alpha_i`. `e0` runs over {-1,-2,-3}, three and four fibres,
`alpha_i <= 13`, `|H_1| <= 200`. This gives 41,729 manifolds: 13,527 with three fibres and
28,202 with four. Without the restriction on `e0` the same bounds give 42,872 (D.1).

## Files

### `seifert_manifolds.csv.gz` (41,729 rows + header; gzip, ~0.9 MB)

One row per manifold, ordered by (number of fibres, `e0`, sorted fibres). Columns:

| field | meaning |
|---|---|
| `id` | row number, 0-based; the identifier used in the group file |
| `e0` | integer Seifert invariant of the central fibre |
| `nfib` | 3 or 4 |
| `alpha1..4`, `omega1..4` | the normalised Seifert invariants `(alpha_i, omega_i)` of the exceptional fibres, sorted; the last pair is empty for three fibres |
| `e` | `e0 + sum omega_i/alpha_i` as `"p/q"` (exact, `e < 0`) |
| `H1` | `|H_1| = |e| prod alpha_i` |
| `H1_invariants` | invariant factors `> 1` of `H_1` as a JSON list, e.g. `[7,7]` |
| `weights` | plumbing weights `[a_0, a_1, ...]` as a JSON list, centre first |
| `edges` | plumbing edges `[[u,v],...]` as a JSON list |
| `manifold` | `[e0, [[alpha_1,omega_1],...]]` as compact JSON |

The plumbing is the star with centre 0 and one leg per fibre: the leg of `(alpha, omega)` is the
Hirzebruch–Jung chain with weights `-k_i <= -2` where `alpha/omega = k_1 - 1/(k_2 - ...)`.
`M` is the intersection matrix (negative definite), `C = -M` (positive definite), `H_1 = Z^s/MZ^s`.

### `coincidence_groups.jsonl` (92 lines, ~160 kB)

One JSON object per group of manifolds with identical multisets of blocks. Fields:

| field | meaning |
|---|---|
| `group` | 0-based index (groups are ordered by number of fibres, `e0`, fibres) |
| `nfib`, `H1`, `H1_invariants` | as in the table (common to all members of a group) |
| `members` | ids of the manifolds in the group |
| `manifolds` | their Seifert data |
| `pairs` | every pair `[i,j]` in the group (a group of size `n` contributes `n(n-1)/2` pairs) |
| `certificate` | see below |
| `affine_test` | one entry per pair: the labelled test of D.3.1 |
| `refined_separation` | the refined `t = 1/2` witness of D.4 (25 three-fibre pairs) and the level table of D.5 (235 four-fibre pairs) |

**`certificate`** (D.6.1). A term of the constant term of the block of a star is
`l = n e_0 + sum_i eps_i e_{l_i}` with `n == d mod 2`, `n != 0`, `eps_i = +-1` (`d` = number of
fibres), coefficient `w_d(n) prod_i(-eps_i)`, `w_3 = sgn(n)/2`, `w_4 = |n|/4`, and exponent
`pre + (l, C^{-1} l)/4` with `pre = -(3s + sum_v a_v)/4`. The label depends on `n` only modulo
`2P`, `P` the least positive integer with `P M^{-1} e_0` integral. Hence each term belongs to a
family `n = s m` (`s = +-1`, `m > 0`, `m = r mod 2P`) whose total contribution is determined by
the key `[d, r, A, L, K, factor]`:

    exponent = (A m^2 + 2 s L m + K) / (4 det),   coefficient factor * w_d(m)

(`A = det * C^{-1}_{00}`, `L = det * sum_i eps_i C^{-1}_{0 l_i}`, `K = 4 det * pre + det * sum_{ij} eps_i eps_j C^{-1}_{l_i l_j}`;
for `d = 3` the factor is `sgn(n) prod(-eps_i)`, for `d = 4` it is `prod(-eps_i)`). Two manifolds
whose multisets of these family data, over their labels, agree have identical blocks to all
orders. Fields: `det`, `period` (= `2P`), `pre`, `digest` (SHA-256 of the representative's
certificate), `member_digests` (one per member; equal to `digest`), `labels` (= `H_1`), and
`entries`: a run-length encoding `[[count, [[d, r, A, L, K, factor], ...]], ...]` of the sorted
multiset, over the labels, of the non-empty family multisets.

**`affine_test`**. Per pair: `affine` = `{group_isomorphic, affine_matches, maps_tested,
exhaustive}` from the complete search over affine bijections of the `H_1`-torsors (the image of
a base label any label with its block, the image of `a_0 + g_i` any label with its block, `g_i`
the generators of a direct decomposition of `H_1`) at the cut-off `x0 + 60`; `brute_force` = the
same comparison over *all* affine maps (all translations and all images of the generators, no
block filter), with `exhaustive` false when the search exceeds 200,000 maps. `affine_matches = 0`
for all 260 pairs.

Two searches implement the affine test and both are complete. Where the product of the candidate
sets is at most 3,000,000 the flat enumeration above is used and `maps_tested` counts every
candidate map. For the four pairs where that product is 7,770,174 (`|H_1| = 125`, the 12
non-empty-block labels leave 109 candidates for each of three generators) the recursion
`affine_dfs` is used instead: it fixes the images of the generators one at a time and drops a
partial map as soon as a label determined by the generators fixed so far has the wrong block.
Those records carry `search = "dfs"`, `nodes` (the partial maps visited: 256 and 1752) and
`maps_tested` = the number of complete maps that pass every block test. No candidate map is lost
(any map failing at depth `i` fails a condition that involves only the first `i+1` generators),
so `exhaustive = true` and `affine_matches = 0` are a proof at the cutoff for all 260 pairs.

**`refined_separation`, three-fibre pairs** (`kind = "blocks"`). `t = 1/2`, `bound = 23/5` (the
truncation of D.4: all terms with exponent `<= lowest + 23/5`, exact because the vertex and edge
factors have non-negative q-exponents), the SHA-256 digests of the two truncated refined multisets
`(gamma, delta, {k: coefficient})`, `lowest_exponent` (fmin of each manifold), `different` and the
first level at which the multisets differ, with a witness `{gamma, level, coefficient}` of a block
of the first manifold with no partner at that level. The common prefactor `q^{(2-gamma)/4}` of
eq. (3.1) is dropped (it is label-independent); `t`-powers are kept as exact rationals `gamma` and
the comparison separates the `2^{-j/N}` gradings.

**`refined_separation`, four-fibre pairs** (`kind = "level"`). Per pair, `t = 1/2` and
`bound` = the smallest truncation `X` in {23/5, 8, 12, 16, 24} at which the two refined multisets
differ, with `different = true`, `first_level` (the exponent of the first difference) where that
level is known, and `source = "earlier exact comparison"`. The 235 pairs distribute as 53 at
23/5, 29 more at 8, 55 more at 12, 38 more at 16 and the remaining 60 at 24 (cumulative 53, 82,
137, 175, 235), and the 60 last ones differ between orders 16.14 and 22.64 above the leading
term. These bounds and levels are not recomputed by this code: the lattice sum of a four-fibre
block runs over 13 to 26 coordinates and its truncation is out of reach of the enumeration of
`refined.py` (see "Findings and limits"). They are stored here as the level table of the exact
comparison recorded with the paper and checked for completeness and consistency by `[REFINED-4]`
in the verifier, which additionally recomputes the pairs short enough for the census code.

### `fourfib_refined.csv` (235 rows + header)

The input of the four-fibre level records: `id_a`, `id_b` (the pair, `id_a < id_b`), `t`,
`separates_at` (the smallest bound as above) and `first_level` (empty when the level is not part
of the recorded table). `make_census.py` copies these into `refined_separation`; `verify_census.py`
checks the two against each other and against the distribution 53 / 82 / 137 / 175 / 235.

## Conventions

* `q`, `t` are the variables of the paper; blocks are `Zhat_a(q)` of eq. (1.1) truncated at
  `x0 + 24` (`x0` = lowest exponent of the manifold), stored with integer exponents
  `X = 4 |H_1| x` and integer coefficients `C4 = 4 c`, so `q^x` with `x = X/(4|H_1|)`.
* Labels are the classes of `(2Z^s + d~)/2MZ^s` (Spin^c structures, a torsor over `H_1`); in the
  data they appear only through the counts and the certificate, which is a multiset over labels.
  Internally a label is identified with the key `k = N M^{-1} l mod 2N` of a lift `l` of its terms
  (`N` = l.c.m. of the denominators of `M^{-1}`); the map label -> key is injective, and the label
  differences `k - k'` over 2 run through `H_1`, which is how the labelled test addresses them.
* All arithmetic is exact (integers and rationals); there are no floating-point numbers in the
  files.

## How to regenerate

    python3 code/census/make_census.py --full      # about 30 minutes, standard library only
    python3 code/census/verify_census.py --full    # about 33 minutes
    python3 code/census/verify_census.py --quick   # about 1 minute (alpha_i <= 9, |H_1| <= 80)

`make_census.py` writes both files (option `--groups-only` rebuilds only the group file from the
table). Both modes read `fourfib_refined.csv` from the output folder (`--out`, by default this
folder); with it there, the regenerated `seifert_manifolds.csv.gz` and `coincidence_groups.jsonl`
are byte for byte the published files. `verify_census.py --quick` recomputes
everything inside the reduced range and compares with the table restricted to it; `--full` does
the same for all 41,729 rows.

## What supports which statement

| statement | content | how the data supports it |
|---|---|---|
| details D.1 | the range and the counts 41,729 = 13,527 + 28,202 (42,872 without the `e0` bound) | every row; `[ENUM]` in the verifier |
| details D.2 | the method: enumeration, blocks, all-order certificate, labelled test, refined comparison | the scripts implement exactly this chain |
| details D.3 | 260 pairs in 92 groups: 11 groups / 25 pairs / 27 manifolds with three fibres, 81 / 235 / 217 with four; no mixed group | the group file; `[COUNTS]` in the full verifier |
| details D.3.1 | labelled blocks separate every pair | `affine_test` for all 260 pairs: no affine bijection of the `H_1`-torsors matches the truncated blocks; `[AFFINE]` and `[AFFINE-DFS]`, with the brute-force cross-check on the small pairs |
| details D.4 | the refined blocks separate all 25 three-fibre pairs at `t = 1/2` | `refined_separation` for all 25 pairs; `[REFINED]` |
| details D.5 | the four-fibre pairs separate at `t = 1/2`, at bounds up to 24 | the level table in `refined_separation` (53 / 82 / 137 / 175 / 235) and `fourfib_refined.csv`; `[REFINED-4]`, which also recomputes the short pairs |
| details D.6, D.6.1 | the coincidence is exact, with a periodicity certificate | `certificate` for all 92 groups |
| details D.7 | the GKS label sum separates A and B at the first order (eq. (3.18), (3.19)) | only indirectly: the refined witness of the pair A, B (group 3) |
| summary page "The census" | the numbers 41,729, 260, 92, 11/25, 81/235 | the table and the group file |

Paper equations referred to: (1.1) the block, (1.2), (1.3) the refined integral, (3.1) the reduced
form, (1.5) the edge kernel, (3.18), (3.19) the label sums of A and B.

## Findings and limits

* **The labelled test separates every pair.** A label is addressed in key space: the label keys
  `N M^{-1} l` form the subgroup of `(Z/2N)^s` generated by `2 N M^{-1} e_j`, which is decomposed
  as a direct product of cyclic groups, and a label is given by its coordinates in that
  decomposition, so that the affine bijections of the `H_1`-torsors are the affine maps of these
  coordinates. With this addressing all 260 pairs have zero matching affine bijections, and for
  the pair `(-2; 7/1, 7/2, 7/5, 13/11)`, `(-2; 7/1, 7/3, 7/4, 13/11)` (`|H_1| = 49`) an independent
  brute force over all 117,649 affine maps of `(Z/7)^2` gives zero as well (a manifold against
  itself: 2). The addressing matters: reading the coordinates of a label off its key without the
  factor `M/N` identifies distinct labels (on this pair, eight labels with a non-zero block fall
  on six coordinates) and produces spurious matches.
* The truncation window 24 puts the manifolds with equal truncated block multisets into 269
  candidate buckets. Inside them, 431 manifolds share their all-order certificate with no other
  member of their bucket and are not grouped; the other 244 form the 92 groups. The certificate
  is a sufficient, not a necessary condition: a pair failing it is not certified here (nor shown
  to differ beyond the window).
* The brute-force cross-check (all affine maps, no block filter) is limited to the pairs whose
  full affine search has at most 200,000 maps: for the others it is too large (up to 2.4*10^8
  maps) and the labelled test rests on the block-pruned search alone, which is complete and
  independent of that cross-check.
* The four-fibre refined blocks (D.5) are not recomputed by this code. The terms of a block are
  the lattice points of a positive definite quadratic form in 13 to 26 variables up to a bound on
  the exponent; for three fibres (9 to 13 variables) the enumeration is fast, for four fibres the
  truncated sums of the relevant bounds are out of reach (a single manifold did not finish within
  minutes at the smallest bound). The level table of D.5 is therefore imported from the exact
  comparison recorded with the paper, and `[REFINED-4]` recomputes the refined blocks only for the
  pairs whose manifolds have at most 12 plumbing vertices, which is where the enumeration is still
  cheap: 14 of the 235 pairs at `t = 1/2` and `X = 23/5`, all separated (a four-fibre manifold with
  16 vertices did not finish in 25 s at `X = 1`, and in more than 10 min at `X = 23/5`).
