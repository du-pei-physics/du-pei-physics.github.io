# Roots of unity: `data/roots_of_unity/`

Numbers behind details **§E** (E.3: the ζ-regularised relation for circle bundles; E.4: the
split into refined Chern–Simons theory and wall terms; E.5: the second evaluation, the
"frozen" value).

Everything is at a root of unity `q = ζ = e(1/K)`, `e(x) = exp(2πix)`, and at
`t = q^β = ζ^β` (β an integer). Conventions:

* `Δ_b(w) = ∏_{j=0}^{b-1} (1 - q^j w)(1 - q^j/w)`, `b = β+1`;
  `[n] = (q^{n/2}-q^{-n/2})/(q^{1/2}-q^{-1/2})`.
* `CT_y f = ` constant term of the Laurent expansion of `f` at `y=0` (details E.3.1(b)).
* refined Chern–Simons data (details E.4.2), labels `λ = 0,…,k`, `k = K-2b`:
  `g_λ = ∏_{m<b}[λ+b+m]/[λ+b-m]`, `M_λ(t^ρ) = ∏_{m<b}[λ+b+m]/[b+m]`,
  `Ŝ_λ = ∏_{m<b}(q^{-(b+m)/2}-q^{(b+m)/2})·M_λ(t^ρ)`, `T̂_λ = e((λ+b)²/4K)`,
  `c_K = (-1)^{β+1}ζ^{-β(β+1)/2}`,
  `Z_AS(g,p) = Σ_λ g_λ^{g-1}T̂_λ^{-p}Ŝ_λ^{2-2g}`.
* For the graph sums of E.5.1 the full matrix is
  `Ŝ_{λμ} = S_{λμ}/√(g_λg_μ)` with `S_{λμ} = (i/√(2K))·pre·M_λ(t^ρ)·P_μ(t^{1/2}q^λ)`
  (`pre` the product above, `P_μ` the monic Rogers polynomial), and the vertex factor of the
  graph sum carries `T_λ = e(-1/8)T̂_λ`. This is the normalisation in which the theorem
  E.5.1 holds as printed; it is stated here because the page writes `Ŝ_{0λ}` for both
  `Ŝ_λ` (E.4.2) and the first row of the matrix.
* Sign/normalisation freedom: the *ratio* `M_ζ`/prediction is normalisation-free; the
  individual complex numbers are not.

## Files

### `ct_values.csv`
The Laurent constant terms of `h_g(y) = (2i sin πy)^{2-2g}` at `y=0` (details E.3.2).

| field | meaning |
|---|---|
| `g` | genus of the single vertex, 2…6 |
| `ct_exact` | exact value as `"p/q"` |
| `ct_numeric` | the same value from an independent numerical Laurent expansion (20 digits) |
| `ct_float` | the exact value as a float, for convenience |

Values: `CT_2 = -1/12`, `CT_3 = 11/720`, `CT_4 = -191/60480`, `CT_5 = 2497/3628800`
(the first four are printed in E.3.2).

### `e3_gauss_reciprocity.csv`
The identity of **E.3.2** for `f = (z-z^{-1})^{2-2g}`, i.e. for the circle bundle of degree
`-p` over `Σ_g`: `Σ_{n mod 2K} H(n)e(-pn²/4K) = √(2K/p)e^{-iπ/4}Σ_{j<p}e(Kj²/p)Σ_{b<p}e(2bj/p)F_b`,
with `F_b = Σ^{reg}_{ℓ≡b (p)} v_ℓ e(ℓ²/pK)`, `v_ℓ = ½P_g(|ℓ|)`,
`P_g(x) = binom(x+g-2, 2g-3)`, computed through the Hurwitz values
`L(-k,χ) = Σ_{r=1}^{T}χ(r)(-T^kB_{k+1}(r/T)/(k+1))` (E.3.1(a)).

| field | meaning |
|---|---|
| `g`, `p`, `K` | genus, degree, root of unity `ζ = e(1/K)` |
| `left_re`, `left_im` | the left side (`H(n) = CT_g` at `n ≡ 0 mod K`, `h_g(n/K)` otherwise), 20 digits |
| `right_re`, `right_im` | the right side (Gauss sum of the regularised blocks) |
| `rel_dev` | `|left-right|/max(|left|,|right|)` as computed |
| `omitted_re/im` | the value `CT_g(1+e(-pK/4))` of the two singular labels |
| `regular_only_re/im` | the left side with the two singular labels omitted |
| `dev_regular` | relative deviation of `regular_only` from `right - omitted` |

Grid: `g = 2,3,4`, `p = 1…7`, `K = 3…13` (231 rows). Precision: mpmath at 30 digits;
worst `rel_dev` 9.7e-24.

### `e4_dictionary.csv`
The dictionary of **E.4.2**, `Ŝ_λ²/g_λ = c·Δ_b(q^{λ+b})` with `c = (-1)^b q^{-b(b-1)/2}`,
checked as an identity of Laurent polynomials in `q^{1/2}`, and the product (Rogers) form
`M_λ(t^ρ) = q^{-λb/2}(q^{2b};q)_λ/(q^b;q)_λ` (the principal specialisation of the Rogers
polynomial, details E.4.2).

| field | meaning |
|---|---|
| `b` | refinement parameter `b = β+1`, 1…4 |
| `lam` | the label λ, 0…9 |
| `dictionary_exact` | the identity cancelled to zero exactly (sympy) |
| `rogers_exact` | the product form cancelled to zero exactly |

### `e4_refined_cs.csv`
The statement of **E.4.2** at `q = ζ`: the left side of E.3.2 for `f = f_β`, split into the
refined Chern–Simons term and the wall term.

| field | meaning |
|---|---|
| `beta`, `K`, `g`, `p` | parameters |
| `nonwall_re/im` | `Σ_{n∉walls} (-1)^{g-1}Δ_b(ζ^n)^{1-g}e(-pn²/4K)` |
| `rhs_re/im` | `2(-1)^{g-1}c_K^{g-1}Z_AS(g,p)` |
| `dev_split` | relative deviation of the two |
| `wall_re/im` | `Σ_{n∈walls} c_n(g)e(-pn²/4K)`, `c_n(g) = CT_y[(-1)^{g-1}Δ_b(ζ^ne(y))^{1-g}]` |
| `Wg_re/im` | the printed `W_g(p) = Σ_{n=-β}^{β}c_n(g)[e(-pn²/4K)+e(-p(n+K)²/4K)]` |
| `dev_wall` | relative deviation of the two |

Grid: `β = 1,2,3`, `K = 2β+2…2β+11`, `g = 0…3`, `p = 1…4` (480 rows). Precision: mpmath
at 40 digits; worst `dev_split` 8.4e-38, worst `dev_wall` 5.6e-35.

### `e4_wall_ratio.csv`
The size of the wall term relative to the refined Chern–Simons term at `β=1, g=2, p=1`
(details E.4, the paragraph after the proof of E.4.2).

| field | meaning |
|---|---|
| `K` | level |
| `K_mod_4` | `K mod 4` |
| `ratio_abs` | `|W_g(p)/(2(-1)^{g-1}c_K^{g-1}Z_AS(g,p))|` (12 digits) |

The values approach the limits printed on the page, 14.917 for odd K, 5.633 for K≡0 and
76.690 for K≡2 mod 4 (at K=481: 14.870, K=480: 5.636, K=482: 76.930; the correction is of order
K^{-1} and K^{-3/2}, and the two odd classes approach from opposite sides). The limits are not
computed here. The constant terms c_n(g) are checked against a contour integral ([E4-CT]).

### `e5_frozen.jsonl`
The frozen value **E.5.0/E.5.2** of a plumbing presentation, against the theorem **E.5.1**.
One JSON record per (tree, β, K).

| field | meaning |
|---|---|
| `tree` | human-readable name |
| `weights`, `edges`, `genera` | the tree: weights `a_v<0`, edges as index pairs, genera `g_v` |
| `beta`, `K`, `s`, `genus`, `det`, `X` | parameters, number of vertices, `Σg_v`, `det M`, `X = (d̃,M^{-1}d̃)` |
| `satisfies_H` | whether the presentation satisfies hypothesis (H) of E.5.1 |
| `M_re`, `M_im` | the frozen value `M_ζ`, label form E.5.2, 20 digits |
| `pred_re`, `pred_im` | the right side of E.5.1 |
| `ratio_re`, `ratio_im` | `M_ζ/prediction` |

Under (H) the ratio is 1 (worst deviation 2.9e-23, 54 records). Outside (H) it is not, and
the records reproduce the numbers quoted on the page: single vertex `[-1]` genus 1 at
β=1,K=9 gives `0.75+0.8938i`; the chain `[-2]`(g=1)`-[-1]-[-3]`(g=1) at β=1,K=7 gives
`-12.645-2.179i`; the star of Σ(2,3,7) with genus 1 on the legs `-2` and `-3` at β=1,K=9
gives `-19.498+24.247i`. Precision: mpmath at 25 digits.

## Regeneration

```
python3 code/roots_of_unity/build_roots_of_unity.py             # all files, about 55 s
python3 code/roots_of_unity/build_roots_of_unity.py --quick     # small subsets, 3 s
python3 code/roots_of_unity/verify_roots_of_unity.py --quick    # 2 s
python3 code/roots_of_unity/verify_roots_of_unity.py --full     # 75 s
```

(`--only e3`, `--only e4`, `--only e5` build one section; `--out DIR` redirects the output.)

## Which page statements this supports

* details **§E.3.2** (the Gauss reciprocity for ζ-regularised blocks, `f = (z-z^{-1})^{2-2g}`)
  and the constant terms printed there: `ct_values.csv`, `e3_gauss_reciprocity.csv`.
* details **§E.4.2** (the dictionary, the split, the wall term): `e4_dictionary.csv`,
  `e4_refined_cs.csv`; the size of the wall term: `e4_wall_ratio.csv`.
* details **§E.5.1** (the second evaluation, `M_ζ = 2√(2K)g_0κ^{s-1}e(-X/8)ζ^{(β+1)²X/4}
  (2Kg_0)^{-g}Z_AS` under (H)) and the counterexamples quoted after it: `e5_frozen.jsonl`.
* the series that these are limits of are those of the paper's equation **(4.6)**
  (`eq:genusint`); the radial limit statements they feed are Theorem **4** (`thm:radial`)
  and Proposition **5** (`prop:finite`). This dataset does *not* contain the radial limit
  itself: the two numbers printed in E.4 for the finite part of the radial expansion along
  `q = ζe^{-ε}` (`0.89683-0.54465i` against `1.12876-0.93489i` at K=7) are not reproduced
  here, because the regularisation used for the second one is not specified on the page.
