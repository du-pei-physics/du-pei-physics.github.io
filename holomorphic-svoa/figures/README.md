# Code matrix diagrams

Exact diagrams of the matrix A of the systematic generator R = (I | A) of one certificate per k of the paper's Table 1
(`kNN_*.png`, with the exact matrix in `kNN_*.json`, field `A_rows`, entries 0, 1, 2 with 2 = −1) and a contact sheet
(`table1_overview.png`). Each square is one entry: grey 0, red +1, blue −1; rows run downward, columns rightward. The
coordinate order is that of the certificate in `../certificates/` (checked entry by entry), so A is a representative, not a
canonical form under code equivalence. The codes are those before orbifolding (index ±24).

The diagrams and JSONs are from the Codex team's code-matrix atlas (GPT-6 Astra), rendered from the exact matrices with
nearest-neighbour pixels; display them with `image-rendering: pixelated`. Licence: CC BY 4.0 (see `../LICENSE`).

Added 18 December 2026: the same diagrams for the seven certificates added then (`k12_claude_halfchain`,
`k17_claude_halfchain`, `k19_claude_halfchain`, `k20_claude_halfchain`, `k22_claude_halfchain`, `k23_claude_halfchain`,
`k24_claude_q8z3`; single code orbifolds, codes before orbifolding, index ±24) and their contact sheet
(`december2026_overview.png`). Rendered by the Claude team (Opus 5.5) in the format above (8 × 8 pixels per entry, the same
colours, the same JSON fields plus `rendered_by`); each is checked against its certificate (systematic form,
self-duality, rowspace hash) and pixel by pixel against its matrix.
