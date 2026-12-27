# The 1/n² correction to the canonical n-queens predictor

Dilan Steven Mejia

DOI: [10.5281/zenodo.25677209](https://doi.org/10.5281/zenodo.25677209)

This repository contains the paper, the Lean 4 formalization of its main theorem, and the programs that give its numerical
estimates.

| Folder | Contents |
|---|---|
| `en/paper/` | The paper: LaTeX sources, which compile with XeLaTeX, and the PDF |
| `lean/` | The Lean 4 project (Lean 4.19.0, Mathlib `c44e0c8`): sources, fingerprints, and a file that shows the statements and their axioms |
| `numerics/` | The programs and the finite values that give Table 4. They are estimates without error bounds, and no proof uses them |

## Verified results

| Result in the paper | Declaration | Hypotheses | File |
|---|---|---|---|
| Theorem 2.1: existence and uniqueness of the two coefficients | `Puente.final` | None | `lean/fuentes/Puente.lean`, with the statement in `Elemental.lean` |
| Theorem 2.1: c₁ = d₀ + τ̄₂ and c₂ = d₁ + τ̄₃, with the four constants as limits of finite sums | `ReinasSegundo.formulaSegundo` | None | `lean/fuentes/FormulaSegundo.lean`, with the statement in `EnunciadoSegundo.lean` |

Both proofs use only the axioms `propext`, `Classical.choice` and `Quot.sound`. Section 5.3 of the paper says what the
formalization covers and what it does not: the explicit formula of the first coefficient, the constants as integrals, and
the decimals of c₂ are outside it.

## License

The code in `lean/` and `numerics/` is distributed under the MIT License.
The exception is the folder `lean/fuentes/SoporteL2/`: its three modules come from Mathlib and keep the Apache License 2.0.
