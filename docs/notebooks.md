---
title: "Notebooks"
---

The notebooks in `notebooks/` are saved without output. The pages linked below were built
by the CI pipeline, which runs every notebook on a clean checkout of the repository and
publishes the result. To run them yourself, see [Setup](setup.md).

## Symbolic calculations (SageMath)

These notebooks contain the analytic results of the paper.

| Notebook | Content |
| --- | --- |
| [aiset_generic](../notebooks/aiset_generic.ipynb) | AISET for a generic static, spherically symmetric, horizonless spacetime |
| [aiset_at_core](../notebooks/aiset_at_core.ipynb) | AISET as $r \to 0$ for a regular stellar core |
| [aiset_at_inf](../notebooks/aiset_at_inf.ipynb) | AISET as $r \to \infty$ on Schwarzschild, consistency check with Numajiri et al. [@Numajiri:2024qgh] |
| [aiset_junction](../notebooks/aiset_junction.ipynb) | AISET at the stellar surface |
| [frobenius_analysis](../notebooks/frobenius_analysis.ipynb) | Frobenius analysis of the conformalon equation at the core |
| [auxiliary_ode](../notebooks/auxiliary_ode.ipynb) | Reformulation of the conformalon equation used by the numerics |
| [tolman_vii_regularity](../notebooks/tolman_vii_regularity.ipynb) | Regularity of the Tolman VII spacetime at the stellar surface |
| [tolman_vii_compactness_causality](../notebooks/tolman_vii_compactness_causality.ipynb) | Finite-pressure and causality bounds on the Tolman VII compactness |

Two of them generate the Julia code that the numerics use: `auxiliary_ode` writes
`src/solving_the_eom/regular_expression_eom.{jl,sage}` and `aiset_generic` writes
`src/calculate_aiset/regular_expressions_aiset.{jl,sage}`.

## Numerical calculations (Julia)

| Notebook | Content |
| --- | --- |
| [tolman_vii_sly4_comparison](../notebooks/tolman_vii_sly4_comparison.ipynb) | Tolman VII and SLy4 stellar sequences and the star at the causality limit: step 1 of [Reproducing the figures](reproducing_figures.md), one function at a time |
| [conformalon_eom_tolman_vii](../notebooks/conformalon_eom_tolman_vii.ipynb) | Conformalon solutions on the Tolman VII star, and backreaction estimates: interactive counterpart of step 3 |
| [conformalon_eom_bardeen](../notebooks/conformalon_eom_bardeen.ipynb) | Conformalon solutions on a Bardeen background, as a check against Numajiri et al. [@Numajiri:2024qgh]; not used in the paper |
