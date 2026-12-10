---
title: "Reproducing the figures"
---

Four Julia scripts in `scripts/` produce all data and figures of the paper. Set up Julia as
described in [Setup](setup.md), then run the scripts from the repository root in the order
below. Step 2 reads the output of step 1, and step 4 reads the output of step 3.

```bash
# 1. SLy4 and Tolman VII stellar sequences, star at the causality limit
julia --project=.julia-env scripts/tolman_vii_sly4_comparison.jl

# 2. Conformalon coefficients as functions of the compactness (about 5 min)
julia --project=.julia-env scripts/plot_coefficients_vs_compactness.jl

# 3. Conformalon solutions on the Tolman VII star at the causality limit
julia --project=.julia-env scripts/solve_on_tolmanvii.jl

# 4. AISET of the solution regular at the core
julia --project=.julia-env scripts/plot_aiset.jl
```

## Figures

| Figure in the paper | Script | Output |
| --------- | ----- | ------ |
| Compactness–radius relations of Tolman VII and SLy4 | `tolman_vii_sly4_comparison.jl` | `outputs/figures/tolman_vii_sly4_comparison/tolman_vii_compactness_radius.pdf` |
| Metric functions of the stars at the causality limit | `tolman_vii_sly4_comparison.jl` | `outputs/figures/tolman_vii_sly4_comparison/tolman_vii_metric_profiles.pdf` |
| $\varphi_q$ against compactness | `plot_coefficients_vs_compactness.jl` | `outputs/figures/coefficients_vs_compactness/conformalon_phiq_vs_compactness.pdf` |
| $\varphi_1$ against compactness | `plot_coefficients_vs_compactness.jl` | `outputs/figures/coefficients_vs_compactness/conformalon_phi1_vs_compactness.pdf` |
| AISET of the solution regular at the core (energy density, trace, radial and tangential pressure) | `plot_aiset.jl` | `outputs/figures/aiset/regular_at_core_{energy_density,trace,radial_pressure,tangential_pressure}.pdf` |


## Parameters

The default parameters are those of the paper: the Tolman VII star with $\mu = 1$ at the
causality limit, and one conformally coupled scalar field ($\alpha = 3$). Steps 2 and 3
accept `--key=value` arguments; the header of each script lists the accepted keys. For
example, to solve on a different star:

```bash
julia --project=.julia-env scripts/solve_on_tolmanvii.jl --mass_solar=1.4 --radius_km=12.0
```

To evaluate the AISET for such a solution, pass the file written by step 3 to step 4:

```bash
julia --project=.julia-env scripts/plot_aiset.jl outputs/data/tolman_vii_solutions/<file>.h5
```

## Interactive versions

`tolman_vii_sly4_comparison.ipynb` goes through step 1 one function at a time, and
`conformalon_eom_tolman_vii.ipynb` is the interactive counterpart of step 3. See
[Notebooks](notebooks.md).
