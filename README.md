# Anomaly-induced effective action in compact-star spacetimes

Code accompanying the paper *On the Riegert–Mottola–Vaulin anomaly-induced effective
action in compact-star spacetimes with stellar boundary* (J. Pomper).

The repository has two parts:

- **Symbolic calculations** (SageMath notebooks): the anomaly-induced stress-energy tensor
  (AISET), its behavior at the core, at infinity and at the stellar surface, the Frobenius
  analysis of the conformalon equation, and the Tolman VII bounds. They use the package
  [RMMVGrav](https://github.com/Joachim-Pomper/RMMVGrav).
- **Numerical calculations** (Julia scripts): the Tolman VII and SLy4 stellar backgrounds,
  the solution of the conformalon equations on the Tolman VII background, and all figures
  of the paper.

## Repository layout

| Path | Content |
| --- | --- |
| `scripts/` | Julia scripts that produce the data and figures of the paper |
| `src/` | Julia and Sage code used by the scripts and notebooks |
| `notebooks/` | SageMath and Julia notebooks: derivations and step-by-step versions of the scripts |
| `data/eos/` | Third-party EOS tables (SLy4, BPS crust), see [data/eos/README.md](data/eos/README.md) |
| `outputs/` | Generated data (`outputs/data/`) and figures (`outputs/figures/`) |
| `.julia-env/` | Julia environment (`Project.toml`, `Manifest.toml`) |
| `requirements-sage.txt` | Python packages for the Sage notebooks |
| `literature.bib` | References cited in the notebooks and data READMEs |

## Setup

### Julia (scripts and Julia notebooks)

Requires Julia 1.12. From the repository root, install the pinned packages:

```bash
julia --project=.julia-env -e 'using Pkg; Pkg.instantiate()'
```

To run the Julia notebooks, register a Jupyter kernel that uses this environment:

```bash
julia --project=.julia-env -e 'using IJulia; installkernel("Julia (compact stars)", "--project=$(abspath(".julia-env"))")'
```

### SageMath (symbolic notebooks)

Requires SageMath (tested with 10.7). Install RMMVGrav into Sage's Python, e.g. for a conda
environment `sage`:

```bash
conda activate sage
pip install -r requirements-sage.txt
```

Open the notebooks with the SageMath Jupyter kernel.

## Reproducing the figures

Run the scripts from the repository root, in this order. Each step reads the output of the
previous one.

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

| Figure in the paper | Script | Output |
| --- | --- | --- |
| Compactness–radius relations of Tolman VII and SLy4 | `tolman_vii_sly4_comparison.jl` | `outputs/figures/tolman_vii_sly4_comparison/tolman_vii_compactness_radius.pdf` |
| Metric functions of the stars at the causality limit | `tolman_vii_sly4_comparison.jl` | `outputs/figures/tolman_vii_sly4_comparison/tolman_vii_metric_profiles.pdf` |
| $\varphi_q$ against compactness | `plot_coefficients_vs_compactness.jl` | `outputs/figures/coefficients_vs_compactness/conformalon_phiq_vs_compactness.pdf` |
| $\varphi_1$ against compactness | `plot_coefficients_vs_compactness.jl` | `outputs/figures/coefficients_vs_compactness/conformalon_phi1_vs_compactness.pdf` |
| AISET of the solution regular at the core (energy density, trace, radial and tangential pressure) | `plot_aiset.jl` | `outputs/figures/aiset/regular_at_core_{energy_density,trace,radial_pressure,tangential_pressure}.pdf` |

Every figure is also written as `.png`. Step 1 writes some figures that are not in the paper
(EOS, mass–radius, energy and pressure profiles).

In the figures of step 2, the lines are the analytic prediction of $\varphi_1$ and
$\varphi_q$, and the markers are numerical solutions: the script runs
`solve_on_tolmanvii.jl` for each of the 25 marked stars, on the Tolman VII and on the
constant density background, and writes these solutions to
`outputs/data/tolman_vii_solutions/compactness_sequence/`.

Data files:

- Step 1 writes `outputs/data/tolman_vii_compactness_radius_relation.h5`: both stellar
  sequences, and the mass, radius and compactness of the SLy4 star at the causality limit
  (`metadata` attributes).
- Step 3 writes `outputs/data/tolman_vii_solutions/tolmanvii_conformalon_solutions_<parameters>.h5`
  and a log file in `logs/` next to it. It also saves the figures of
  `notebooks/conformalon_eom_tolman_vii.ipynb` to
  `outputs/figures/tolman_vii_solutions/<file name>/`; pass `--save_figures=false` to skip
  them.

Default parameters: Tolman VII with $\mu = 1$ and one conformally coupled scalar field
($\alpha = 3$). Steps 2 and 3 accept `--key=value` arguments; the accepted keys are listed in
the header of each script. To use different parameters in step 4, pass the file written by
step 3:

```bash
julia --project=.julia-env scripts/plot_aiset.jl outputs/data/tolman_vii_solutions/<file>.h5
```

## Numbers quoted in the text

| Result | Where |
| --- | --- |
| Causality and finite-pressure bounds on the Tolman VII compactness ($C = 0.269$) | `notebooks/tolman_vii_compactness_causality.ipynb` |
| Mass and radius of the SLy4 star at the causality limit | step 1, logged and stored in the HDF5 metadata |
| Backreaction estimates at the core and at large radii | `notebooks/conformalon_eom_tolman_vii.ipynb`, sections *Stress-energy tensor at the core and EFT breakdown scale* and *Estimate the cutoff radius of the EFT* |

## Symbolic calculations

The SageMath notebooks in `notebooks/` contain the analytic results:

| Notebook | Content |
| --- | --- |
| `aiset_generic.ipynb` | AISET for a generic static, spherically symmetric, horizonless spacetime |
| `aiset_at_core.ipynb` | AISET as $r \to 0$ for a regular stellar core |
| `aiset_at_inf.ipynb` | AISET as $r \to \infty$ on Schwarzschild, consistency check with Numajiri et al. |
| `aiset_junction.ipynb` | AISET at the stellar surface |
| `frobenius_analysis.ipynb` | Frobenius analysis of the conformalon equation at the core |
| `auxiliary_ode.ipynb` | Reformulation of the conformalon equation used by the numerics |
| `tolman_vii_regularity.ipynb` | Regularity of the Tolman VII spacetime at the stellar surface |
| `tolman_vii_compactness_causality.ipynb` | Finite-pressure and causality bounds of Tolman VII |

Two notebooks generate code used by the Julia scripts. The generated files are part of the
repository, so rerun these notebooks only to regenerate them:

- `auxiliary_ode.ipynb` writes `src/solving_the_eom/regular_expression_eom.{jl,sage}`.
- `aiset_generic.ipynb` writes `src/calculate_aiset/regular_expressions_aiset.{jl,sage}`.

## Further notebooks

- `tolman_vii_sly4_comparison.ipynb` goes through step 1 interactively.
- `conformalon_eom_tolman_vii.ipynb` goes through step 3 interactively.
- `conformalon_eom_bardeen.ipynb` solves the conformalon equations on a Bardeen background,
  as a check against Numajiri et al.; it is not used in the paper.

## License

- **Code**: MIT License, see [LICENSE](LICENSE). This covers `src/`, `scripts/`,
  `notebooks/utils/`, the code cells of the notebooks and the files that build the website.
- **Documentation**, and the text and figures of the notebooks: Creative Commons Attribution
  4.0 International (CC BY 4.0), as the paper, see [LICENSE-CC-BY-4.0](LICENSE-CC-BY-4.0).

Third-party files keep their own licenses:

- `data/eos/`: EOS tables from CompOSE and from Baym, Pethick & Sutherland (1971), see
  [data/eos/README.md](data/eos/README.md) for the sources.
- `docs/style/fonts/`: Computer Modern Unicode fonts, SIL Open Font License 1.1, see
  [OFL.txt](docs/style/fonts/OFL.txt).
- `notebooks/.meta_scripts/ieee.csl`: IEEE style of the Citation Style Language project,
  CC BY-SA 3.0.
