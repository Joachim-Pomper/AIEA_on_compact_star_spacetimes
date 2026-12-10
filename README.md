# Anomaly-induced effective action in compact-star spacetimes

Code accompanying the paper *On the Riegert–Mottola–Vaulin anomaly-induced effective
action in compact-star spacetimes with stellar boundary* (J. Pomper).

SageMath notebooks derive the anomaly-induced stress-energy tensor (AISET) and its behavior
at the core, at the stellar surface and at infinity. Julia scripts solve the conformalon
equations on a Tolman VII star and produce all figures of the paper.

**Documentation:** <https://joachim-pomper.github.io/anomaly_induced_effective_action_in_compact_star_spacetime_background/>
(setup, the script behind each figure, and all notebooks with their output).

## Quick start

Requires Julia 1.12. From the repository root:

```bash
julia --project=.julia-env -e 'using Pkg; Pkg.instantiate()'

julia --project=.julia-env scripts/tolman_vii_sly4_comparison.jl
julia --project=.julia-env scripts/plot_coefficients_vs_compactness.jl
julia --project=.julia-env scripts/solve_on_tolmanvii.jl
julia --project=.julia-env scripts/plot_aiset.jl
```

The scripts write data and figures to `outputs/`. The SageMath notebooks need SageMath and
[RMMVGrav](https://github.com/Joachim-Pomper/RMMVGrav), see the documentation.

## How to cite

If you use this code or its results, please cite the paper (in preparation):

```bibtex
@unpublished{Pomper:rmv_compact_stars,
    author = "Pomper, Joachim",
    title  = "{On the Riegert--Mottola--Vaulin anomaly-induced effective action in compact-star spacetimes with stellar boundary}",
    note   = "in preparation"
}
```

The same reference is in [CITATION.cff](CITATION.cff).

## License

Code: MIT, see [LICENSE](LICENSE). Documentation, notebook text and figures: CC BY 4.0, see
[LICENSE-CC-BY-4.0](LICENSE-CC-BY-4.0). Third-party files keep their own licenses: the EOS
tables in `data/eos/` (sources in [data/eos/README.md](data/eos/README.md)), the fonts in
`docs/style/fonts/` (SIL Open Font License 1.1) and `notebooks/.meta_scripts/ieee.csl`
(CC BY-SA 3.0).
