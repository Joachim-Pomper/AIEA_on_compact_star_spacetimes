---
title: "Setup"
---

Clone the repository. Run all commands below from its root.

## Julia

The scripts and the Julia notebooks need Julia 1.12. Install it, for example with
[juliaup](https://github.com/JuliaLang/juliaup):

```bash
juliaup add 1.12
```

Install the pinned packages of the environment in `.julia-env/`:

```bash
julia --project=.julia-env -e 'using Pkg; Pkg.instantiate()'
```

To run the Julia notebooks, register a Jupyter kernel that uses this environment:

```bash
julia --project=.julia-env -e 'using IJulia; installkernel("Julia (compact stars)", "--project=$(abspath(".julia-env"))"; specname="julia-compact-stars")'
```

## SageMath

The symbolic notebooks need SageMath (tested with 10.7) and the package
[RMMVGrav](https://github.com/Joachim-Pomper/RMMVGrav). Install SageMath, for example from
conda-forge:

```bash
conda create -n sage -c conda-forge sage=10.7
conda activate sage
```

Install RMMVGrav into Sage's Python:

```bash
pip install -r requirements-sage.txt
```

The conda environment provides Jupyter and registers the kernel *SageMath 10.7*. The Docker
image `sagemath/sagemath:10.7` works as well; there, install the requirements with
`sage -pip install -r requirements-sage.txt`.

## Running the scripts

Run each script from the repository root with the Julia environment:

```bash
julia --project=.julia-env scripts/tolman_vii_sly4_comparison.jl
```

The scripts depend on each other's output. [Reproducing the figures](reproducing_figures.md)
gives the order and the options.

## Running the notebooks

The notebooks are saved without output. Open them in Jupyter or VS Code and select the
kernel by notebook type:

- SageMath notebooks: *SageMath 10.7*;
- Julia notebooks: *Julia (compact stars)*, registered above.

The kernel names stored in the notebooks are those of the author's machine, so select the
kernel by hand.

The notebooks load files by relative paths (`../src/`, `utils/`, `../data/`), so the
working directory must be `notebooks/`. Jupyter and VS Code use the notebook's
directory by default.