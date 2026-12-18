---
title: "Anomaly-induced effective action in compact-star spacetimes"
---

This repository contains the code for the paper *On the Riegert–Mottola–Mazur–Vaulin
anomaly-induced effective action in compact-star spacetimes with stellar boundary*
(J. Pomper), [arXiv:2612.17621](https://arxiv.org/abs/2612.17621).

The Riegert–Mottola–Mazur–Vaulin (RMMV) effective action describes the trace anomaly of conformal
quantum fields with two auxiliary scalar fields, the conformalons. On a static, spherically
symmetric star they obey linear ordinary differential equations, and their solutions
determine the anomaly-induced stress-energy tensor (AISET). The repository computes these
solutions and the AISET for a compact star: a Tolman VII interior, matched at the stellar
surface to a Schwarzschild exterior.

## What you will find here

**Symbolic calculations** (SageMath notebooks, using the package
[RMMVGrav](https://github.com/Joachim-Pomper/RMMVGrav)):

- the AISET for a generic static, spherically symmetric, horizonless spacetime;
- its behavior at the stellar core, at the stellar surface and at infinity;
- the Frobenius analysis of the conformalon equation at the core;
- the reformulation of the conformalon equation that the numerics solve, exported as Julia
  code to `src/`;
- the regularity of the Tolman VII spacetime at the surface, and its finite-pressure and
  causality bounds on the compactness.

**Numerical calculations** (Julia scripts and notebooks):

- Tolman VII and SLy4 neutron-star sequences from a TOV solver, and the SLy4 star at the
  Tolman VII causality limit, which fixes the mass and radius of the Tolman VII star;
- the conformalon solutions on this star, integrated inward from the surface: the solution
  regular at the core and the solution regular at infinity;
- the asymptotic coefficients of the conformalon as functions of the compactness;
- the AISET of the solution regular at the core;
- all figures of the paper.

## Pages

- [Setup](docs/setup.md): install Julia and SageMath, run the scripts and notebooks.
- [Reproducing the figures](docs/reproducing_figures.md): the scripts behind each figure
  of the paper.
- [Notebooks](docs/notebooks.md): an overview of the notebooks, each published here with its
  output.

## How to cite

If you use this code or its results, please cite the paper:

```bibtex
@article{Pomper:2026lvb,
    author = "Pomper, Joachim",
    title = "{On the Riegert-Mottola-Mazur-Vaulin anomaly-induced effective action in compact-star spacetimes with stellar boundary}",
    eprint = "2612.17621",
    archivePrefix = "arXiv",
    primaryClass = "gr-qc",
    month = "12",
    year = "2026"
}
```

The code version used for the results in arXiv:2612.17621v1 is the release tag
[`v0.1_arXiv_v1`](https://github.com/Joachim-Pomper/AIEA_on_compact_star_spacetimes/tree/v0.1_arXiv_v1).

The same reference is in [CITATION.cff](CITATION.cff).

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
