# Equation-of-state tables

Third-party EOS tables used as input, stored as obtained. References are collected
in [literature.bib](../../literature.bib).

| Folder | Content | Reader |
| --- | --- | --- |
| [SLy4_CompOSE/](SLy4_CompOSE/) | RG(SLY4) cold, β-equilibrated neutron-star matter, CompOSE format [@Gulminelli:2015csa] ([doi](https://doi.org/10.1103/PhysRevC.92.055803)) | [code_base/compose_import.jl](../../code_base/compose_import.jl) |
| [bps_table/](bps_table/) | Baym–Pethick–Sutherland crust table [@Baym:1971pw] ([doi](https://doi.org/10.1086/151216)) | plain whitespace table, `#` comments |
