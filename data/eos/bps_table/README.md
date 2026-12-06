# BPS crust — Baym, Pethick & Sutherland (1971) table

Neutron-star crust equation of state, copied from the original BPS paper: <https://doi.org/10.1086/151216>. <br>
Above neutron drip, BPS take their values from Baym, Bethe & Pethick (BBP).

| File | Content |
| --- | --- |
| `bps_table.txt` | crust EOS table, 86 rows, whitespace-separated, `#` comment lines; ρ = 7.86 … 5.09×10¹⁴ g cm⁻³ |

| Column | Quantity | Unit |
| --- | --- | --- |
| 1 | mass density ρ | g cm⁻³ |
| 2 | pressure p | dyn cm⁻² |
| 3 | baryon number density n_b | cm⁻³ |
| 4 | proton number Z of nuclei | — |
| 5 | mass number A of nuclei | — |
| 6 | adiabatic index Γ | — |

`NaN` marks values not given in the source. The total energy density is ε = ρc².

| Section in the file | ρ [g cm⁻³] | Content |
| --- | --- | --- |
| Feynman–Metropolis–Teller | 7.86 … 1.15×10³ | ⁵⁶Fe at low density |
| EOS state of the art December 1971 | 1.04×10⁴ … 4.30×10¹¹ | outer crust (BPS), up to neutron drip |
| Baym–Bethe–Pethick, lower regime | 4.46×10¹¹ … 1.59×10¹⁴ | inner crust, nuclei in a neutron gas (BBP) |
| Baym–Bethe–Pethick, upper regime | 2.00×10¹⁴ … 5.09×10¹⁴ | nuclei dissolve, uniform matter (BBP) |

### References
* [@Baym:1971pw] ([doi](https://doi.org/10.1086/151216))
* [@Baym:1971ax] ([doi](https://doi.org/10.1016/0375-9474(71)90281-8))

Citation keys refer to
[literature.bib](../../../literature.bib).
