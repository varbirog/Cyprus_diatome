# Cyprus diatoms: ES figures

From the repository root:

```sh
Rscript code/00_install_packages.R
Rscript code/reproduce_es_figures.R
```

| Output | Location |
| --- | --- |
| Main Figures 4 and 5 | `results/figures/` |
| Supplementary ES Figures S1–S7 | `ES_coloured_fixedscale_figures/` |
| ES tables and model outputs | `results/` |

The runner uses the repository's published 9,999-permutation null summary. No `reference/` files are required. The three historical reference comparisons run only when the corresponding original CSV is present. The observed diversity check against the read and trait matrices still runs. This reproduces the ES figures, not the other figures in the manuscript.

`03_ES_trait_group_figures.R` and `04_ES_pressure_panels.R` build alternative ES panels. `02_null_model_9999.R` runs a separate R simulation of the null model; it does not recreate the original NumPy random draws.
