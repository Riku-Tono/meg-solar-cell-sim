# Data for Supplementary Figure 5 of Davis et al.

The three CSV files in this directory come from `Data/SI Figure 5` in the [authors' dataset](https://doi.org/10.17863/CAM.69060). They reproduce the inputs to panels a–c of [Supplementary Figure 5](https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9259/MediaObjects/41467_2015_BFncomms9259_MOESM1318_ESM.pdf) in [Davis et al.](https://doi.org/10.1038/ncomms9259). The files `BDTvsHydrazin.csv`, `ZnOvsTiO2.csv` and `SynthesisComparison.csv` retain their original contents and current signs. The analysis converts the sign so that power generation corresponds to positive current.

The dataset is licensed under [Creative Commons Attribution–ShareAlike 2.0 UK](https://creativecommons.org/licenses/by-sa/2.0/uk/).

## Duplicate series

The `light CdCl2` and `darkCdCl2` series in panel c match `light TiO2` and `dark TiO2` in panel b. All 41 voltage and current pairs match under illumination and all 41 match in the dark, although the caption assigns different band gaps and oxides to the two conditions. The analysis preserves the original data and excludes those duplicates as independent quantitative evidence for the effect of CdCl₂. The EDT/hydrazine series in panel a also matches the ZnO series in panel b. See the [point-by-point comparison results](../../../results/loss-interventions/davis_si5_duplicates.csv).
