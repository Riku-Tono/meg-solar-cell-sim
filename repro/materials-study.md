# When does MEG improve power output in PbSe quantum dots and nanorods?

We recalculated short-circuit current by integrating the published spectra under ASTM AM1.5G illumination. In the central scenario, extra current from multiple exciton generation (MEG) offsets up to a **3.50%** loss in the product of open-circuit voltage and fill factor ($V_{\rm oc}FF$) for the 0.72 eV quantum dots studied by Semonin et al. The corresponding limit for the 0.80 eV nanorods studied by Davis et al. is **7.28%**. Integrating only the authors' data for Davis Supplementary Figure S12 gives a range of **5.49–11.15%** for the 0.80 eV device. Neither study measured maximum power in a same-gap control that suppressed MEG alone while preserving absorption, single-pair transport and junction properties. The limits below therefore specify conditions for a net power gain. [Semonin et al., Figures 1–3](https://bdt.semi.ac.cn/download/0.95155851241439.pdf) · [Davis et al., Table 1 and Figures 3–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Davis supplementary information, Table S2](https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9259/MediaObjects/41467_2015_BFncomms9259_MOESM1318_ESM.pdf)

## 1. Inputs from the original studies

**Measured** values are reported measurements or measurement series released by the authors. **Digitized** values come from coordinates read off plotted curves. **Estimates** come from optical models, fits or calculations based on measurements. **Assumptions** specify the conditions for this comparison. NR denotes a nanorod and QD a quantum dot. EQE and IQE denote external and internal quantum efficiency, respectively.

### Semonin et al. (2011)

| Reported $E_g$ (eV) | Peak EQE | Peak IQE (estimate in text) | Absorptance $A$ near 2.75 eV (digitized model) | $J_{\rm sc}$ (mA/cm²) | $V_{\rm oc}$ (V) | FF | PCE |
|---|---:|---:|---:|---:|---:|---:|---:|
| QD 0.72 | 106 ± 3% (measured, Figure 2E) | 130% | 77% | ≈30.6 | ≈0.164 | ≈40% | ≈2.0% from the J–V curve in Figure 1B, corrected peak ≈2.2% in the inset |
| QD 0.83 | ≈91% (digitized, Figure 2C) | 108% | 74% | — | — | — | — |
| QD 0.98 | ≈78% (digitized, Figure 2A) | 98% | 76% | ≈32.7 | ≈0.317 | ≈49% | ≈5.0% from the J–V curve in Figure 1A, best spectral-mismatch-corrected value of 4.5% in the text |

We digitized the electrical characteristics of cells treated with EDT and hydrazine from Figure 1 at 100 mW/cm². We calculated FF and uncorrected power conversion efficiency (PCE) at the maximum power point of each curve. The paper does not establish whether the electrical data in Figure 1 and the spectra in Figure 2 correspond to the same cell and measurement date. We could not obtain electrical characteristics for the 0.83 eV device from the text or figures. For context, Figure 12 of a related patent by the same researchers gives a peak $V_{\rm oc}$ of about 0.16 V for a treatment group near 0.827 eV (digitized).

The 0.98 eV IQE curve in Figure 2B peaks near 94% by digitization, compared with 98% in the text. The calculation uses EQE and absorptance from Figure 2A. Following the paper, we define absorptance as $A_{\rm PbSe}+A_{\rm ZnO}$. For example, at a photon energy of 3.445 eV in the 0.72 eV device, $A$ is about 81% and measured reflectance is about 10%. [Semonin et al., Figures 1 and 2, pp. 1530–1532](https://bdt.semi.ac.cn/download/0.95155851241439.pdf) · [Related patent, Figure 12](https://patents.google.com/patent/US8685781B2/en)

In the near-UV measurements of Figure 3A, another best-performing device had an EQE of 107.5 ± 0.6% without an antireflection coating and 114 ± 1% with an MgF₂ coating. Nearby samples had band gaps of 0.71–0.73 eV. For integration we used the curves in Figure 2, which cover the full measurement range.

For the 0.72 eV device, the paper places the visible onset of MEG near 2.0 eV (about $2.8E_g$). A fit to normalized IQE gives $(2.61\pm0.03)E_g$ (about 1.88 eV). The accompanying $\eta_{\rm MEG}=0.62\pm0.10$ is a coefficient of that model. We assumed the same normalized threshold for the 0.83 and 0.98 eV groups in the sensitivity analysis. We located the original landing page for the supplementary materials but could not retrieve the PDF or check Table S1. The current estimate based on Figure S7 appears on p. 1533 of the main paper. [Semonin et al., Figure 3, Equation 2 and p. 1533](https://bdt.semi.ac.cn/download/0.95155851241439.pdf) · [Archived supplementary materials page](https://web.archive.org/web/20120206003911/http://www.sciencemag.org/content/334/6062/1530/suppl/DC1)

### Davis et al. (2015)

| Reported $E_g$ (eV) | Peak EQE (measured) | Peak IQE ($1-R$ correction / optical model) | PbSe absorptance $A$ at 450 nm (model) | $J_{\rm sc}$ (mA/cm²) | $V_{\rm oc}$ (V) | FF | PCE |
|---|---:|---:|---:|---:|---:|---:|---:|
| NR 0.80 | 122 ± 3% | 164% / 177% | 88.4% | 23.5 | 0.08 | 28% | 0.54% |
| NR 0.95 | 113 ± 4% | 158% / 174% | 87.4% | 22.6 | 0.19 | 37% | 1.61% |
| NR 1.05 | 109 ± 3% | 142% / 144% | 86.4% | 21.0 | 0.29 | 41% | 2.52% |

Table 1 of the paper gives measured electrical characteristics for the best-performing cell in each group. The EQE spectra in Figure 3 describe groups of cells (5 each at 0.80 and 0.95 eV, 6 at 1.05 eV). Peak IQEs are the maxima of the authors' data series for Figure 4. The reflectance correction uses measured $R$, and the optical correction uses PbSe absorptance from a transfer-matrix model.

IQE falls after the first exciton peak at long wavelengths, making the threshold ambiguous. The authors give an upper bound of about $2.9E_g$, where IQE exceeds 100% in all groups. A baseline IQE of 75–80% places the threshold below $2.5E_g$. Attributing the entire rise in IQE to MEG places it near $2E_g$. [Davis et al., Table 1 and Figures 3–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Davis supplementary information, Figures S4 and S9 and Table S1](https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9259/MediaObjects/41467_2015_BFncomms9259_MOESM1318_ESM.pdf) · [Authors' data](https://doi.org/10.17863/CAM.69060)

## 2. AM1.5G currents and break-even maps

From spectral irradiance $S_\lambda$ we calculated the photon flux $\Phi_\lambda=S_\lambda\lambda/(hc)$ and integrated $J_{\rm total}=q\int\Phi_\lambda\thinspace \mathrm{EQE}(\lambda)\thinspace d\lambda$. The short-circuit current without MEG is $J_{\rm ref}=J_{\rm total}-\Delta J$. At and above the threshold we assumed a short-circuit first-pair collection probability $b$ and integrated the excess $\Delta\mathrm{EQE}=\max(\mathrm{EQE}-Ab,0)$. We limited additional collection to $\max(\lfloor E/E_g\rfloor-1,0)$ pairs. Below the threshold, all measured EQE contributes to the non-MEG reference. [ASTM G173-03 Global Tilt, NLR](https://www.nlr.gov/grid/solar-resource/spectra-am1.5)

| Device | $J_{\rm total}$ (mA/cm², integrated EQE) | $\Delta J$ (mA/cm², central [range]) | Current gain $g$ over the non-MEG reference (central) | Break-even loss in $V_{\rm oc}FF$ (central [range]) |
|---|---:|---:|---:|---:|
| QD 0.72 | 25.75 | 0.90 [0.50–1.56] | 3.62% | 3.50% [1.95–6.04%] |
| QD 0.83 | 20.93 | 0.37 [0.17–0.76] | 1.81% | 1.78% [0.79–3.63%] |
| QD 0.98 | 22.18 | 0.09 [0.01–0.30] | 0.43% | 0.43% [0.04–1.37%] |
| NR 0.80 | 24.60 | 1.79 [1.14–3.31] | 7.85% | 7.28% [4.63–13.47%] |
| NR 0.95 | 21.34 | 1.11 [0.70–1.96] | 5.49% | 5.20% [3.28–9.20%] |
| NR 1.05 | 20.76 | 0.66 [0.29–1.29] | 3.26% | 3.16% [1.41–6.22%] |

For QDs, the sensitivity range spans combinations of $b=0.80,0.85,0.90$ and $r=E_{\rm th}/E_g=2.58,2.61,2.80$. For NRs, it spans $b=0.80,0.90,1.00$ and $r=2.00,2.50,2.90$. The central settings are $(b,r)=(0.85,2.61),(0.90,2.50)$ for QDs and NRs, respectively. For NRs we also included the published absorptance series for film thickness variations of ±10 nm. At wavelengths shorter than the transfer-matrix data cover, we used measured $1-R$ for the NRs. The original paper also evaluates IQE with this denominator as a lower bound. The endpoints describe the range of scenarios and carry no statistical confidence level.

We set EQE to zero outside the measured near-UV and infrared limits. For NR 0.80, a linear decline in EQE from 1500 nm to zero at the optical gap wavelength of 1550 nm would increase the conventional current by 0.29 mA/cm² and shift the central break-even loss from 7.28% to 7.19%. [All scenarios](results/materials/scenarios.csv) · [Measurement ranges and sensitivity](results/materials/summary.csv)

If at most one first pair can be collected per incident photon, measured EQE alone gives a conservative lower bound on additional current of $q\int\Phi_\lambda\max(\mathrm{EQE}-1,0)\thinspace d\lambda$. This bound is about 0.009 mA/cm² for QD 0.72 in Figure 2 and about 0.437, 0.152 and 0.043 mA/cm² for NR 0.80, 0.95 and 1.05, respectively. For QD 0.83 and 0.98 the EQE-only lower bound is zero. [Integration results](results/materials/summary.csv)

**Comparison with the authors' estimates.** For the 0.72 eV Semonin device, we used a baseline IQE of 85%. Including absorptance in the integral gives 0.90 mA/cm², or 3.50% of total current, compared with about 1 mA/cm² and 4% in the paper. Davis et al. use the non-MEG current as the denominator for current gain. Direct integration of the contribution spectra in Supplementary Figure S12 gives the following ranges for non-MEG IQEs of 100% and 80%, consistent with the rounded values in Table S2. The current integrated from Figure S12, the best cell in Table 1 and the corresponding group mean in Table S1 are distinct quantities. For the 0.80 eV device they are 24.60, 23.5 and 22.6 mA/cm², respectively. [Semonin et al., p. 1533](https://bdt.semi.ac.cn/download/0.95155851241439.pdf) · [Davis supplementary information, Figure S12 and Tables S1–S2](https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9259/MediaObjects/41467_2015_BFncomms9259_MOESM1318_ESM.pdf) · [Davis data](https://doi.org/10.17863/CAM.69060)

| Davis spectra | $\Delta J$ (mA/cm²) | Current gain over non-MEG reference | Break-even loss in $V_{\rm oc}FF$ |
|---|---:|---:|---:|
| NR 0.80 | 1.35–2.74 | 5.81–12.55% | 5.49–11.15% |
| NR 0.95 | 0.91–1.97 | 4.47–10.17% | 4.28–9.24% |
| NR 1.05 | 0.34–1.00 | 1.68–5.07% | 1.65–4.82% |

Define $g=\Delta J/J_{\rm ref}$ and $`\delta=1-(V_{\rm oc}FF)_{\rm MEG}/(V_{\rm oc}FF)_{\rm ref}`$. Maximum power changes by a fraction $(1+g)(1-\delta)-1$. The break-even loss is $\delta_{\ast}=g/(1+g)=\Delta J/J_{\rm total}$. Smaller losses yield a net power gain.

For the same 0.72 eV gap, the EDT-only treatment in Semonin Figure 1 gives about 12.1 mA/cm², 0.037 V, 25% FF and 0.12% PCE (digitized and calculated). Adding hydrazine changes $V_{\rm oc}FF$ from about 9.5 to 65 mV. The treatment also changes the contacts, resistance and collection, and EDT alone only partially suppresses MEG. The comparisons of ligands, oxides and other factors in Davis Supplementary Figure S5 also change multiple properties. The tables above estimate $\delta_{\ast}$. To explore the unknown device loss $\delta$, we assumed values of 1, 2.5, 5 and 10%. [Semonin et al., Figure 1 and p. 1531](https://bdt.semi.ac.cn/download/0.95155851241439.pdf) · [Davis supplementary information, Figure S5](https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9259/MediaObjects/41467_2015_BFncomms9259_MOESM1318_ESM.pdf) · [Results by assumed loss](results/materials/targets.csv)

![MEG break-even maps for each band gap](results/materials/material_threshold_vs_loss.png)

The blue line shows the break-even boundary recalculated at each band gap for the original model with complete absorption and first-pair collection. The assumed loss in $V_{\rm oc}FF$ increases upward. MEG improves power below the boundary. Orange dots mark the central scenarios from integration of the device spectra. Each rectangle spans the separate sensitivity ranges for threshold and tolerable loss. Some combinations inside the rectangle may be unattainable. The orange curves use a ramp calibrated to the central integrated current and vary only the threshold, holding absorption and first-pair current fixed. [Values by threshold](results/materials/boundaries.csv)

## 3. Identifying generation and collection probabilities

For $2E_g\le E\lt 3E_g$, assume that MEG leaves first-pair collection unchanged. The short-circuit spectrum then gives $\mathrm{IQE}=c_1+p_2c_2$, where $p_2$ is the probability of generating a second pair and $c_2$ is its collection probability conditional on generation. Below the threshold we can estimate first-pair collection from IQE. Above it, extrapolating $c_1$ determines the product $x=p_2c_2$. The individual parameters satisfy $x\le p_2,c_2\le1$ and lie on the hyperbola $c_2=x/p_2$ for positive $p_2$. At $E\ge3E_g$ the measured excess is the mean number of additional collected pairs $\sum_{k\ge2}\Pr(N\ge k)c_k$. For example, for QD 0.72 at 3.445 eV, an IQE of about 1.30 and first-pair collection of 0.85 imply an excess of about 0.45 pairs per absorbed photon. This photon energy exceeds $4E_g$. [Semonin et al., Figures 2–3](https://bdt.semi.ac.cn/download/0.95155851241439.pdf) · [Davis et al., Figures 4–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/)

The solution spectroscopy in Semonin Figure 3C and Davis Figures 5 and S11 constrains the generation yields of the separate samples measured in solution. For example, the corrected Cunningham solution yield in the Davis dataset is about 1.09 pairs per absorbed photon near $2.5E_g$. If two pairs are the maximum, the second-pair generation probability in that solution is about 9%. No measurement provides $p_2$ for the same film used in the device. Estimating collection by taking a ratio of thin-film and solution yields would conflate the sample geometries.

As an example of an independent measurement, Gao et al. excited a different 0.69 eV QD film at 3.1 eV and used the initial transient current to estimate a generation yield of about 1.48 pairs per absorbed photon in the EDT and hydrazine film. We did not use this value to calibrate the completed cells studied here. [Davis supplementary information, Figure S11](https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9259/MediaObjects/41467_2015_BFncomms9259_MOESM1318_ESM.pdf) · [Cunningham et al. correction](https://doi.org/10.1021/nl401525k) · [Gao et al., Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4569798/)

![Generation and collection probabilities consistent with the inferred product](results/materials/material_generation_vs_collection.png)

The orange curves show equivalent two-pair model parameters whose product equals $x_{\rm eq}=\Delta J/(q\int_{E\ge E_{\rm th}} A\Phi_\lambda d\lambda)$. Orange bands show the sensitivity range. Dashed lines give the loss in $V_{\rm oc}FF$ that each product can offset at the central threshold and absorption settings. The equivalent product includes contributions from higher multiplicities, so the horizontal axis need not give a local generation probability. If at most two pairs are generated, $x_{\rm eq}$ equals the product of the mean $p_2$ weighted by absorbed photon flux and the mean conditional $c_2$ weighted by that flux times $p_2$. [Equivalent products and ranges](results/materials/summary.csv)

## 4. Constant and energy-dependent probabilities

The original model sets $p_2=0.70$ and $c_2=0.50$ at and above the threshold, with complete above-gap absorption and first-pair collection. Even with device-specific absorptance, this constant product of 35% gives more current than the central spectral estimate for all six samples.

To isolate the effect of spectral shape at matched absorption, we calculated the excess collection $x_a$ weighted by absorbed photon flux over 3.2–3.4 eV. One model holds the excess constant at $x_a$ above the threshold. A second model uses a linear ramp from zero at the threshold to $x_a$ at 3.30 eV, capped at one extra pair. The last column gives the solar-weighted excess from measured spectra.

| Device | Constant 35%, full absorption | Constant 35%, device absorption | Constant, near-UV fit | Ramp, same near-UV fit | Spectral input, central |
|---|---:|---:|---:|---:|---:|
| QD 0.72 | 6.12 | 4.89 | 5.28 | 1.89 | 0.90 |
| QD 0.83 | 3.93 | 3.03 | 1.61 | 0.59 | 0.37 |
| QD 0.98 | 1.93 | 1.38 | 0.17 | 0.08 | 0.09 |
| NR 0.80 | 5.10 | 4.28 | 8.96 | 3.24 | 1.79 |
| NR 0.95 | 2.74 | 2.22 | 4.21 | 1.64 | 1.11 |
| NR 1.05 | 1.67 | 1.28 | 1.76 | 0.78 | 0.66 |

All entries give additional current in mA/cm². The constant model calibrated in the near UV predicts 2.3–2.8 times as much additional current as the ramp calibrated there. Even the ramp gives about 2.1 and 1.8 times the integrated spectral results for QD 0.72 and NR 0.80, respectively. This discrepancy highlights the value of measuring the collection spectrum near the threshold. For the threshold reductions below we recalibrated the ramp slope to match the central integrated current. [Model comparison](results/materials/summary.csv)

## 5. Changes needed for a net power gain

Assume a 5% loss in $V_{\rm oc}FF$ under the central conditions. For collected current alone to offset the loss and increase power, $\Delta J\gt J_{\rm ref}\delta/(1-\delta)$. The tabulated current and product targets give equality. A gain requires exceeding them. The threshold calculation fixes the ramp slope calibrated to the central spectral integral, absorption and conventional current.

| Device | Additional MEG current shortfall (mA/cm²) | Equivalent product at fixed threshold and absorption, current → target | Allowable $V_{\rm oc}FF$ loss at fixed current | Effect of varying only the threshold |
|---|---:|---:|---:|---|
| QD 0.72 | 0.41 (requires 1.45× current value) | 6.45% → 9.37% | Below 3.50% (improvement >1.50 percentage points) | $2.61E_g\to2.33E_g$ or lower, a decrease of about 0.20 eV |
| QD 0.83 | 0.71 (2.90×) | 4.30% → 12.48% | Below 1.78% (>3.22 points) | At $2E_g$, about 1.03 mA/cm² falls short of the required 1.08 |
| QD 0.98 | 1.07 (12.30×) | 2.39% → 29.37% | Below 0.43% (>4.57 points) | At $2E_g$, about 0.43 mA/cm² falls short of the required 1.16 |
| NR 0.80 | Surplus of 0.59 in the central case | 14.63% → 9.81% | Below 7.28% | Net gain at the central $2.50E_g$ |
| NR 0.95 | Surplus of 0.045 in the central case | 17.48% → 16.77% | Below 5.20% | Net gain at the central $2.50E_g$ |
| NR 1.05 | 0.40 (1.61×) | 17.94% → 28.98% | Below 3.16% (>1.84 points) | $2.50E_g\to2.35E_g$ or lower, a decrease of about 0.15 eV |

If an independent measurement gives an equivalent generation probability of 70%, divide the target product by 0.70 to obtain the required extra-pair collection probability. Examples are 13.4% for QD 0.72 and 41.4% for NR 1.05. A known collection probability likewise gives a generation target. For QD 0.83 and 0.98, lowering the threshold alone cannot offset a 5% loss in the central case. Generation or collection must rise more steeply just above the threshold, or the voltage and FF loss must fall. Davis et al. discuss leakage and recombination associated with ZnO tail states and traps in the PbSe film, particularly for the 0.80 eV device. [Davis et al., Figure 2 and device characteristics](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Targets for a specified generation probability](results/materials/targets.csv)

At 5% loss, QD 0.83 and 0.98 show a net power decrease throughout the sensitivity range. For QD 0.72 and all NRs, the sign depends on the assumptions. Restricting the comparison to the two cases from the Davis contribution spectra gives a gain in both cases for NR 0.80, opposite signs for NR 0.95 and a loss in both cases for NR 1.05.

At 10% loss all central scenarios yield lower power. Even NR 0.80 would need an extra 0.74 mA/cm² of MEG current (1.42× the current value), a threshold reduction of about 0.17 eV to $2.28E_g$, or a loss of less than 7.28% in $V_{\rm oc}FF$. [Central values and ranges by loss](results/materials/targets.csv)

## Data and reproduction

```powershell
python -m meg_sim.materials
python -m meg_sim --verify-only
```

- We digitized the QD inputs from the vector graphics in Figure 2 after calibrating the axes of each panel. EQE comes from the centers of the red error bars. Absorptance, reflectance and IQE come from coordinates on the respective curves. Optical fields are blank where only EQE is available at the edges of the range. [Digitized inputs](data/materials/semonin.csv) · [Semonin et al.](https://bdt.semi.ac.cn/download/0.95155851241439.pdf)
- We matched the NR inputs in the Davis et al. University of Cambridge Apollo dataset by nominal wavelength and converted the values to fractions and eV. Wavelengths run from 350 to 1500 nm in 5 nm steps. The PbSe absorptance model starts at 375 nm for the 0.80 and 0.95 eV groups and at 405 nm for the 1.05 eV group. The modified parts of the input CSV retain the CC BY-SA 2.0 UK license. [Modified inputs](data/materials/davis.csv) · [Authors' data](https://doi.org/10.17863/CAM.69060) · [CC BY-SA 2.0 UK](https://creativecommons.org/licenses/by-sa/2.0/uk/)
- Refining the auxiliary integration grid from 0.25 nm to 0.125 nm changes central currents by less than 0.001 mA/cm² across all six series. The spectral measurement range, optical correction and choice of non-MEG baseline have larger effects. [Integration convergence](results/materials/integration_checks.csv) · [Inputs and results](results/materials/summary.csv)
