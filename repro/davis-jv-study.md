# Light and dark J–V curves and MEG power gains in PbSe nanorod solar cells

The best-performing 0.80 eV cell in Davis et al. had the highest short-circuit current density among the three groups, 23.5 mA/cm², and the lowest measured PCE, 0.54%. At this current, reaching PCEs of 1.61% and 2.52% requires raising $V_{\rm oc}\times FF$ from 22.4 mV to **68.5 and 107.2 mV**, respectively. In the preceding kinetic model, shortening both charge transfers from 100 to 50 ps increases PCE by only about 0.027 percentage points at unchanged $V_{\rm oc}\times FF$. In the Davis material system, it is important to evaluate additional current separately from the loss reductions needed to preserve voltage and fill factor. [Davis et al., Figure 2 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Authors' data](https://doi.org/10.17863/CAM.69060)

## Comparing models with measured curves

The authors' data for Figure 2c give mean light and dark J–V curves with bands for each group. The 0.80 and 0.95 eV groups each contain 5 cells, and the 1.05 eV group contains 6. Each condition has 41 points from −1 to +1 V. The CSV uses positive current for power generation and retains the original voltages. Band half-widths correspond to `Error/2` in the archive, with the same series for light and dark. We cannot recover measurement errors, standard deviations or within-cell correlations between light and dark curves, so we do not use the bands as likelihood weights. We distinguish the best cells in Table 1, the mean curves in Figure 2c and the spectral series used in the preceding analysis. [Davis et al., Figure 2, Table 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Reshaped data](data/materials/davis_jv.csv)

| $E_g$ | Figure 2c $J_{\rm sc}$ (mA/cm²) | Figure 2c $V_{\rm oc}$ (V, linear interpolation) | Figure 2c FF | Figure 2c PCE, linear / PCHIP | Best PCE in Table 1 |
|---:|---:|---:|---:|---:|---:|
| 0.80 eV | 23.60 | 0.0798 | 27.9% | 0.525 / 0.534% | 0.54% |
| 0.95 eV | 22.60 | 0.1884 | 37.1% | 1.582 / 1.608% | 1.61% |
| 1.05 eV | 20.99 | 0.2914 | 40.6% | 2.483 / 2.515% | 2.52% |

Values from the mean curves in Figure 2c are interpolated. For the 0.80 eV cell, the power-generating region spans about 80 mV, comparable to the voltage step of 50 mV. Measurements near maximum power are sparse. Linear and shape-preserving piecewise cubic Hermite interpolation (PCHIP) give PCEs differing by 0.009 percentage points. Extra digits from optimization carry no corresponding precision in the device measurements. [Interpolated values](results/davis-jv/measured_metrics.csv)

### Equivalent circuits

Let $J$ be the terminal current density in mA/cm², positive for generation, and $R_s$ the area-normalized series resistance in Ω cm². The junction voltage is $U=V+R_sJ/1000$. We assume a temperature of 300 K and use $V_T=kT/q$. The minimal circuit consists of a photocurrent source and an exponential diode. The source current is zero in the dark.

$$
J=\mathbf 1_{\rm light}J_{\rm ph}-L(U),\qquad
L(U)=J_s\operatorname{expm1}\left(\frac{U}{nV_T}\right)+G_{\rm sh}U.
$$

We compared a single diode, a version with shunt conductance and a standard version that also includes series resistance. Further models used an exponential branch with ideality factor 2 (a possible representation of trap-assisted recombination), saturating leakage under reverse bias alone, exponential and linear effective losses added only under illumination, combinations of those terms, or independent effective junctions and resistances for light and dark. All equations describe steady state. A time-resolved trap capture rate cannot be inserted directly as the coefficient of an exponential branch. [Equivalent-circuit equations, Sandia](https://pvpmc.sandia.gov/modeling-guide/2-dc-module-iv/single-diode-equivalent-circuit-models/) · [Model coefficients](results/davis-jv/fit_summary.csv)

The main fit window was −0.25 to +0.40 V for all gaps. We divided residuals by $1+|J_\mathrm{obs}|/25$ to limit the influence of large forward currents. Two-fold evaluation held out alternating voltages, using the same held-out points in light and dark. Among models within 0.15 of the best weighted error, we preferred fewer parameters. This procedure assesses prediction at withheld voltages within the dataset. Generalization to other cells remains untested. We also refitted over −0.35 to +0.50 V and recorded accuracy outside the fit window. [Model errors](results/davis-jv/fit_summary.csv) · [Voltage-window sensitivity](results/davis-jv/window_sensitivity.csv)

![Light and dark J–V data and fitted models at three band gaps](results/davis-jv/davis_jv_fits.png)

### What the curves show

| $E_g$ | Weighted RMSE at held-out voltages, minimal → standard → selected | Selected model | PCE of selected model |
|---:|---:|---|---:|
| 0.80 eV | 2.71 → 1.25 → 0.113 | Separate effective junctions and resistances in light and dark | 0.534% |
| 0.95 eV | 7.87 → 6.00 → 0.048 | Additional effective losses under illumination | 1.601% |
| 1.05 eV | 1.03 → 0.555 → 0.050 | Separate effective junctions and resistances in light and dark | 2.509% |

- **0.80 eV.** Adding series resistance to the single-diode model reduces weighted RMSE in the main window from 2.51 to 1.24. The standard model gives $V_{\rm oc}$ of 0.0819 V, FF of 28.0% and PCE of 0.548%, close to the mean curve in the power-generating region. Its unweighted RMSE is 7.91 mA/cm² in the dark and 6.74 mA/cm² under illumination. Independent effective junctions and resistances reduce these values to 0.407 and 0.289 mA/cm². Adding an ideality-2 branch to the shared junction barely changes the weighted error. Even the selected model gives an RMSE of 4.77 mA/cm² outside the main window (−0.5 to +0.6 V excluding the fitted interval). [Fit comparison](results/davis-jv/fit_summary.csv)
- **0.95 eV.** At 0.20 V, the generation-positive current densities are −2.530 mA/cm² under illumination and −0.032 mA/cm² in the dark. A shared monotone circuit with only a constant positive photocurrent source added under illumination cannot reproduce this crossing of the mean curves. At a given terminal voltage, the illuminated current in such a circuit must be at least as high as the dark current. Adding effective illumination-dependent terms reproduces the curves but leaves changes in recombination, contacts and collection unresolved, as well as how the mean curves correspond to each other. [Authors' data](https://doi.org/10.17863/CAM.69060) · [Fit comparison](results/davis-jv/fit_summary.csv)
- **1.05 eV.** The standard model gives 0.294 V, 42.1% FF and 2.67% PCE, above the 2.48–2.51% PCE interpolated from the measured mean. The model with additional effective losses under illumination matches the local PCE of 2.48% but performs much like the standard model at held-out voltages. Separate effective junctions give 2.51% PCE and small errors for both light and dark curves in the main window. [Fit comparison](results/davis-jv/fit_summary.csv)

## Identifiability and assumptions

| Quantity | What the data constrain | Remaining uncertainties |
|---|---|---|
| **Reverse-bias dark current and terminal slope** | At −0.10 V, absolute dark current densities are 11.21, 0.00060 and 0.671 mA/cm² for 0.80, 0.95 and 1.05 eV, respectively. Over −0.30 to −0.10 V, the 0.80 eV terminal differential resistance is 19.7 Ω cm² in the dark and 16.6 Ω cm² under illumination. | Values depend on the voltage window. The diode, local shunts, field-dependent leakage and series voltage drop all affect the terminal slope. The data do not separate their contributions to dark current. |
| **Effective series resistance** | For 0.80 eV, the best standard fit gives 0.96 Ω cm² in the main window and 1.02 Ω cm² in the wider window. The selected model gives 1.18 Ω cm² in the dark and 1.30 Ω cm² under illumination. Terminal differential resistances obtained directly at high forward bias (0.80–1.00 V) are 1.02 and 1.14 Ω cm², respectively. | The order of magnitude is constrained, but these estimates cannot be treated as independent measurements of the same physical resistance. The contributions of contacts, film resistance and illumination-dependent barriers remain uncertain. |
| **Effective shunt leakage and trap recombination** | For the same 0.80 eV standard model, $G_{\rm sh}$ is nearly zero in the main window and about 15.1 mA/cm²/V in the wider window. Refitting the main window with $G_{\rm sh}$ fixed at 0 and 20 mA/cm²/V gives weighted RMSEs of 1.237 and 1.279 and PCEs of 0.548% and 0.551%. | The measured magnitude of reverse current is well established, but the size of the ohmic shunt contribution depends on the model. Varying the ideality-2 branch coefficient from $10^{-12}$ to $0.1$ mA/cm² and refitting other parameters changes weighted RMSE from 1.237 to 1.243. Trap density, capture rate and recombination lifetime cannot be separated. |

For the 0.80 eV standard model, $n=3.46$ is an **effective** slope parameter for the main window. In the selected model, $n$ is 1.84 in the dark and 2.35 under illumination, while $G_{\rm sh}$ is 47.9 and 40.6 mA/cm²/V, respectively. These values depend strongly on model choice. For 0.95 eV the ambiguity is even greater. The illumination-dependent model and the model with separate light and dark parameters both give 1.601% PCE and an illuminated RMSE of about 0.041 mA/cm² over the measured range, yet their dark $R_s$ values are 1.66 and 6.28 Ω cm².

The dark terminal differential resistance is $R_s+1000/L'(U)$, where $L'$ sums the conductances of the loss branches. The slope over a narrow voltage range leaves this decomposition ambiguous. In the power-generating region, an illumination-dependent loss can also be expressed in the same equation as a voltage-dependent reduction in collected photocurrent. The comparisons above quantify differences in fits and parameter profiles. They provide no confidence intervals for measurement errors. [Terminal slopes](results/davis-jv/observed_slopes.csv) · [Fits with selected parameters fixed](results/davis-jv/identifiability_profiles.csv) · [Original parameter estimation study](https://onlinelibrary.wiley.com/doi/abs/10.1002/sam.11286)

## Coupling MEG kinetics to the diode model

The preceding analysis gives $\Delta J_{\rm kin}=J_A\bar p c_2$, the **additional current collected at the terminals at short circuit**. Adding this value directly to the internal diode source could count series resistance losses twice. We first set the new short-circuit current by adding only the change $\Delta J_{\rm kin,new}-\Delta J_{\rm kin,nom}$ to the nominal fitted $J_{\rm sc}$. We then infer the corresponding source as $J_{\rm ph}=J_{\rm sc}+L_{\rm light}(R_sJ_{\rm sc}/1000)$. Solving the illuminated J–V curve with a fixed circuit loss function gives conditional changes in voltage and FF as current increases. Since the voltage dependence of extra-pair collection has not been measured separately, we assume that the change to the photocurrent source is constant over the operating range. [Kinetic model and spectral calibration](kinetics-study.md) · [Coupled results](results/davis-jv/kinetic_coupling.csv)

We distinguish circuit calculations for the mean in Figure 2c from design calculations for the best cells in Table 1. For 0.80 eV, shortening the local transfers from 100 to 50 ps with fixed optics and generation raises additional current from 1.790 to 3.011 mA/cm², a gain of 1.221 mA/cm². In the standard model for the mean curve, PCE rises from 0.548% to 0.597% and $V_{\rm oc}$ from 0.0819 to 0.0847 V. The selected model gives 0.534% to 0.580% and 0.0814 to 0.0840 V. At 0.95 and 1.05 eV the selected models give PCE changes from 1.601% to 1.672% and from 2.509% to 2.583%, respectively. These predictions **change only the photocurrent source and hold the loss function fixed**.

Holding the best cell's $V_{\rm oc}$ and FF fixed instead gives a current-only change from 0.526% to 0.554%. The initial 0.526% is the product of the three rounded components in Table 1. It differs by 0.014 percentage points from the reported 0.54%. [Current interventions in the circuit model](results/davis-jv/kinetic_coupling.csv) · [Table 1 electrical characteristics](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/)

This short-circuit calibration still needs validation at individual photon energies. For example, for the 0.80 eV device at 3.0 eV, measured EQE and the optical model imply 0.49 extra collected pairs per absorbed photon, compared with 0.22 in the kinetic model. At 2.3 eV the measured excess above baseline is zero and the kinetic model gives 0.14 pairs. Errors in different wavelength ranges can cancel in the integrated current, leaving the rate constants and microscopic MEG mechanism unresolved. [Spectral comparison](results/kinetics/spectral_check.csv)

## Absolute PCE targets for the 0.80 eV cell

At an incident power density of 100 mW/cm², PCE expressed as a percentage is numerically equal to $J_{\rm sc}[\mathrm{mA/cm^2}]\times V_{\rm oc}[\mathrm V]\times FF$. We used the best 0.80 eV cell from Table 1 as the reference, with $J_{\rm sc}=23.5$ mA/cm², $V_{\rm oc}=0.08$ V and FF of 28%. The measured short-circuit current already includes MEG, so we add only the **increment** from the preceding spectral estimates. This calculation assumes the transfer-time effect also applies to the best cell.

| Current scenario | $J_{\rm sc}$ (mA/cm²) | PCE at present voltage and FF | $V_{\rm oc}FF$ for 1.61% PCE | $V_{\rm oc}FF$ for 2.52% PCE |
|---|---:|---:|---:|---:|
| Present short-circuit current | 23.50 | 0.526% | **68.51 mV** | **107.23 mV** |
| Both transfers shortened from 100 to 50 ps | 24.72 | 0.554% | 65.13 mV | 101.94 mV |
| One extra pair always generated and collected above threshold, with the same absorption and threshold as before | 33.95 | 0.760% | 47.42 mV | 74.23 mV |

| Fixed condition at 23.5 mA/cm² short-circuit current | Required for 1.61% | Required for 2.52% |
|---|---:|---:|
| FF fixed at the present 28% | $V_{\rm oc}=0.245$ V (+0.165 V) | $V_{\rm oc}=0.383$ V (+0.303 V) |
| $V_{\rm oc}$ fixed at the present 0.08 V | FF **85.6%** (+57.6 percentage points) | FF **134.0%**, physically impossible |
| FF raised to 40% (+12 points) | $V_{\rm oc}=0.171$ V (+0.091 V) | $V_{\rm oc}=0.268$ V (+0.188 V) |
| FF raised to 50% (+22 points) | $V_{\rm oc}=0.137$ V (+0.057 V) | $V_{\rm oc}=0.214$ V (+0.134 V) |

At 0.08 V, the 85.6% FF required for 1.61% PCE is an arithmetic target. Even a reference calculation at 300 K with a single diode of ideality factor 1 and no series or shunt losses gives only 45.0% FF and 0.847% PCE at this voltage. In this junction model the low voltage itself constrains FF.

![Equal-efficiency contours in open-circuit voltage and fill factor for the 0.80 eV cell](results/davis-jv/davis_voc_ff_targets.png)

For 0.80 eV, setting only $R_s$ to zero while holding the photocurrent source and junction losses fixed leaves $V_{\rm oc}$ near 0.081–0.082 V. PCE rises from 0.533% to 0.730% in the standard model and from 0.538% to 0.836% in the selected model. Even with both short-circuit current and FF increasing as resistance falls, PCE remains below 1.61%. Removing only the ohmic shunt from the selected model while keeping the short-circuit current at 23.5 mA/cm² gives 0.572%. [Circuit calculations with altered electrical losses](results/davis-jv/electrical_scenarios.csv)

In another scenario we held short-circuit current at 23.5 mA/cm² and scaled all effective loss currents uniformly. Reaching 1.61% PCE requires reducing those currents to 16.5% of their initial values in the standard model and 12.7% in the selected model. The resulting voltage and FF are 0.191 V and 35.8% for the standard model and 0.182 V and 37.7% for the selected model. At 2.52% PCE the corresponding loss factors are 6.76% and 4.32%, giving 0.263 V and 40.8% and 0.245 V and 43.8%, respectively. The factors scale the entire effective loss function by assumption, so the required values depend on the fitted circuit. [Circuit calculations with altered electrical losses](results/davis-jv/electrical_scenarios.csv)

We also specified electrical performance and transfer rates jointly. At 40% FF and 0.150 V, reaching 1.61% PCE requires a short-circuit current of 26.83 mA/cm² and a transfer time of at most about 10.9 ps per stage at the central 50.0% generation probability. At 40% FF and 0.250 V, reaching 2.52% PCE requires 25.20 mA/cm² and at most about 38.1 ps per stage. Both calculations assume the target voltage and FF have already been achieved. Faster transfer alone does not establish that either electrical target is attainable. [Joint voltage, FF and rate targets](results/davis-jv/joint_targets.csv) · [PCE conditions for all three gaps](results/davis-jv/pce_targets.csv)

## Measurements, predictions and next experiments

- **Measured results.** The 0.80 eV group has a peak EQE of 122 ± 3%, the highest short-circuit current and the lowest voltage, FF and PCE of the three groups. Its reverse-bias dark current is also large. The published mean light and dark curves cross for 0.95 eV. These observations indicate distinct opportunities to improve current and maximum power. [Davis et al., Figures 2 and 3 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Public data](https://doi.org/10.17863/CAM.69060)
- **Conditional predictions.** At fixed current, reaching 1.61% or 2.52% requires multiplying voltage times FF by 3.06 or 4.79, respectively. The route to each product depends on the junction losses and the voltage dependence of the photocurrent. At the present voltage and FF, even ideal collection with at most two pairs yields 0.76% under fixed optical conditions. [PCE target calculations](results/davis-jv/pce_targets.csv)
- **Electrical measurements.** Measure dark and illuminated J–V on the same cell over a range of temperatures and illumination levels. Use voltage steps of a few mV in the power-generating region of the 0.80 eV cell. Compare the pseudo-FF from Suns–Voc with the terminal FF. Use four-terminal measurements and the transfer length method (TLM) to separate contact and film resistance. Vary area and perimeter in dark-current measurements or use spatially resolved measurements to distinguish local leakage from junction-wide losses. Change the ZnO and PbSe sides one at a time to test how recombination depends on the material. [Suns–Voc study](https://www.sintoninstruments.com/wp-content/uploads/sinton-epvsc16-pcd.pdf) · [ZnO/PbSe TLM study](https://www.mdpi.com/1996-1944/12/14/2289) · [PbSe cells with controlled ZnO tail states](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/aenm.201301544)
- **Spectroscopic measurements.** Measure bias-dependent EQE across the MEG threshold on the same cell at operating points from short circuit through maximum power to open circuit. Use low-fluence transient absorption to probe initial generation and an acceptor-layer signal or short-circuit transient photocurrent to probe transfer and collection. Observing charge both immediately after generation and on arrival in the external circuit would distinguish extra-pair creation from subsequent losses. [Kinetic model and measurement examples](kinetics-study.md) · [Measurement of transfer to an acceptor layer](https://pubmed.ncbi.nlm.nih.gov/22040524/)

## A guide for younger readers

When a solar cell absorbs a particle of light, it usually creates one pair of charge carriers. One is an electron. The other is the hole left behind when the electron moves. A high-energy particle of light can sometimes create two or more pairs. This is called multiple exciton generation, or MEG. We first calculated what an ideal solar cell could do. Then we compared cells made with tiny dots and cells made with thin rods. At one color of light, a cell made with rods collected the charge of about 122 pairs for every 100 particles of light that hit it.

Sunlight contains many colors, so a big current gain at one color can make only a small difference overall. The cell must also collect the second pair before it disappears. Among the rod cells we studied, the type with the highest current had a low voltage, the push that drives the current. It converted only 0.54% of the incoming light energy into electrical energy. Our calculations showed that collecting the second pair faster would raise efficiency only a little. A more efficient cell needs to keep both current and voltage high. The next step is to measure how many pairs form just after light strikes a cell and how many reach the electrodes in that same cell. [Device measurements](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/)

## Reproduction

```powershell
python -m meg_sim.davis_jv
```

The numerical input `davis_jv.csv` adapts the Davis et al. dataset from the University of Cambridge Apollo repository. We reshaped the data into long format and reversed the current sign. The modified CSV retains the CC BY-SA 2.0 UK license. [Dataset](https://doi.org/10.17863/CAM.69060) · [CC BY-SA 2.0 UK](https://creativecommons.org/licenses/by-sa/2.0/uk/) · [Implementation](meg_sim/davis_jv.py)

For all three gaps and eight models, we substituted junction voltage and terminal current back into the original equations to check residuals, verified monotonicity of current with voltage, checked that removing series resistance leaves open-circuit voltage unchanged and verified the PCE target equations used in the outputs.
