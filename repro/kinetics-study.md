# MEG kinetics and design priorities for PbSe nanorods

Of the three PbSe nanorod cells studied by Davis et al., the 0.80 eV cell has the largest loss in $V_{\rm oc}FF$ that MEG current can offset and the lowest measured PCE, **0.54%**. In the extended model calibrated to the short-circuit spectrum, suppose the generation probability averages 50% over photons absorbed at or above the threshold. To offset a 5% loss in $V_{\rm oc}FF$, each charge transfer must take **148 ps or less**. A 10% loss requires **65 ps or less**. Varying the neutral biexciton lifetime, trion lifetime and trapping assumptions widens the time limit for 10% loss to **14–251 ps**. These are design conditions under AM1.5G illumination. Neither the paper nor its supplement reports transfer times measured in the completed cells. [Davis et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Davis supplementary information](https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9259/MediaObjects/41467_2015_BFncomms9259_MOESM1318_ESM.pdf)

## What the published measurements constrain

| Sample and method | Published findings | Implications for the model |
|---|---|---|
| **Dispersion.** Padilha et al., PbSe nanorods, transient absorption and transient photoluminescence extrapolated to low fluence | At 1.55 eV excitation, neutral biexciton lifetimes were 220 ps for the 0.99 eV sample (diameter 2.4 nm, length 16 nm) and 434 ± 22 ps for the 0.89 eV sample. At 3.1 eV excitation the latter produced 1.16 ± 0.04 pairs per absorbed photon. Another series near 0.81 eV gave 1.17–1.47 pairs at the same excitation. For aspect ratios of 5–8 the extrapolated threshold was about $2.6E_g$. | These measurements give the timescale of biexciton decay and independent information on generation in solution. Because 3.1 eV exceeds $3E_g$ for the 0.89 eV sample, interpreting the excess yield as a probability requires assuming at most two pairs. [Padilha et al., Figures 2–5](https://doi.org/10.1021/nl304426y) |
| **Dispersion.** Aerts et al., PbSe samples near 0.85 eV, transient absorption | The integrated bleach reached half amplitude after 0.7 and 1.7 ps at 800 and 400 nm excitation, respectively. The latter signal includes MEG. Fitted rates imply biexciton lifetimes of about 323, 625 and 714 ps for rod lengths of 11.5, 29 and 52 nm. The longest sample showed a transition from third-order to bimolecular decay. | Cooling and Auger decay have different timescales that vary with geometry and occupancy. Leaving the MEG energy window and reaching the band edge are distinct events. [Aerts et al.](https://doi.org/10.1021/nl402223q) · [Author's thesis, Chapter 3](https://repository.tudelft.nl/file/File_e90eb729-342b-4bb7-8a0b-1d8c2e760728) |
| **Dispersion.** Kulkarni et al., PbSe rods 51 ± 11 nm long, transient absorption (TA) and THz spectroscopy | After 800 nm excitation, carriers cooled to the band edge within 1 ps at low density and in about 4 ps at high density. The biexciton lifetime was about 330 ps and absorption peaked at 1395 nm. For representative rods in a separate study, Yang et al. found biexciton and triexciton lifetimes of 210 ± 40 ps and 64 ± 7 ps. | These results guide the cooling and neutral biexciton lifetime ranges. The triexciton lifetime cannot stand in for that of a trion, which carries a net charge. [Kulkarni et al., Figures 1, 2 and 4](https://repository.tudelft.nl/file/File_a211e116-80e3-45a7-8a8f-cb526a80cf46) · [Yang et al.](https://doi.org/10.1021/nn302739e) · [Author's thesis, Chapter 4](https://ecommons.cornell.edu/bitstream/handle/1813/41115/jy449.pdf?sequence=1) |
| **Thin films and interfaces.** Gao et al., lateral 0.69 eV PbSe quantum-dot photoconductive film, and Cánovas et al., PbSe quantum dots on SnO₂ | Gao et al. measured a fast Auger component of 170 ± 10 ps in EDT films. Additional hydrazine treatment eliminated this component, yet the initial yield at 3.1 eV rose only from about 1.44 to 1.48 pairs. At 800 nm excitation, Cánovas et al. inferred an injection time of about 100–1000 ps from the rise of the electron signal in the oxide. The sample had an injection efficiency of about 2%. | These results help distinguish local separation from initial generation and indicate the order of magnitude of interfacial transfer times. Neither time constant measures the second charge transfer in the Davis cell. [Gao et al., Figures 3 and 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4569798/) · [Cánovas et al.](https://pubmed.ncbi.nlm.nih.gov/22040524/) |
| **Nanorod thin-film FET.** Han et al., iodide-treated PbSe rods | At 297 K the electron mobility was 0.067–0.092 cm²/(V s). The subthreshold characteristics imply a trap density of $(4.2\text{–}5.8)\times10^{12}$ cm⁻² eV⁻¹. | These are steady-state interface and transport benchmarks. Differences in capture cross section, carrier density and electric field preclude direct conversion to Davis short-circuit trapping rates or vertical collection times. [Han et al., Table 1](https://pure.rug.nl/ws/portalfiles/portal/56244335/Han_et_al_2018_Advanced_Electronic_Materials.pdf) |
| **Completed cells.** Davis et al., PbSe nanorod/ZnO cells, and Hoye et al., a separate PbSe quantum-dot/ZnO system | Davis et al. reported steady-state J–V, EQE and optically corrected IQE. They associated leakage and low voltage at 0.80 eV with ZnO conduction-band tail states and PbSe film traps. In other quantum-dot cells, Hoye et al. measured a voltage improvement when Mg shifted the oxide band edge. | The Davis short-circuit EQE constrains the number of additional pairs collected. The data leave the first and second transfer, trion loss, capture, release, generation and cooling rates individually undetermined. Open-circuit transient photovoltage and short-circuit extraction probe different operating conditions. [Davis et al., Figures 2–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Hoye et al.](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/aenm.201301544) |

Padilha et al. and the corrected Cunningham data in Davis Figure 5 independently constrain generation yields in solution. The latter give about 1.09 pairs per absorbed photon near $2.50E_g$ and 1.15 near $2.90E_g$. If at most two pairs form in this energy range, the corresponding probabilities of generating an additional pair in that solution are about 9% and 15%. IQE rises more steeply at high energy in the completed Davis cells than the solution yields suggest. We therefore did not infer device collection by importing the solution generation probabilities. [Cunningham correction](https://doi.org/10.1021/nl401525k) · [Davis Figure 5 and authors' data](https://doi.org/10.17863/CAM.69060)

## Rate equations and AM1.5G integration

### Minimal model

Let $H$ denote the hot state created by one absorbed photon, $B$ a neutral biexciton and $C$ successful collection of an additional pair. We hold the first-pair current at the non-MEG reference from the preceding analysis. Cooling removes the opportunity to generate an extra pair, and Auger decay removes the opportunity to collect it. At low density with independent absorption events, we solve the following system with $H(0)=1$.

$$
\begin{aligned}
k_M(E)&=k_M^0\max(0,E/E_g-r),\quad r=E_{\rm th}/E_g,\\
\dot H&=-(k_M(E)+k_{\rm cool})H,\\
\dot B&= k_M(E)H-(k_A+k_x)B,\\
\dot C&= k_xB.
\end{aligned}
$$

The generation probability is $p_2(E)=k_M(E)/(k_M(E)+k_{\rm cool})$ and the conditional collection probability is $c_2=k_x/(k_x+k_A)$. The effective rate $k_{\rm cool}$ describes exit from the energy window in which MEG can occur. The inverse rise time of an optical bleach need not equal this rate. We assume a linear onset of $k_M(E)$ and follow Beard et al. in modeling competition between generation and cooling above threshold. [Beard et al.](https://pubmed.ncbi.nlm.nih.gov/20698615/)

### Two-stage transfer with trapping

The first local charge transfer produces a charged state $I$. Trion loss at rate $k_{A,I}$ competes with the second transfer. The trapped states $T_B,T_I$ return to their respective starting states by detrapping at rate $k_d$ or recombine at rate $k_r$. We assume the same capture rate $k_t$ and the same rates within the traps for both stages.

$$
\begin{aligned}
\dot B&=k_M(E)H-(k_1+k_A+k_t)B+k_dT_B,\\
\dot I&=k_1B-(k_2+k_{A,I}+k_t)I+k_dT_I,\\
\dot T_B&=k_tB-(k_d+k_r)T_B,\\
\dot T_I&=k_tI-(k_d+k_r)T_I,\\
\dot C&=k_2I.
\end{aligned}
$$

Assuming unit external collection after the second transfer at short circuit, integration over the transient gives the conditional collection probability

$$
\begin{aligned}
k_{\rm t,loss}&=k_tk_r/(k_d+k_r),\\
c_2&=\frac{k_1}{k_1+k_A+k_{\rm t,loss}}
\frac{k_2}{k_2+k_{A,I}+k_{\rm t,loss}}.
\end{aligned}
$$

For the initial comparison we set $k_1=k_2=k_x$ and report the reciprocal rate as the transfer time **per stage**. These time constants determine the effective two-stage collection probability. They do not measure transit through the electrodes. If collection after the second transfer falls below unity, multiplying the right-hand side by that collection probability tightens the transfer time limits. The model allows at most one extra pair and omits voltage dependence of the efficiency, changes in trap occupancy, dark current and changes in first-pair collection. [Davis et al. on two charge transfers](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Thin-film measurements of local separation competing with Auger decay](https://pmc.ncbi.nlm.nih.gov/articles/PMC3759061/)

### Inputs and parameter identifiability

We used the same Davis absorptance and ASTM photon flux $\Phi_\lambda$ as in the preceding analysis. Define the current equivalent of photons absorbed at and above threshold as $J_A=q\int_{E\ge rE_g}A\Phi_\lambda d\lambda$, and let $\bar p$ be the generation probability weighted by that absorbed photon flux. With wavelength-independent collection, $\Delta J=J_A\bar p c_2$. Central settings use $r=2.50$ and a non-MEG baseline IQE of 90%. For gaps of 0.80, 0.95 and 1.05 eV, $J_A$ equals 12.24, 6.35 and 3.65 mA/cm², respectively. The 0.80 eV device can therefore use more photons at the same extra-pair collection efficiency. [Spectral data and optical corrections](materials-study.md) · [ASTM G173-03](https://www.nlr.gov/grid/solar-resource/spectra-am1.5) · [Inputs and calibration](results/kinetics/device_metrics.csv)

| Parameter | Central assumption | Sensitivity range |
|---|---:|---:|
| Neutral biexciton Auger lifetime $1/k_A$ | 300 ps | 100–800 ps, guided by the order of magnitude in solution |
| Trion loss lifetime $1/k_{A,I}$ | 150 ps | 30–300 ps, unmeasured in the completed NR cell |
| Time per local transfer $1/k_x$ | 100 ps | 5–1000 ps, unmeasured in the completed NR cell |
| Capture rate $k_t$ | 0.005 ps⁻¹ | 0–0.020 ps⁻¹ |
| Detrapping time $1/k_d$ and recombination time after capture $1/k_r$ | 500 ps and 200 ps | 50–10000 ps for each |
| Effective cooling rate $k_{\rm cool}$ | 1 ps⁻¹ | 0.25–4 ps⁻¹, guided by optical cooling timescales |
| Generation rate coefficient $k_M^0$ | 2.41 / 6.09 / 9.16 ps⁻¹ | 0.05–20 ps⁻¹, with central values calibrated conditionally in order of increasing gap |

The central extended model collects 29.2% of extra pairs. Holding this fraction fixed and matching integrated currents of 1.79 / 1.11 / 0.66 mA/cm² gives $\bar p$ of 50.0 / 59.8 / 61.4%. This ordering across gaps follows from the assumption of common collection rates. The product alone cannot identify the individual rates. Even for generation, only the ratio $k_M^0/k_{\rm cool}$ determines the probability.

For the 0.80 eV cell, the same current is consistent with $\bar p=20.1$% at 20 ps per transfer, 50.0% at 100 ps and 75.5% at 150 ps. At 200 ps, the assumed losses would require a generation probability above 100%. [Rate combinations consistent with the calibration](results/kinetics/calibrated_family.csv)

| 0.80 eV, fixed $\bar p=50.0$% and 100 ps | Collection probability | Additional MEG current | $\bar p$ recalibrated to the same measurement-derived additional current |
|---|---:|---:|---:|
| Minimal | 75.0% | 4.59 mA/cm² | 19.5% |
| Two stages without trapping | 45.0% | 2.76 mA/cm² | 32.5% |
| Two stages with trapping and recombination | 29.2% | 1.79 mA/cm² | 50.0% |

Matching the integral alone fails to reproduce the measured spectral shape. For example, at 3.0 eV the 0.80 eV device has a spectrally inferred excess of 0.49 collected pairs per absorbed photon, compared with 0.22 in the kinetic model. At 2.3 eV the spectrum shows zero excess above the baseline, while the model gives 0.14 pairs. These discrepancies offset each other in the integral. Additional data would help separate effective generation near threshold, energy-dependent collection and contributions from higher multiplicities. The values below are AM1.5G design targets conditional on this model. [Spectral comparison](results/kinetics/spectral_check.csv) · [Model comparison](results/kinetics/model_comparison.csv)

## Rates needed to offset 5% and 10% losses in voltage times fill factor

We prescribe the fractional loss $\delta$ in $V_{\rm oc}FF$ externally. The model does not predict voltage or FF individually. The additional current needed to break even is $\Delta J_{\ast}=J_{\rm ref}\delta/(1-\delta)$. The required product is $x_{\ast}=\Delta J_{\ast}/J_A$ and the collection probability at fixed $\bar p$ must reach $x_{\ast}/\bar p$. If the two transfer times differ, a net gain requires $(1+L_B\tau_1)(1+L_I\tau_2)\lt \bar p/x_{\ast}$. Each of $L_B$ and $L_I$ sums the respective Auger and effective trapping loss rates. The table gives break-even values.

| $E_g$ | $\delta$ | Required $\Delta J_{\ast}$ (mA/cm²) | Required $\bar p c_2$ | Required $\bar p$ at 100 ps per stage, extended | Time limit at $\bar p=50$%, minimal / extended | Time limit at $\bar p=70$%, extended |
|---|---:|---:|---:|---:|---:|---:|
| 0.80 eV | 5% | 1.20 | 9.81% | 33.6% | 1229 / **148 ps** | 197 ps |
| 0.80 eV | 10% | 2.53 | 20.71% | 70.8% | 424 / **65.1 ps** | 98.7 ps |
| 0.95 eV | 5% | 1.06 | 16.77% | 57.4% | 595 / 85.5 ps | 123 ps |
| 0.95 eV | 10% | 2.25 | 35.40% | Infeasible (requires 121%) | 124 / 22.1 ps | 47.7 ps |
| 1.05 eV | 5% | 1.06 | 28.98% | 99.1% | 218 / 36.8 ps | 65.1 ps |
| 1.05 eV | 10% | 2.23 | 61.17% | Infeasible (requires 209%) | Infeasible | 8.14 ps |

For 0.80 eV and $\bar p=50$%, each stage requires **$k_x\ge6.74\times10^9$ s⁻¹** at 5% loss and **$k_x\ge1.54\times10^{10}$ s⁻¹** at 10% loss. At 10% loss, fixing the first transfer at 100 ps requires a second transfer of at most 42 ps. Fixing the second transfer at 100 ps requires a first transfer of at most 28 ps.

With both stages at 100 ps, offsetting a 10% loss requires $k_M^0/k_{\rm cool}\ge7.28$, about 3.0 times the central value of 2.41. Holding the cooling rate at 1 ps⁻¹ gives a target of $k_M^0\ge7.28$ ps⁻¹. Holding the generation coefficient at 2.41 ps⁻¹ gives $k_{\rm cool}\le0.331$ ps⁻¹.

For 1.05 eV, a 5% loss and 100 ps per stage, the required 99.1% generation probability implies $k_M^0\approx1960$ ps⁻¹ at the central cooling rate. Faster generation alone cannot reach this target within the assumed range of 0.05–20 ps⁻¹. We therefore also consider changes in charge transfer and relative voltage loss.

For 0.80 eV and $\bar p=50$%, varying Auger, trion and trapping parameters gives extended-model time limits of 31–584 ps at 5% loss and 14–251 ps at 10% loss. Varying threshold, first-pair baseline and absorptance over the ranges in the preceding analysis gives a required product $x_{\ast}$ of 5.66–17.59% at 5% loss and 11.96–37.14% at 10% loss. These ranges describe separate sweeps of kinetic and spectral assumptions and carry no statistical confidence level. [Extraction times and rates](results/kinetics/break_even_targets.csv) · [Sensitivity to spectral inputs](results/kinetics/spectral_requirements.csv)

![Break-even curves for generation probability and extraction time](results/kinetics/kinetics_extraction_vs_generation.png)

## Sensitivity and materials development priorities

Starting from the central 0.80 eV calibration, we varied one parameter at a time. Each logarithmic elasticity gives the local percentage change in additional current for a 1% parameter increase. The response is nonlinear over the full range.

| Parameter varied | Logarithmic elasticity | Additional MEG current at the lower and upper limits (mA/cm²) |
|---|---:|---:|
| Transfer time per stage $1/k_x$ | −0.914 | 5.63 → 0.069 |
| MEG generation coefficient $k_M^0$ | +0.409 | 0.10 → 3.02 |
| Cooling rate $k_{\rm cool}$ | −0.409 | 2.69 → 0.84 |
| Trap capture rate $k_t$ | −0.388 | 2.76 → 0.72 |
| Trion loss lifetime $1/k_{A,I}$ | +0.329 | 0.77 → 2.14 |
| Neutral biexciton Auger lifetime $1/k_A$ | +0.197 | 1.28 → 2.04 |

![Map of materials development priorities](results/kinetics/kinetics_improvement_priorities.png)

1. **Increase the MEG current.** For the 0.80 eV device, reducing both transfer times from the central 100 ps to 50 ps increases additional current from 1.79 to 3.01 mA/cm². At 10% loss, the power change rises from −2.94% to **+1.88%**. Doubling the generation rate alone or halving the cooling rate alone gives about 2.28 mA/cm², insufficient to offset a 10% loss in this case. Doubling the neutral biexciton Auger lifetime adds about 0.20 mA/cm², compared with about 1.22 mA/cm² for faster extraction in both stages. [Intervention results](results/kinetics/priorities.csv)
2. **Prioritize generation if measurements confirm fast extraction.** For the 20 ps solution that reproduces the same 1.79 mA/cm², doubling the extraction rate adds 0.29 mA/cm² and doubling the generation rate adds 1.04 mA/cm². For the 100 ps solution the ranking reverses, with gains of 1.22 and 0.49 mA/cm², respectively. Measuring low-fluence TA in the film together with an acceptor-layer transfer signal or short-circuit transient photocurrent in the same stack would help determine the ranking. [Effects by rate combination](results/kinetics/calibrated_family.csv) · [Example of resolving acceptor-layer kinetics](https://pubmed.ncbi.nlm.nih.gov/22040524/)
3. **Treat voltage and FF as separate design targets for overall PCE.** The measured 0.80 eV cell has the highest $J_{\rm sc}$ of the three groups at 23.5 mA/cm², yet $V_{\rm oc}=0.08$ V and FF is 28%, giving a product of 22.4 mV. The 0.95 and 1.05 eV cells have products of 70.3 and 118.9 mV and PCEs of 1.61 and 2.52%. For the 0.80 eV device to reach 1.61% at 23.5 mA/cm² requires about 68.5 mV, roughly 3.1 times the measured product. At a fixed FF of 28%, this requires $V_{\rm oc}\approx0.245$ V. Improving short-circuit extra-pair collection alone gives no basis in this model for predicting lower leakage or less open-circuit recombination. Evaluate treatments aimed at suppressing ZnO tail states and PbSe traps directly with dark J–V, illumination-dependent $V_{\rm oc}$ and FF. If a treatment increases $V_{\rm oc}FF$ by the same fraction in both the MEG cell and its reference, absolute PCE rises while the relative loss $\delta$ stays constant. [Davis et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Control of ZnO tail states in another PbSe cell](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/aenm.201301544)

The figure ranks interventions by the change in power when each rate is doubled or each loss rate is halved separately. It excludes treatment difficulty and cost. For 0.80 eV, reducing the relative voltage–FF loss from 10% to 5% changes the power response from −2.94% to +2.46% at the same MEG current. For 1.05 eV at 10% loss, the power change remains negative for every individual intervention shown. [Priorities for all three gaps](results/kinetics/priorities.csv)

## Reproduction

```powershell
python -m meg_sim.kinetics
```

All 84 checks passed. They compare matrix-exponential solutions of the rate equations with branching probabilities and check total state probability, inversion for extraction times, calibrated AM1.5G current and convergence upon grid refinement from 0.25 to 0.125 nm. [Validation results](results/kinetics/validation.csv) · [Implementation](meg_sim/kinetics.py)
