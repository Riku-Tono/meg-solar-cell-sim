# Joint generation, extraction and junction targets for a 0.80 eV PbSe nanorod solar cell

The best 0.80 eV cell reported by Davis et al. reached a measured power conversion efficiency (PCE) of **0.54%**. Holding junction performance $C=V_{\rm oc}FF$ at the product of the reported voltage and fill factor, **22.4 mV**, limits the central model to **0.760%** even with ideal multiple exciton generation (MEG) and extraction. We use the **1.61%** and **2.52%** efficiencies that Davis et al. measured at other band gaps as design targets for the 0.80 eV cell. At 70% generation and 50 ps per extraction step, the two targets require **62.1 / 97.2 mV** in the independent model and **60.5 / 93.9 mV** in the central model that couples trapping to junction losses. Meeting the targets across the full set of spectral, kinetic and circuit assumptions requires **75.3 / 117.8 mV**, respectively. [Davis et al., Figure 2 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Numerical thresholds](results/three-axis/junction_requirements.csv)

## Target regions

![PCE target regions in the independent and coupled models](results/three-axis/target_regions.png)

The horizontal axis gives the mean probability $\bar p$ that a photon absorbed at or above the MEG threshold generates an extra pair. The vertical axis gives the time constant $\tau$ for **each** of two local charge-transfer steps, assumed equal. Each column shows a slice at a fixed value of the actual terminal quantity $C=V_{\rm oc}FF$. The region to the right of a boundary meets that target. Color indicates the higher target attained. Dashed lines show the central conditions, while solid lines and darker shading identify regions that pass every scenario. A fully shaded panel with no boundary line meets the target throughout. Diamonds mark the earlier model calibrated to integrated current at 50.05% generation and 100 ps per step. The 70.3 and 118.9 mV slices project junction performance measured at other gaps. [Three-dimensional boundaries](results/three-axis/target_surfaces.csv) · [Values for selected slices](results/three-axis/target_examples.csv)

| Target PCE | Generation and $C$ | Maximum time, independent | Maximum time, coupled | Maximum time, all scenarios |
| --- | --- | ---: | ---: | ---: |
| 1.61% | 70%, 60.0 mV | 34.3 ps | 45.4 ps | Unattainable |
| 1.61% | 70%, 70.3 mV | 198.5 ps | 277.4 ps | 14.5 ps |
| 2.52% | 70%, 95.0 mV | 39.1 ps | 57.2 ps | Unattainable |
| 2.52% | 70%, 118.9 mV | No limit | No limit | 59.3 ps |

All times are per step. “Unattainable” means that even instantaneous extraction at the specified generation probability fails in at least one scenario. “No limit” means that the central first-pair current alone exceeds the target. For example, 70% generation, 50 ps per step and 95 mV meet the 2.52% target in the central coupled model. The independent model and the criterion requiring success in every scenario both fall short. [Extraction time limits](results/three-axis/target_examples.csv)

## Connecting the models

At a nominal irradiance of 100 mW/cm², PCE in percent equals $J_{\rm sc}[\mathrm{mA/cm^2}]\thinspace C[\mathrm V]$. We apply this convention to the rounded quantities in Table 1 of Davis et al. The optical inputs are the authors' published spectra and ASTM G173-03. With an MEG threshold of $2.50E_g$ and a first-pair reference internal quantum efficiency (IQE) of 0.90, counting one elementary charge per photon absorbed above threshold gives $J_A=12.238$ mA/cm². The estimated excess current from the measured spectrum is $\Delta J_\mathrm{ref}=1.790$ mA/cm². Using the best cell's $J_\mathrm{ref}=23.5$ mA/cm² as the reference gives an ordinary current $J_0=J_\mathrm{ref}-\Delta J_\mathrm{ref}=21.710$ mA/cm². The spectral series represents a different sample and yields an ordinary current of 22.807 mA/cm². [Spectral analysis](materials-study.md) · [Kinetic model](kinetics-study.md) · [AM1.5G reference spectrum](https://www.nlr.gov/grid/solar-resource/spectra-am1.5)

$$
\begin{aligned}
J_{\rm sc} &= J_0+J_A\bar p\thinspace c_2, \\
c_2(\tau,s) &= \frac{1}{[1+\tau(k_A+k_{t,\rm loss}(s))][1+\tau(k_{A,I}+k_{t,\rm loss}(s))]}.
\end{aligned}
$$

- **Independent model.** The central neutral biexciton and trion lifetimes are 300 and 150 ps, respectively. The effective trap loss rate is $0.00357$ ps⁻¹. We set $C$ independently and solve $C=T/J_{\rm sc}$ for the boundary of target $T$. The central reference uses $c_2=0.2923$ at 100 ps per step and $\bar p=0.50046$ calibrated to the excess spectral current.
- **Coupled model.** A common factor $s$ scales the illuminated loss curve of the `split_junction` circuit fitted to the 0.80 eV light and dark J–V data. We hold the series resistance and exponential slopes fixed and calibrate the scale so that $s=1$ reproduces the reference $J_{\rm sc}$ and $C$. In the central case the effective kinetic trap loss also scales as $s^{0.5}$. We specify the terminal short-circuit current first, solve for the corresponding internal photocurrent source and use the circuit to calculate $V_{\rm oc}$ and FF. Changes in extraction then affect $C$ through short-circuit current, while changes in junction losses affect extra-pair collection. The exponent 0.5 is an unmeasured design assumption. Steady-state J–V data cannot uniquely identify the loss components or time constants in the circuit fit. [Light and dark J–V analysis and identifiability](davis-jv-study.md)

We express both boundaries in the same terminal coordinates. Given $C$ and $T$, calculate $J^{\ast}=T/C$, fix the circuit current at $J^{\ast}$ and solve for the scale $s^{\ast}$ that reproduces $C$. The required probability is then $(J^{\ast}-J_0)/(J_A c_2(\tau,s^{\ast}))$. At a given actual $C$, the boundaries differ because shared trapping changes $J_{\rm sc}$. Within each scenario we hold first-pair current $J_0$ and absorption fixed and assume unit external collection after local transfer. The model allows at most one extra pair and has no separate voltage dependence for MEG collection near maximum power. [Implementation](meg_sim/three_axis.py)

## Individual and combined improvements

The three variables are extra-pair generation probability (A), extraction speed (B) and terminal junction performance (C).

| Intervention | Independent PCE | Coupled PCE |
| --- | ---: | ---: |
| Reference at 50.05% generation, 100 ps per step, 22.4 mV | 0.526% | 0.526% |
| A only, 100% generation, 100 ps per step, 22.4 mV | 0.566% | 0.565% |
| B only, 50.05% generation, instantaneous extraction, 22.4 mV | 0.623% | 0.623% |
| Ideal A and B, 100% generation, instantaneous extraction, 22.4 mV | 0.760% | 0.760% |
| Set only C to 70.3 mV, 50.05% generation, 100 ps per step | 1.652% | 1.692% |
| Set only C to 118.9 mV, 50.05% generation, 100 ps per step | 2.794% | 2.883% |

The reference PCE of 0.526% comes from multiplying the rounded components in Table 1. The paper reports 0.54%. Increasing C in the coupled model reduces collection losses from trapping even at the same local transfer **time**. Alternatively, if we hold the circuit losses at their baseline values and allow C to rise with current, idealizing A alone, B alone or both yields 0.593%, 0.692% and 0.947%, respectively. In the central independent model, changing C alone requires 68.5 and 107.2 mV to meet the two targets. Even ideal A and B at fixed optical inputs still require 47.4 and 74.2 mV. [Individual interventions](results/three-axis/single_axis_limits.csv) · [Minimum junction performance](results/three-axis/junction_requirements.csv)

| C at 70% generation and 50 ps per step | Independent PCE | Coupled PCE | Gain above the sum of individual gains, independent / coupled |
| --- | ---: | ---: | ---: |
| 65 mV | 1.685% | 1.732% | +0.114 / +0.128 percentage points |
| 100 mV | 2.592% | 2.687% | +0.199 / +0.225 percentage points |

We calculate the excess gain by subtracting the three individual gains from the gain achieved by changing all three variables together, each relative to the same baseline. Even in the independent model, a larger C multiplies the current gained through the product of generation and collection. At 100 mV, subtracting the pairwise interactions as well leaves a pure three-way interaction of about +0.038 percentage points in both models. Both designs in the table fall below the respective thresholds for success across all scenarios. [Eight intervention combinations](results/three-axis/interventions.csv) · [Interaction breakdown](results/three-axis/interactions.csv)

## Experimental constraints and scope of the predictions

![Spectral calibration curves and projections of measured Davis cell performance](results/three-axis/empirical_constraints.png)

| Evidence | Scope |
| --- | --- |
| **Projections from measurements** | The best 0.80 eV cell had $J_{\rm sc}=23.5$ mA/cm², $V_{\rm oc}=0.08$ V, FF of 28% and $C=22.4$ mV. PCHIP interpolation of the authors' published mean J–V curve yields $C=22.62$ mV and 0.534% PCE. Combining measured external quantum efficiency (EQE) with a PbSe absorption model and a non-MEG baseline gives $\bar p c_2$ of 14.63% centrally and about 5.6–36.1% across optical scenarios. Different pairs of $\bar p$ and $\tau$ can satisfy the same calibration curve. We found no region in which all three variables were measured together on the same 0.80 eV cell. [Davis et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Authors' data](https://doi.org/10.17863/CAM.69060) |
| **Conditional predictions informed by comparisons with related materials** | The 0.95 and 1.05 eV Davis cells had $C=70.3$ and 118.9 mV. In a different PbSe nanorod/quantum-dot bilayer architecture, a ligand change raised $C$ from 87.6 to 145.2 mV and $J_{\rm sc}$ from 7.07 to 12.41 mA/cm². With another ligand change, $J_{\rm sc}$ rose to 15.52 mA/cm² while $C$ fell to 108.9 mV. A mixed cell combining 0.97 eV rods with 1.0 eV quantum dots reached 4.09% PCE. These examples show that high C is possible in this material system. Whether the 0.80 eV cell can sustain its current, generation and extraction at those values remains unresolved. [Davis et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Kolay et al., bilayer cells, Table 2](https://doi.org/10.1002/admi.202500127) · [Kolay & Asil, mixed cells](https://doi.org/10.1016/j.mtcomm.2023.106064) |
| **Extrapolations** | Every target region above the measured junction performance of the 0.80 eV cell requires extrapolation at that gap. Values above 118.9 mV (the highest comparator in the Davis architecture), two-step extraction in a few ps per step, 100% generation and instantaneous extraction are strong extrapolations or ideal limits. Under the central spectrum and $k_M^0/k_{\rm cool}\le80$, the upper limit of $\bar p$ is 94.2%. This limit depends on the assumed rate range. A large reduction in electrical loss extrapolates the intervention even when the J–V voltage remains inside the fit window. [Kinetic ranges](kinetics-study.md) · [J–V fit windows](davis-jv-study.md) |

Related materials give some context for the time scales. Reported neutral biexciton Auger lifetimes in solution-phase PbSe nanorods are 220 ps and 434 ± 22 ps. One-sided electron injection at a PbSe quantum-dot/SnO₂ interface takes about 100–1000 ps, and a different molecularly bridged interface gives 40 ± 10 ps. None of these values measures the individual local extraction steps in the completed 0.80 eV cell. At 70.3 mV and 70% generation, reaching 1.61% in every scenario requires 14.5 ps per step, a substantial increase in speed. At 118.9 mV and 70% generation, the corresponding limit of 59.3 ps per step for 2.52% is closer to the time scales of related interfaces. Achieving both steps at that speed in the same junction remains unverified. [Padilha et al., lifetimes](https://doi.org/10.1021/nl304426y) · [Cánovas et al., electron injection](https://pubmed.ncbi.nlm.nih.gov/22040524/) · [Pijpers, dissertation, Chapter 6](https://pure.uva.nl/ws/files/792848/76684_10.pdf)

The kinetic model reproduces the integrated current but misses some spectral features. For the 0.80 eV cell at 2.3 eV excitation, it predicts 0.139 extra pairs collected per absorbed photon against an estimate of zero. At 3.0 eV, it predicts 0.219 against an estimate of 0.485. The Davis peak EQE of 122% is a wavelength-specific terminal measurement and does not directly give the generation probability averaged over AM1.5G. In the central coupled model, boundaries with $0\lt \bar p_{\min}\le1$ have $V_{\rm oc}$ of 0.150–0.256 V, within the 0.40 V upper limit of the main fit window. These voltages belong to hypothetical cells with modified losses. [Model and spectral comparison](results/kinetics/spectral_check.csv) · [Davis et al., Figures 4 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) · [Circuit quantities at the target boundaries](results/three-axis/target_surfaces.csv)

## Regions that meet the targets across all scenarios

| Generation and extraction | C for 1.61%, central independent / central coupled / all scenarios | C for 2.52%, central independent / central coupled / all scenarios |
| --- | ---: | ---: |
| 50%, 100 ps per step | 68.5 / 67.0 / **78.3** mV | 107.2 / 104.1 / **122.5** mV |
| 70%, 50 ps per step | 62.1 / 60.5 / **75.3** mV | 97.2 / 93.9 / **117.8** mV |
| 70%, 10 ps per step | 55.6 / 55.1 / **68.7** mV | 87.0 / 85.9 / **107.5** mV |

For each candidate we kept $J_A$ and $\Delta J_\mathrm{ref}$ paired across 27 combinations of MEG threshold ($2.00/2.50/2.90E_g$), baseline IQE ($0.80/0.90/1.00$) and three absorption corrections. The kinetic sensitivity ranges were 100–800 ps for the neutral biexciton lifetime, 30–300 ps for the trion lifetime, 0–0.020 ps⁻¹ for trap capture and 50–10,000 ps each for detrapping and trap recombination. Collection varies monotonically with each loss rate, so the least favorable endpoints determine the boundary that covers the entire range. For the coupled model we tested two circuits (standard and separate light/dark junctions), two fit windows and coupling exponents of 0, 0.5 and 1. Including zero coupling makes the all-scenario boundaries identical for the two models here. Each MEG threshold defines its own average generation probability. [All-scenario boundaries](results/three-axis/target_surfaces.csv) · [Kinetic settings](kinetics-study.md)

The sign of the coupling also matters. A separate stress test under otherwise central conditions used an exponent of −0.5, causing trap losses to rise as junction losses fell. We capped the trap loss at the upper bound of the range above. At 70% generation and 50 ps per step, the required C rises to **65.5 / 106.7 mV**. The robust region guarantees performance only within the specified parameter set. It provides neither a confidence interval for a population of samples nor a guarantee when treatment also changes the ordinary photocurrent. [Reverse-coupling stress test](results/three-axis/junction_requirements.csv)

## When the priority switches between generation and extraction

![Priority crossover for equal fractional improvements](results/three-axis/priority_reversal.png)

We compare the fractional PCE response to equal, infinitesimal fractional increases in $\bar p$, extraction speed $1/\tau$ and terminal $C$. Let the total loss rates for the two steps be $a=k_A+k_{t,\rm loss}$ and $b=k_{A,I}+k_{t,\rm loss}$. The elasticity of collection with respect to extraction speed is $h=\tau a/(1+\tau a)+\tau b/(1+\tau b)$. Generation and extraction have equal priority at $h=1$, or $\tau^{\ast}=1/\sqrt{ab}$. **Generation gives the larger benefit at shorter times, and extraction at longer times.** The central independent crossover is 118.9 ps per step. In the central coupled model at the reference current of 23.5 mA/cm², the crossover moves through about 119, 167 and 186 ps per step as C rises through 22.4, 70.3 and 118.9 mV. The CSV also gives boundaries evaluated at the actual currents. Across the kinetic scenarios the crossover ranges from about 25 to 490 ps per step. [Boundaries and sensitivities](results/three-axis/priority_reversal.csv)

In the independent model let $w=\Delta J/J_{\rm sc}$ denote the MEG share of current. The PCE elasticities for A, B and C are $w,wh,1$, respectively. Across all optical scenarios $w\lt 0.5$, and $h\lt 2$. With nonnegative coupling, circuit feedback at fixed actual C reduces the elasticities for A and B by the same factor. Improving C also improves collection, so its elasticity is at least 1. C therefore retains first priority in this comparison. Only A and B exchange places. The separate kinetic analysis doubled the microscopic MEG rate constant. Saturation of generation probability changes the size of the resulting improvement. [Kinetic interventions](results/kinetics/priorities.csv) · [Priority calculation](meg_sim/three_axis.py)

## In plain language

A high-energy photon can sometimes create two pairs of charge carriers in this solar cell. A describes how often the extra pair forms, and B describes how quickly the cell gets it out before it disappears. C describes how well the cell's voltage and circuit turn the collected current into useful power. The Davis 0.80 eV cell delivered a large current at low voltage, so it produced little power. Even perfect A and B gave only 0.76% efficiency in the calculation. Improving voltage and circuit performance raises C and lets the extra current from A and B contribute more toward the target.

## Reproducing the analysis

Run these commands in the directory containing `requirements.txt` and `meg_sim/`. The analysis uses the bundled circuit-fit CSV. To regenerate that input, run `python -m meg_sim.davis_jv` after installing the dependencies and before running `three_axis`.

```powershell
python -m pip install -r requirements.txt
python -m meg_sim.three_axis
```

The 11 checks include short-circuit calibration, the circuit reference point, inverse and forward calculations at target boundaries, the zero-coupling limit and monotonicity. In the boundary tables, `p_min=inf` marks a required current above the photocurrent limit. Finite probabilities greater than 1 also indicate unattainable targets. For the maximum extraction time, `nan` means the target is unattainable at the specified probability and `inf` means no time limit applies. [Validation results](results/three-axis/validation.csv)
