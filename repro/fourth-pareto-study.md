# Pareto boundaries for combined improvements in the PCE gain from MEG

The [fourth-criterion analysis](fourth-condition-study.md) started from 112 designs for a 0.80 eV PbSe nanorod/ZnO cell that met three criteria in every one of 720 scenarios. This study varies five properties together across those designs. They are the initial MEG generation rate, the lifetime of the intermediate state associated with a positive trion, the second local transfer time, series resistance and forward loss. A design succeeds only if the same changes to the same design work in all 720 scenarios.

**Both independent and coupled changes can yield gains of +0.10 and +0.15 percentage points (pp), even when the cell retains only 80% of extra collection at maximum power. A gain of +0.20 pp depends strongly on retention and on how the material properties change together.** [Boundary table](results/fourth-pareto/boundary_summary.csv)

![Pareto boundaries for four targets for the PCE gain from MEG](results/fourth-pareto/pareto_boundaries.png)

## Evaluation method

The gain compares maximum power with MEG on and off for the same optics, material and junction, expressed as a difference in PCE. The [three original criteria](interface-architecture-study.md) require the exponential forward branch at the same internal voltage to fall to at most 50% of the untreated value, the effective second transfer time to stay at or below 50 ps, and the initial MEG generation probability to equal or exceed its untreated value. The 50 ps constraint applies at short circuit in the earlier kinetic model because lifetimes and transfer times under load remain unmeasured. Both MEG-on and MEG-off open-circuit voltages must also lie within the original circuit fit range.

The previous study specified retention after a 100 mV rise in internal junction voltage. Here **each design, scenario and intervention has an internal extra photocurrent source set to 100%, 90% or 80% of its short-circuit value at its own MEG-on maximum power point (MPP)**. The main model assumes a linear decline with internal voltage from short circuit. It leaves the primary source and initial generation independent of this decline. Retention refers to the internal extra source after the earlier series-resistance correction. The corresponding ratio of extra currents at the terminals can differ.

Let $u$ be internal voltage, $u_{sc}$ its value at terminal short circuit, $S_1$ and $X$ the primary and extra internal photocurrent sources at short circuit, $L(u)$ the forward and shunt losses, and $r$ the series-resistance coefficient. At the MPP with retention $\rho$, current density is $J=S_1+\rho X-L(u)$ and terminal voltage is $u-rJ$. The solver finds $d[(u-rJ)J]/du=0$, including the extra source slope $-X(1-\rho)/(u-u_{sc})$ at the MPP. It checks the short- and open-circuit boundaries again. An independent reoptimization with the existing J–V solver verifies the requested retention and power. [Calculation](meg_sim/fourth_pareto.py) · [Numerical checks](results/fourth-pareto/validation.csv)

| Property | Maximum change | Independent model |
| --- | ---: | --- |
| Initial MEG generation rate $k_M$ | +100% | Generation competes with fixed cooling and hot-carrier escape rates. The probability saturates. |
| Lifetime $\tau_+$ associated with the positive trion | +100% | Inverse effective decay rate after the first transfer. Separate defect trapping in PbSe stays fixed. |
| Second local transfer time | −40% | Shorten transfer from PbSe to the accepting state at fixed oxide escape time. |
| Series resistance $R_s$ | −60% | Reduce total series resistance, including the junction and oxide. |
| Forward-loss coefficient $D$ | −60% | Reduce the exponential component above each scenario's residual floor. |

The coupled model takes the same five nominal inputs and applies three physical hypotheses.

- **Contact coupling and hot-carrier escape.** Faster second injection also accelerates first injection slightly and increases hot-carrier escape, which competes with MEG. The baseline hot-escape rate is multiplied by the inverse fourth power of the fraction of nominal second local transfer time remaining. A longer trion lifetime is assumed to reduce wavefunction overlap, increasing local transfer time by 20% when the lifetime doubles. A weaker competing effect raises the neutral Auger rate by 25% when the generation rate doubles.
- **Defect activity and band tails.** A reduction in above-floor forward loss represents a common decrease in interface and film defect activity. Trapping, shunt losses and conventional charge losses fall as well. Where interface defects share the shallow band tail, useful injection paths also weaken. The model recalculates the primary photocurrent source.
- **Resistance of the graded region.** The resistance reduction affects the substrate and electrodes. The function-separated interface retains the extra series resistance of transport through its graded region. The grading dimensions and band-edge profile remain fixed.

The exponent of 4, the 20% transfer-time penalty for a longer lifetime and the 25% change in Auger rate are assumptions. Measurements on this junction do not establish their values. Comparing with independent changes in generation, shallow-tail transport and junction power conversion tests sensitivity to these couplings. [Earlier coupled analysis](fourth-condition-study.md) · [Measurements of ZnO band tails and photovoltage](https://doi.org/10.1002/aenm.201301544) · [Transfer through shallow band tails](https://doi.org/10.1039/C8NH00030A)

## Feasibility boundaries for four targets

The grid samples each change at 0%, 25%, 50%, 75% and 100% of its cap. For each model, architecture, retention and target, a feasible point is discarded if another feasible point requires no more change on any axis and less change on at least one. The remaining points form the [grid Pareto frontier](results/fourth-pareto/pareto_front.csv).

Each target column gives the smallest attainable value of the **largest normalized change** on that frontier. For example, 0.50 means that all changes can stay at or below half of their respective caps. This measure gives equal weight to the normalized changes. It does not estimate experimental cost. The last column gives the best minimum gain within the caps.

| Model and interface | MPP retention | +0.05 pp | +0.10 pp | +0.15 pp | +0.20 pp | Best minimum gain |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Independent, uniform | 100% | 0 | 0.25 | 0.75 | 1.00 | +0.24791 pp |
| Independent, uniform | 90% | 0 | 0.25 | 0.75 | 1.00 | +0.22278 pp |
| Independent, uniform | 80% | 0 | 0.50 | 0.75 | None | +0.19763 pp |
| Independent, function-separated | 100% | 0 | 0.25 | 0.75 | 1.00 | +0.24293 pp |
| Independent, function-separated | 90% | 0 | 0.50 | 0.75 | 1.00 | +0.21831 pp |
| Independent, function-separated | 80% | 0 | 0.50 | 0.75 | None | +0.19365 pp |
| Coupled, uniform | 100% | 0 | 0.25 | 0.75 | 1.00 | +0.22399 pp |
| Coupled, uniform | 90% | 0 | 0.50 | 0.75 | 1.00 | +0.20132 pp |
| Coupled, uniform | 80% | 0 | 0.50 | 1.00 | None | +0.17863 pp |
| Coupled, function-separated | 100% | 0 | 0.25 | 0.75 | 1.00 | +0.21893 pp |
| Coupled, function-separated | 90% | 0 | 0.50 | 0.75 | None | +0.19678 pp |
| Coupled, function-separated | 80% | 0 | 0.50 | 1.00 | None | +0.17461 pp |

A zero for +0.05 pp means at least one design needs no further change. All 8/8 uniform designs qualify at each retention. Among function-separated designs, 104/104, 100/104 and 88/104 qualify at 100%, 90% and 80% retention, respectively. At 90% retention the coupled uniform model has just two grid Pareto points for +0.20 pp, with a maximum margin of 0.00132 pp. The corresponding function-separated model falls short by 0.00322 pp. Assumptions about collection under load thus matter especially near the +0.20 pp boundary. [Boundaries by design](results/fourth-pareto/boundary_summary.csv)

The search first uses nine scenarios to bound the minimum gain over all 720 from above. If that bound falls short of the target, the full minimum must also fall short. The search reevaluates surviving candidates across all 720 scenarios. This procedure checks the feasibility of every reported grid Pareto point and the maximum grid gain. Its guarantees apply only to the tested grid and property caps. [Screening counts](results/fourth-pareto/screening.csv)

![Trade-offs among physical changes at 90% MPP retention](results/fourth-pareto/pareto_lever_tradeoffs.png)

### Feasible combinations between grid points

The refinement examined representative directions from the grid Pareto frontier and 496 points that apply equal normalized changes to selected subsets of the five properties. The search narrowed each successful direction using all 720 scenarios. The examples below keep the largest normalized change small among the directions examined. Global optimality over the continuous space remains open. Percentages are rounded for display. Use the full values in the [43 refined profiles](results/fourth-pareto/refined_profiles.csv) to reproduce the boundaries.

| Coupled design for +0.10 pp | MPP retention | Generation rate | Trion lifetime | Second local transfer time | Series resistance adjustment | Above-floor forward loss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform 868 | 100% | +17.6% | +17.6% | −7.0% | −10.5% | −10.5% |
| Uniform 868 | 90% | +26.9% | +26.9% | −10.7% | −16.1% | −16.1% |
| Uniform 868 | 80% | +37.9% | +37.9% | −15.1% | −22.7% | −22.7% |
| Function-separated 2888 | 100% | +20.1% | 0 | −8.1% | −12.1% | −12.1% |
| Function-separated 2888 | 90% | +28.3% | +28.3% | −11.3% | −17.0% | −17.0% |
| Function-separated 2888 | 80% | +39.4% | +39.4% | −15.8% | −23.7% | −23.7% |

The coupled-model table gives nominal inputs. At 90% retention, function-separated design 2888 has a maximum effective second transfer time of 48.15 ps and a maximum retained forward-loss fraction of 0.314. In the limiting scenario its trion lifetime is 385 ps and its total series resistance is 1.171 Ω·cm². The corresponding values for uniform design 868 are 26.29 ps, 0.379, 381 ps and 1.090 Ω·cm². The function-separated example has only about 1.85 ps of margin to the 50 ps limit. The nominal 11.3% reduction applies to local transfer, so its effect on overall transfer time differs. At 90% retention the largest normalized changes in the independent model are 0.248 for the uniform and 0.260 for the function-separated design. Coupling raises them to 0.269 and 0.283. [Effective properties after intervention](results/fourth-pareto/refined_profiles.csv)

Another option keeps the nominal contact speed and trion lifetime fixed. At 90% MPP retention, coupled function-separated design 1376 achieves a minimum gain of +0.10190 pp over all 720 scenarios with a 23% increase in generation rate and 27% reductions in the adjustable resistance and above-floor forward loss. With no intervention on trion lifetime, the effective second transfer time remains at or below 38.10 ps after accounting for coupled changes in trapping and band-tail transport. Distributing the improvements differently can leave more margin on other properties. [Alternative configuration](results/fourth-pareto/selected_stress.csv)

For +0.15 pp at 80% retention, the coupled examples for both architectures increase generation rate and trion lifetime by about 80–82% each, shorten the nominal second transfer time by about 32–33%, and reduce the two junction terms by about 48–49%. For +0.20 pp at 90% retention, the coupled uniform example approaches the caps with nearly twice the generation rate and reductions near 60% for both the above-floor forward loss and the adjustable resistance.

Where +0.20 pp remained out of reach, the calculation took the best grid design and combination, fixed four properties and extended only the generation-rate cap. At 80% retention, the required generation-rate multipliers were 2.04× / 2.10× for independent changes and 2.41× / 2.51× for coupled changes, in uniform / function-separated order. The coupled function-separated case at 90% retention required 2.05×. This one-dimensional extrapolation leaves open whether other combinations could reach the target with less generation. [Sensitivity beyond the caps](results/fourth-pareto/selected_stress.csv)

Replacing the linear bias curve with an exponential curve at the same MPP retention changed the gain by at most about 0.000015 pp in the tested +0.10 and +0.20 pp examples. Increasing the hot-escape coupling exponent from 4 to 8 had a much larger effect. At 90% retention the coupled uniform example for +0.20 pp fell to +0.18967 pp. Rechecking the three original criteria still left it short of the fourth. The exponent of 8 is a sensitivity test of the narrow margin near the boundary. It has no experimental calibration across lifetimes or voltages. [Bias curves and hot-carrier escape](results/fourth-pareto/selected_stress.csv)

## How strongly do measurements constrain the limiting scenario?

Scenario 253 sets the minimum gain for all 112 unchanged designs and for the selected designs in all 852 rows of the grid Pareto output. It combines a $2.9E_g$ threshold with a small MEG signal derived by subtracting a conventional IQE baseline of 1.0, fast reference collection, an early barrier, persistent forward loss, separate light and dark circuit fits through 0.40 V and complete overlap between defect and shallow-tail pathways. The extra short-circuit current of 1.139 mA/cm², the above-threshold absorbed photon equivalent of 7.072 mA/cm² and the assumed reference collection of 72.26% imply an untreated generation probability of 22.29%.

Davis measured a peak EQE of 122 ± 3% in the 0.80 eV group. IQE crosses 100% near $2.9E_g$. Relative to an IQE of about 75–80% at the first exciton peak, the authors estimated a multiplication threshold below $2.5E_g$. The $2.9E_g$ threshold and conventional IQE baseline of 1.0 define a conservative decomposition. The generation threshold and initial probability were not measured directly. Effective series resistance and exponential coefficients fitted to the original light and dark J–V curves also leave the treated values open. [Davis et al., Figs. 3 and 5](https://doi.org/10.1038/ncomms9259) · [Authors' dataset](https://doi.org/10.17863/CAM.69060) · [Calibration and assumptions](results/interface-map/calibrations.csv)

| Unchanged designs at 100% MPP retention | Best minimum, uniform (pp) | Best minimum, function-separated (pp) |
| --- | ---: | ---: |
| All 720 scenarios | +0.08032 | +0.07887 |
| Omit scenario 253 only | +0.08043 | +0.07897 |
| Omit the small-signal family with a $2.9E_g$ threshold | +0.08043 | +0.07897 |
| Omit the early-barrier family | +0.08964 | +0.08820 |
| Omit the family with persistent forward loss | +0.09325 | +0.09513 |
| Omit the two families with separate light and dark circuit fits | +0.09300 | +0.09256 |
| Omit the families calibrated with fast reference collection | +0.17425 | +0.16756 |

Removing scenario 253 leaves nearly the same lower bound because scenario 37 fits the same small signal of 1.139 mA/cm² at $2.5E_g$. A lower threshold admits more photons, but reproducing the same short-circuit signal then implies a lower generation probability. Omitting fast reference collection leaves calibrations with higher generation probabilities for that same signal, increasing the gain. The limiting behavior reflects both the measured short-circuit response and the unresolved combination of generation, collection and junction properties. Omitting families tests sensitivity to assumptions. None of these exclusions follows from an experimental rejection of the family. [Sensitivity by family](results/fourth-pareto/case_audit.csv)

## Experimental constraints and design implications

| Property | What published measurements constrain | Hypothetical range in this study |
| --- | --- | --- |
| Initial MEG, cooling and hot-carrier escape | Dispersed PbSe rods near 0.81 eV generated 1.17–1.47 pairs per absorbed photon under 3.1 eV excitation depending on shape. Cooling between specified levels in other rods took about 0.5 ps. Hot-electron transfer in PbSe quantum dots on TiO₂ took less than 50 fs. The solar-weighted initial probability and escape rate at this junction remain unknown. [Padilha et al.](https://doi.org/10.1021/nl304426y) · [Yan et al.](https://doi.org/10.1021/nn302739e) · [Tisdale et al.](https://doi.org/10.1126/science.1185509) | Up to 2× the initial generation rate, extending to 2.60× in the sensitivity analysis. Baseline cooling and hot-escape rates are calibration assumptions. |
| Trions and second transfer | A neutral biexciton lifetime of 434 ± 22 ps in dispersed 0.89 eV PbSe rods sets the scale for scenario 253. About 360 ps in electron-doped 0.76 eV PbSe quantum dots corresponds to a negative trion. Neither provides a direct value for the positive trion left after the first electron escapes in this cell or for effective second transfer. [Padilha et al.](https://doi.org/10.1021/nl304426y) · [Trions in PbSe quantum dots](https://doi.org/10.1038/srep02004) | Up to twice the baseline effective intermediate lifetime of 100–300 ps and up to a 40% reduction in second local transfer time. |
| Series resistance, forward loss and band tails | The circuit family starts from the light and dark J–V curves for Davis's untreated structure. Related experiments show a photovoltage response to Mg-induced shifts of the ZnO band tail in a PbSe quantum-dot system and a role for shallow states in injection in a PbS system. The original 1.29975 Ω·cm² is an effective fit for scenario 253. [Davis et al.](https://doi.org/10.1038/ncomms9259) · [Hoye et al.](https://doi.org/10.1002/aenm.201301544) · [Ding et al.](https://doi.org/10.1039/C8NH00030A) | Up to 60% reductions in the adjustable series resistance and above-floor forward loss. The fraction of shared shallow transport states and simultaneous improvement of the junction and electrodes are assumed. |
| Collection at maximum power | Davis measured EQE at short circuit. Spectral EQE measurements up to the MPP on a different ZnO/PbS quantum-dot cell showed reduced conventional charge collection. [Davis et al.](https://doi.org/10.1038/ncomms9259) · [Ouellette et al.](https://doi.org/10.1002/adfm.201908200) | MPP retention of 80–100% is hypothetical. |

**For +0.10 pp, sharing the improvement between initial generation and junction power conversion reduces the demands on second transfer and positive-trion lifetime.** Functional separation widened the range satisfying the original three criteria, but residual grading resistance and collection under load limit the margin for +0.20 pp.

Available short-circuit measurements leave the simultaneous response of generation, extraction, recombination and circuit properties underdetermined. The calculations identify combinations and operating points that control the fourth criterion. Passing all 720 scenarios establishes robustness within this finite model family. The 112 starting designs themselves come from a hypothetical extension of the earlier design space, and their physical feasibility remains unverified.

## Reproduction

From the directory containing `meg_sim/` and `requirements.txt`, run `python -m meg_sim.fourth_pareto` with the dependencies installed. On Windows with the dependencies installed for Python 3.14, the equivalent command is `py -3.14 -m meg_sim.fourth_pareto`. The inputs are the Davis J–V fits, the table of 720 scenarios and the interface architecture design table. [Source](meg_sim/fourth_pareto.py) · [Validation results](results/fourth-pareto/validation.csv)
