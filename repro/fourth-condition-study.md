# Residual PCE losses and a fourth criterion for 0.80 eV PbSe nanorod/ZnO cells

The [interface architecture study](interface-architecture-study.md) identified 8 uniform and 104 function-separated designs that met three criteria in all [720 model scenarios](results/interface-map/scenarios.csv). Each design halved exponential forward loss at the same internal voltage, kept the second transfer time at or below 50 ps, and maintained or increased the initial MEG generation probability relative to the untreated cell. This study keeps the same scenarios and adds a fourth criterion. Switching on MEG must increase power conversion efficiency (PCE) by **at least 0.10 percentage points (pp) in every scenario**. Each comparison fixes the optics, material and circuit, then finds the maximum power point (MPP) separately with and without MEG.

**None of the 112 designs met the fourth criterion.** The best minimum gains were +0.0803 pp for uniform interfaces and +0.0789 pp for function-separated interfaces. Even perfect two-stage collection raised these limits only to +0.09570 and +0.09524 pp with generation probability, primary photocurrent source and circuit held fixed. Second transfer and intermediate-state decay account for the largest kinetic losses. Eliminating them still leaves two constraints, the number of extra pairs generated and how much power the cell can deliver at its low operating voltage. [Operating points and upper bounds](results/fourth-condition/retention_sweep.csv)

![Sensitivity to collection at maximum power and PCE losses by kinetic process in the limiting scenario](results/fourth-condition/fourth_condition_robustness.png)

## Collection at short circuit and maximum power

Let $C_{sc}$ denote the short-circuit two-stage collection probability from the optical and kinetic models. To preserve the earlier short-circuit convention, the calculation converts the terminal-equivalent current back to an internal photocurrent source before adding the oxide series resistance. In the bias-independent limit, this reproduces the earlier minimum gain, limiting scenario and extra short-circuit current for all 112 designs.

Collection at maximum power has not been measured for this device. The sensitivity model applies $C(u)=C_{sc}[1-\beta(u-u_{sc})]$ only to the extra MEG source. Here $u$ is internal junction voltage and $u_{sc}$ is its value at terminal short circuit with MEG on. Values of $\beta=0,1,2$ V⁻¹ retain 100%, 90% and 80% of collection, respectively, after a 100 mV rise in internal voltage. The actual retention at the MPP follows from the voltage in each case. The primary photocurrent source and initial generation probability stay fixed while the MEG-on and MEG-off operating points are optimized separately. The second-transfer criterion retains its short-circuit definition. This sensitivity model cannot identify individual transfer times at maximum power. [Operating-point calculation](meg_sim/fourth_condition.py) · [All 720 cases for representative designs](results/fourth-condition/representative_720_cases.csv)

| Fixed design and assumed collection | Internal collection, short circuit / MPP | Extra terminal current, short circuit / under load | MEG gain in PCE |
| --- | ---: | ---: | ---: |
| Uniform 868, constant internal collection | 87.5% / 87.5% | 1.394 / 1.155 mA/cm² | +0.08032 pp |
| Uniform 868, 90% retained per 100 mV | 87.5% / 82.9% | 1.394 / 1.095 mA/cm² | +0.07608 pp |
| Function-separated 2888, constant internal collection | 82.9% / 82.9% | 1.300 / 1.077 mA/cm² | +0.07887 pp |
| Function-separated 2888, 90% retained per 100 mV | 82.9% / 78.2% | 1.300 / 1.017 mA/cm² | +0.07442 pp |

Scenario 253 limits both designs. The extra current under load is the MEG-on current at its MPP minus the MEG-off current at **the same terminal voltage**. Even with constant internal collection, the extra current reaching the terminals falls by about 17% relative to short circuit. The current increment increases both the internal voltage drop across the series resistance and the exponential forward current. In the 90% sensitivity case, internal collection also falls.

Davis measured EQE at short circuit. Varying the white background light leaves MEG collection at maximum power undetermined. Measurements from short circuit to maximum power in ZnO/PbS quantum-dot cells show reduced conventional charge collection under forward bias. In lateral PbSe quantum-dot photoconductors, collection depends on the ligand even when the initial multiplication yield is nearly constant over the tested field range. The 90% and 80% cases are assumptions for the target junction. [Davis et al.](https://doi.org/10.1038/ncomms9259) · [Ouellette et al.](https://doi.org/10.1002/adfm.201908200) · [Gao et al.](https://doi.org/10.1038/ncomms9185)

| Retention after a 100 mV internal rise | Best minimum, uniform | Best minimum, function-separated | Upper bound at perfect short-circuit collection, uniform / function-separated |
| --- | ---: | ---: | ---: |
| 100% | +0.08032 pp | +0.07887 pp | +0.09570 / +0.09524 pp |
| 90% | +0.07608 pp | +0.07442 pp | +0.09033 / +0.08985 pp |
| 80% | +0.07186 pp | +0.07022 pp | +0.08501 / +0.08450 pp |

Each entry takes the minimum over 720 scenarios for each design, then maximizes across designs within the architecture. The last column repeats the entire minimization with ideal short-circuit collection. These upper bounds fix generation, the primary photocurrent source and the circuit. All outputs stay within the fitted voltage ranges. With 100% generation as well and no bias-induced loss of collection, the photon budget allows +0.4233 / +0.4209 pp. The assumed combination of generation, collection and junction power conversion therefore explains the shortfall. [Bounds for individual designs](results/fourth-condition/retention_sweep.csv)

## Where extra pairs are lost and how much power reaches the terminals

Scenario 253 originally limited all 112 designs. It combines a $2.9E_g$ threshold, a small extra short-circuit EQE component, an early barrier, a junction with persistent forward loss, the 0.40 V fit and a shared shallow band tail. Absorbed photons above threshold correspond to 7.07 mA/cm². The modeled post-treatment initial generation probability is 22.52%, giving about 1.59 mA/cm² in extra pairs before collection. [Scenario 253](results/interface-map/scenarios.csv) · [Calibrated optical quantities](results/interface-map/calibrations.csv)

| Source of collection loss | PCE equivalent, uniform 868 | PCE equivalent, function-separated 2888 |
| --- | ---: | ---: |
| Finite first transfer time | 0.00170 pp | 0.00190 pp |
| Finite second transfer time | 0.00409 pp | 0.00610 pp |
| Neutral biexciton Auger decay | 0.00146 pp | 0.00164 pp |
| Intermediate-state decay after the first transfer | 0.00374 pp | 0.00556 pp |
| Trapping in PbSe | 0.00054 pp | 0.00071 pp |
| Trapping in the oxide | 0 | 0.00006 pp |
| Back transfer to PbSe | 0 | 0.00039 pp |
| Total collection loss | 0.01152 pp | 0.01637 pp |

The calculation averages each process's marginal effect over all orders of removal, then scales the shares of two-stage collection loss by the PCE difference between modeled and ideal collection. Second transfer and intermediate-state decay compete directly. Adding the gains from removing each in isolation would double count their shared effect.

Tracking where the initial biexcitons actually decay gives intermediate-state losses of 7.94% and 11.59% and first-stage neutral Auger losses of 3.32% and 3.85%. In the function-separated example, oxide trapping accounts for 0.061% across both stages. Back transfer increases residence time in PbSe. No decay is assigned to the return event itself. The uniform model has no explicit oxide residence state. [Limiting cases and loss attribution for all 112 designs](results/fourth-condition/limiting_cases.csv)

A separate decomposition of $\Delta(J_{sc}V_{oc}FF)$ assigns +0.05467, +0.02529 and +0.00037 pp to $J_{sc}$, $V_{oc}$ and FF for uniform design 868. The corresponding contributions for function-separated design 2888 are +0.05411, +0.02433 and +0.00044 pp. These values describe how MEG changes the terminal quantities. The circuit scenarios below test the effect of the existing FF near 0.31 and MPP voltages of only 70–74 mV. [Terminal contributions](results/fourth-condition/limiting_cases.csv)

The same attribution covers every design–scenario pair that missed the fourth criterion at each collection sensitivity. With constant internal collection, 522 uniform and 10,369 function-separated pairs fell short. Perfect collection alone brought 278 and 3,062 of them, respectively, up to the target. At 80% retention per 100 mV, only 227 of 878 and 2,760 of 14,175 failures recovered. At least one scenario still failed for every design. [Loss distributions across all failures](results/fourth-condition/all_failure_attribution.csv)

## Improvements that preserve the first three criteria

Each test applies a common improvement to one fixed design across all 720 scenarios. For each of 17 interventions, the search samples five points from the original state to the specified maximum improvement and bisects the interval where all criteria first hold together. Each trial solves for short circuit and maximum power again, then rechecks forward loss, second transfer, initial generation and the fitted voltage range. The table reports the smallest improvement for each architecture. Different interventions can select different designs. [Inverse calculations by intervention and design](results/fourth-condition/inverse_interventions.csv) · [Counts of successful designs](results/fourth-condition/inverse_summary.csv)

| Intervention | Constant collection, uniform / function-separated | 90% per 100 mV, uniform / function-separated | 80% per 100 mV, uniform / function-separated |
| --- | ---: | ---: | ---: |
| Multiply initial MEG generation rate $k_M$ at fixed cooling and hot-carrier escape | **1.34× / 1.37×** | 1.44× / 1.49× | 1.57× / 1.62× |
| Reduce total series resistance $R_s$ | 47.8% / 52.3% | 62.3% / 67.0% | 79.6% / 83.1% |
| Reduce the part of the forward coefficient above its residual floor | 43.5% / 48.2% | 55.4% / 60.1% | 69.1% / 72.0% |
| Reduce total series resistance and the above-floor forward coefficient by the same fraction | **24.3% / 26.9% each** | 31.9% / 34.8% each | 41.4% / 43.8% each |

Changing only the generation rate yields a solution for all 8 uniform and 104 function-separated designs at each sensitivity. At the minimum improvements above, the limiting scenario's initial generation probability rises from 22.52% to 27.99% / 28.50% for constant collection, 29.54% / 30.20% at 90% retention and 31.27% / 31.99% at 80%. Saturation makes the probability multiplier smaller than the rate multiplier. With initial generation fixed, even the best case with bias-independent collection would require 104.46% / 104.96% short-circuit collection. [Inverse generation and collection calculations](results/fourth-condition/retention_sweep.csv) · [Pass counts by intervention](results/fourth-condition/inverse_summary.csv)

Operating voltage and FF follow from changes to the forward branch and resistances. With constant internal collection, the joint improvement in the limiting scenario for uniform design 868 lowers $R_s$ from 1.300 to 0.984 Ω·cm², raises MEG-on $V_{oc}$ from 128.3 to 139.0 mV and increases FF from 0.309 to 0.329. For function-separated design 1376, $R_s$ falls from 1.355 to 0.990 Ω·cm², $V_{oc}$ rises from 129.1 to 140.9 mV and FF increases from 0.309 to 0.331. The maximum forward-loss fractions under the original halving criterion fall to 35.2% and 32.8%, respectively.

A separate arithmetic diagnostic adds the same increment to one terminal quantity with MEG on and off, holding the others fixed. Original designs 868 and 2888 would need +45.4 / +51.5 mV from voltage alone or +0.076 / +0.084 from FF alone. This calculation leaves the physical feasibility of independent voltage and FF control open. [Material thresholds and terminal quantities](results/fourth-condition/inverse_interventions.csv) · [Arithmetic diagnostic](results/fourth-condition/limiting_cases.csv)

### Independent and coupled changes

- **Second transfer and intermediate lifetime.** The two processes compete, so making one ideal reduces the benefit of improving the other. With constant internal collection, instantaneous local second transfer yields best minimum gains of +0.09191 / +0.09092 pp. Eliminating intermediate decay yields +0.08997 / +0.08984 pp. Removing oxide trapping or back transfer individually yields +0.07893 or +0.08001 pp for the function-separated architecture. Eliminating shunt leakage gives +0.08448 / +0.08326 pp. [Bounds from idealized changes](results/fourth-condition/inverse_summary.csv)
- **Contact coupling and hot electrons.** Faster first and second local transfers also increase hot-carrier escape in the generation model. A hypothetical intervention cuts both pre-barrier times to 1/4 and reduces the hot-escape coefficient by the same factor to maintain the escape rate. Including the change in the primary photocurrent source gives best minimum gains of +0.09321 / +0.09113 pp. Improving generation through the contact would require another independently adjustable property. [Contact sensitivity](results/fourth-condition/inverse_summary.csv)
- **Defects, band tails and grading.** Reducing interface activity alone by 25% also changes transfer when the shallow band tail is shared. Only 4/8 uniform and 88/104 function-separated designs then retain the three criteria across all 720 scenarios. A 25% reduction in both film and interface activity yields best minimum gains of +0.08792 / +0.08605 pp among designs retaining all three criteria. Narrowing the graded region by 25% preserves those criteria in 98/104 function-separated designs. A thinner barrier can accelerate escape while weakening protection against recombination. [Coupled material changes](results/fourth-condition/linked_alternatives.csv)

## Experimental evidence and hypothetical improvements

| Property | Evidence from primary studies | Assumptions in these calculations |
| --- | --- | --- |
| Neutral Auger decay and intermediate state | Neutral biexciton lifetimes in dispersed PbSe nanorods are about 220–434 ps. An estimate for negative trions in electron-doped 0.76 eV PbSe quantum dots is about 360 ps. The positive trion left after the first electron transfer in the target device has a different charge state. [Padilha et al.](https://doi.org/10.1021/nl304426y) · [Chemical doping of PbSe quantum dots](https://doi.org/10.1038/srep02004) | The model retains 220–434 ps for neutral biexcitons and 100–300 ps for the intermediate state. Its effective decay rate can include Auger decay. Infinite lifetime and instantaneous transfer test limiting cases. |
| Trapping, back transfer and collection under load | Deep-trap occupation in operating PbS quantum-dot cells lasts about 0.1–10 ns. Experiments show bidirectional electron transfer at ZnO/PbS contacts and reduced collection under load in related cells. [Bakulin et al.](https://doi.org/10.1021/nn403190s) · [Bidirectional transfer at ZnO contacts](https://doi.org/10.1038/ncomms3272) · [Ouellette et al.](https://doi.org/10.1002/adfm.201908200) | Oxide trapping, back transfer and 80–100% retention of MEG collection per 100 mV are assumptions. The ranking of loss processes depends on the adopted ranges of trapping and back-transfer rates. |
| MEG generation and circuit improvements | Ligand treatments can raise or lower the initial MEG yield in related PbSe quantum dots. Mg doping shifted the oxide band edge and increased $V_{oc}$ in PbSe quantum-dot cells with a different gap. [Beard et al.](https://doi.org/10.1021/nl803600v) · [Hoye et al.](https://doi.org/10.1002/aenm.201301544) | Generation-rate multipliers and reductions in the forward branch and total series resistance are independent hypothetical changes. Their simultaneous realization on the same 0.80 eV junction while preserving the first three criteria remains unverified. |

With the modeled properties, **competition between second transfer and intermediate decay limits collection, while finite generation and low electrical conversion further limit power**. Functional separation expanded the range of designs meeting the first three criteria. Testing the fourth requires measurements of extra MEG current at short circuit and maximum power on the same junction, linked to transient responses on the donor and oxide sides. The sensitivity analysis leaves the voltage dependence of primary collection and individual rates undetermined. Actual collection under load could lie outside the modeled range.

## Reproduction

From the directory containing `meg_sim/` and `requirements.txt`, run `python -m meg_sim.fourth_condition` with the dependencies installed. On Windows with the dependencies installed for Python 3.14, the equivalent command is `py -3.14 -m meg_sim.fourth_condition`. It uses the Davis fits and the design table from `meg_sim.interface_architecture`. [Source code](meg_sim/fourth_condition.py) · [Numerical checks](results/fourth-condition/validation.csv)
