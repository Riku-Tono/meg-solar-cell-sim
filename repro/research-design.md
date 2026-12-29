# Research design for single-junction solar cells with multiple exciton generation

How much loss in voltage or fill factor can the current from additional electron–hole pairs offset under AM1.5G sunlight? The first step establishes the radiative limits. The second uses device measurements of absorption, charge collection and current–voltage characteristics to locate the efficiency break-even point against a conventional cell. Lead selenide (PbSe) provides the calibration data. A mixed Pb–Sn perovskite is a candidate for an independent test.

## Benchmarks from the literature

| Study | Evidence and use in the model |
| --- | --- |
| Shockley & Queisser (1961), Rühle (2016) | Radiative limit for a conventional cell. Rühle's tables for AM1.5G, 298.15 K and emission from both faces provide checks on peak efficiency, optimal gap and current–voltage characteristics. [Shockley & Queisser](https://doi.org/10.1063/1.1736034) · [Rühle](https://doi.org/10.1016/j.solener.2016.02.015) |
| Hanna & Nozik (2006) | Under one-sun AM1.5G with each gap optimized separately, the conventional cell reaches 33.7% efficiency and ideal MEG reaches 44.4%. An earlier report from the same group gives about 42.0% with generation limited to two pairs. [2006 paper](https://research-hub.nlr.gov/en/publications/solar-conversion-efficiency-of-photovoltaic-and-photoelectrolysis-2/) · [2005 report, Fig. 2](https://digital.library.unt.edu/ark:/67531/metadc891558/m2/1/high_res_d/882797.pdf) |
| Semonin et al. (2011) | A PbSe quantum-dot cell with an antireflection coating and $E_g\approx0.72$ eV reached a peak EQE of $114\pm1$% and an estimated IQE of about 130%. With a baseline IQE of 85%, the authors attributed about 4% of total AM1.5G photocurrent (about 1 mA/cm²) to MEG. The extrapolated IQE threshold of $(2.61\pm0.03)E_g$ is a fit. A separate 0.98 eV cell achieved the highest PCE of 4.5%. [Paper, Figs. 1–3](https://bdt.semi.ac.cn/download/0.95155851241439.pdf) |
| Davis et al. (2015) | The 0.80 eV group of PbSe nanorod cells reached a peak EQE of $122\pm3$%. The best cell at this gap delivered 23.5 mA/cm² at short circuit, 0.08 V at open circuit, 28% FF and 0.54% PCE. The authors estimated a 5.8% to 12.5% increase in AM1.5G short-circuit current, depending on the assumed IQE without MEG. The analysis tracks the group's EQE statistics separately from the best cell's current–voltage data. [Paper, Table 1 and Figs. 3–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/) |
| Gao et al. (2015), Spoor et al. (2019) | Gao measured a $170\pm10$ ps biexciton Auger decay component in a biased PbSe quantum-dot film. Spoor used generation yields and hot-electron relaxation in 0.95 eV PbSe quantum dots in solution to estimate a threshold of $2.7E_g$ from a model. Transferring these rates or lifetimes requires comparing sample geometry, surface treatment and electric field. [Gao](https://pmc.ncbi.nlm.nih.gov/articles/PMC4569798/) · [Spoor](https://pure.tudelft.nl/ws/files/50694428/acsaem.8b01779.pdf) |
| Wang et al. (2023) | A mixed Pb–Sn perovskite with $E_g\approx1.24$ eV had a reported threshold near $2E_g$. The 250 nm cell reached about 161.5% peak IQE and 16.06% PCE. The 560 nm cell reached about 142.5% and 19.19%, respectively. Absorption, collection and voltage all change with thickness. Data for Figs. 3–4 could test the model on a second material. [Paper, Table 1 and Figs. 3–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10562407/) · [Publisher's numerical data](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-41758-w/MediaObjects/41467_2023_41758_MOESM4_ESM.xlsx) |

Earlier work used measured Auger lifetimes and absorption coefficients in PbSe to study finite mobility and extraction rates. The present comparison uses a common AM1.5G spectrum to map the break-even boundary between collection and voltage loss and assess its sensitivity to the assumptions. [Kirchartz & Rau (2009)](https://doi.org/10.1016/j.tsf.2008.11.028) · [Kirchartz dissertation, Chap. 6](https://juser.fz-juelich.de/record/9378/files/Energie%26Umwelt_38.pdf)

## Common inputs and metrics

The one-sun input is the **Global Tilt** column of ASTM G173-03. With wavelength $\lambda$ in nm, dividing the spectral irradiance $S_\lambda$ (W/m²/nm) by the photon energy $hc/(\lambda\times10^{-9})$ gives the spectral photon flux $\Phi_\lambda$ (photons/m²/s/nm). Trapezoidal integration of the official 280–4000 nm data gives an incident power density $P_{\rm in}=\int S_\lambda\thinspace d\lambda$ of **1000.37 W/m²**. Integration over energy uses $\Phi_E=\Phi_\lambda\lvert d\lambda/dE\rvert$. [NLR reference spectrum](https://www.nlr.gov/grid/solar-resource/spectra-am1.5)

- **Generation yield $Y$** is the mean number of electron–hole pairs generated per photon absorbed by the active layer, before collection.
- **Internal quantum efficiency (IQE)** is the charge collected in the external circuit, divided by the elementary charge $q$, per photon absorbed by the active layer. **External quantum efficiency (EQE)** uses incident photons as the denominator. When only the active layer produces current, $\mathrm{EQE}=A_{\rm act}\mathrm{IQE}$. Comparisons across papers require checking how each corrects for absorptance.
- **Power conversion efficiency (PCE)** is $\max_V[VJ(V)]/P_{\rm in}=J_{\rm sc}V_{\rm oc}FF/P_{\rm in}$, where $FF$ is the fill factor. EQE and IQE count collected charges per photon at each wavelength. PCE compares maximum output power with incident power across the full spectrum.

## Detailed balance in the ideal model

The reference conditions are a 300 K cell, emission into the front hemisphere, a perfect rear reflector, unit absorptance at $E\ge E_g$ and complete pair collection. The conventional cell generates one pair at and above the gap. Ideal MEG produces $m(E)=\lfloor E/E_g\rfloor$ pairs. A separate calculation caps generation at two pairs, $m(E)=\min(2,\lfloor E/E_g\rfloor)$. Relaxation to the band edges dissipates $E-mE_g$ per photon.

Let $B_m$ be the absorption band for generation of $m$ pairs. Under detailed balance the reverse radiative process occurs in the same band. Emission of one photon removes $m$ pairs, giving a photon chemical potential of $mqV$. With photon energy in joules, the photon flux per hemisphere and the current density are

$$
b(E,T,\mu)=\frac{2\pi E^2}{h^3c^2}\frac{1}{\exp[(E-\mu)/(k_BT)]-1}
$$

$$
J(V)=q\sum_m m\int_{B_m}\bigl[\Phi_{\odot}(E)-b(E,T,mqV)+b(E,T,0)\bigr]\thinspace dE.
$$

Here $\Phi_{\odot}$ is the AM1.5G photon flux. The last term accounts for thermal radiation from surroundings at the cell temperature, ensuring zero net current in the dark at zero bias. The maximum-power search spans $0\le qV\lt E_g$. The conventional case uses only $m=1$. A mean yield such as $Y=1.7$ arises from a mixture of one- and two-pair events. An integer-channel detailed-balance model treats those events separately. [Lee et al. (2020), ideal staircase model](https://www.mdpi.com/2076-3417/10/16/5558) · [Abrams et al. (2012), comparison of emission models](https://www.sciencedirect.com/science/article/abs/pii/S092702481100715X)

The preliminary scan maximized $VJ(V)$ at each $E_g$ from 0.50 to 1.60 eV in 0.001 eV steps using the official spectrum. The multipair calculation used a 20-pair cutoff. Even at the smallest gap in the scan the incident spectrum can generate at most eight pairs per photon, so solar generation vanishes for nine or more pairs.

| Model | Temperature and emitting faces | Optimal $E_g$ | Peak PCE |
| --- | --- | ---: | ---: |
| Conventional, Rühle conditions | 298.15 K, both faces | 1.337 eV | 33.16% |
| Conventional | 300 K, front only | 1.336 eV | 33.69% |
| Ideal MEG, up to two pairs | 300 K, front only | 0.947 eV | 41.94% |
| Ideal MEG, multiple pairs | 300 K, front only | 0.698 eV | 44.41% |

## Generation and collection in the device model

### Competition with cooling

In the initial model, each above-gap photon generates one pair and may produce one additional pair through MEG. For $r=E_{\rm th}/E_g\ge2$, the two forms of the additional generation probability $p_2$ are

$$
\begin{aligned}
p_2^{\rm step}(E)&=p\thinspace \mathbf{1}_{E\ge rE_g}, & 0\le p\le1,\\
p_2^{\rm ramp}(E)&=\min\lbrace 1,\thinspace s\max[0,E/E_g-r]\rbrace , & s\ge0,\\
Y(E)&=1+p_2(E) & (E\ge E_g).
\end{aligned}
$$

The step model assumes $p=0.70$. In the ramp model, $s$ is the increase in yield for each $E_g$ increase in photon energy before saturation, and $r$ sets the onset. A fit of $p_2$ to measured generation yields already includes competition with thermal relaxation before MEG. An estimate of the energy dissipated is $E-Y(E)E_g$. Extension to a regime with three or more excitons would require the full distribution of pair counts $p_m(E)$ and $Y=\sum_m mp_m$. [Beard et al. (2010)](https://doi.org/10.1021/nl101490z) · [Spoor et al. (2019)](https://pure.tudelft.nl/ws/files/50694428/acsaem.8b01779.pdf)

To study changes in cooling rates directly, the proposed kinetic model replaces the yield fit with competition between hot single-exciton conversion to a biexciton and stepwise cooling. For those two processes alone, the branching probability at each energy step is $k_{\rm MEG}/(k_{\rm MEG}+k_{\rm cool})$. If the cooled exciton remains above threshold, the competition continues at the next step. Rate calibration requires generation yields and time-resolved measurements on the same sample. [Spoor et al. (2019)](https://pure.tudelft.nl/ws/files/50694428/acsaem.8b01779.pdf)

### Auger recombination and charge collection

Let $c_1$ and $c_2$ denote the collection probabilities for the first and extra pairs. If biexciton formation leaves first-pair collection unchanged,

$$
\mathrm{EQE}(E,V)=A_{\rm act}(E)\thinspace [c_1(E,V)+p_2(E)c_2(E,V)].
$$

The optical model separates the fraction of incident light absorbed in the active layer, $A_{\rm act}$, from reflection, transmission and parasitic absorption in electrodes and other layers. A rate approximation for extra-pair collection multiplies the branching fraction for biexciton charge separation versus Auger decay, $k_{\rm sep}/(k_{\rm sep}+k_{\rm A})$, by the subsequent transport and collection probability. That effective probability includes loss of the charged exciton remaining after the first transfer. If the first pair is also affected, the single-exciton and biexciton branches need separate collected charge counts. [Gao et al. (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4569798/) · [Davis et al. (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/)

Even after correcting for absorptance, EQE mainly constrains $c_1+p_2 c_2$. Separating $p_2$ from $c_2$ requires absorptance measurements together with independent information from time-resolved spectroscopy or photocurrent measurements under comparable sample conditions. Transient spectroscopy records should specify corrections for multiphoton absorption and photocharging. Validation against measured EQE uses direct integration, $J_{\rm sc}=q\int\Phi_{\odot}\thinspace \mathrm{EQE}\thinspace dE$. [McGuire et al. (2010)](https://pubmed.ncbi.nlm.nih.gov/20459066/) · [Davis et al. (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4667436/)

### Voltage and current density

The first device approximation uses a single diode. Current density $J$ is positive for power generation. Series resistance $R_s$ and shunt resistance $R_{\rm sh}$ are area normalized.

$$
\begin{aligned}
J(V)&=J_{\rm ph}(V_j)-J_0\thinspace [\exp(qV_j/(nk_BT))-1]-V_j/R_{\rm sh},\\
V_j&=V+JR_s,\qquad
J_{\rm ph}(V_j)=q\int\Phi_{\odot}(E)\thinspace \mathrm{EQE}(E,V_j)\thinspace dE.
\end{aligned}
$$

The proposed calibration fits the diode term to dark current–voltage data and checks $J_{\rm sc}$, $V_{\rm oc}$, FF and PCE against the illuminated curve for the same sample. The initial assumption is bias-independent spectral collection. Failure to reproduce the light curve calls for testing that assumption with measurements such as bias-dependent EQE. The photocurrent term accounts for losses before collection at short circuit. The diode term describes recombination as operating voltage rises. The effective coefficient $J_0$ fitted to total dark current includes radiative and nonradiative contributions. Separating them requires further constraints such as absolutely calibrated emission or spectral absorptance. [Rau (2007), reciprocity between emission and collection in conventional single-junction cells](https://doi.org/10.1103/PhysRevB.76.085303)

### Parameter provenance

- **Measured and reference data** include ASTM irradiance, device EQE, reflectance, light and dark current–voltage curves, transient spectroscopy and photocurrent. Each curve should identify the sample, bias and measurement conditions.
- **Estimates from measurements** include modeled active-layer absorptance and derived IQE, fitted spectral onsets and slopes, time constants from transients and effective diode parameters. Each estimate needs the original data and fit range.
- **Comparison assumptions** include the 1.1 eV gap, $2.5E_g$ threshold, 70% step probability, complete collection in the ideal model and a hypothetical control with MEG disabled. Parameters such as $c_2$ remain ranges when measurements cannot constrain them.

## Comparisons and break-even criterion

1. **Contribution in the same cell.** Hold the gap, absorption, conventional collection and dark current fixed. Comparing with a hypothetical $p_2=0$ control isolates the contribution of the extra pair.
2. **Net benefit of introducing MEG.** Vary $c_2$, $r$, $J_0$ and $c_1$ to locate $\Delta\mathrm{PCE}=0$. Initial sensitivity ranges span 0.50–1.60 eV for $E_g$, 2–4 for $r$ and 0–1 for $p$ or $s$ and for $c_2$. Vary voltage losses around the device calibration.
3. **Distance from the radiative limit.** Compare with conventional radiative limits at the same gap and at the conventional optimum. These comparisons distinguish a gain over a real device from exceeding the theoretical conventional limit.

At fixed illumination, a relative short-circuit current gain $g$ improves maximum power exactly when

$$
\frac{(V_{\rm oc}FF)_{\rm MEG}}{(V_{\rm oc}FF)_{\rm ref}}\gt \frac{1}{1+g}.
$$

### Spectral integration for the reference scenario

With $E_g=1.1$ eV, $p=0.70$, complete absorption and full collection, AM1.5G integration gives a conventional $J_{\rm sc}$ of 44.23 mA/cm². Multiplying the photon flux integrated up to the threshold wavelength by $0.70q$ gives the additional current.

| Threshold | Wavelengths eligible for MEG | $\Delta J_{\rm sc}$ | Relative current gain |
| --- | ---: | ---: | ---: |
| $2.0E_g$ | Up to 563.6 nm | 7.43 mA/cm² | 16.81% |
| $2.5E_g$ | Up to 450.9 nm | 2.47 mA/cm² | 5.58% |
| $3.0E_g$ | Up to 375.7 nm | 0.57 mA/cm² | 1.30% |

At $2.5E_g$, a relative loss of about 5.3% or more in $V_{\rm oc}FF$ eliminates the power advantage even with full collection. This tolerance follows from the current gain in the specified hypothetical cell. [NLR reference spectrum](https://www.nlr.gov/grid/solar-resource/spectra-am1.5)

## Validation plan for the Python implementation

1. **Ideal model.** Check integrated incident power, peak efficiencies and optimal gaps against the benchmarks above. Recover the conventional limit at $m=1$. Check zero net current at equilibrium, agreement between wavelength and energy integrals, splitting at thresholds, and convergence with grid spacing and the pair cutoff.
2. **Device comparisons.** Start with Davis's PbSe nanorod EQE and AM1.5G current–voltage data. Distinguish measured values from digitized points and flag derived IQE and fitted thresholds as estimates. Compare $J_{\rm sc}$ from spectral integration with the current–voltage curve, recording differences in wavelength coverage, spectral mismatch and sample identity. Further tests include Semonin's quantum-dot cells and Wang's alternative absorber.
3. **Sensitivity analysis.** Plot generation yield and EQE against $E/E_g$, current–voltage and power curves for key cases, and efficiency against gap and threshold. Trace $\Delta\mathrm{PCE}=0$ on maps of extra-pair collection versus dark current or voltage loss. Vary baseline IQE without MEG and the absorptance assumptions to quantify shifts in the break-even boundary.
