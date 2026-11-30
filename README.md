# MEG Solar Cell Simulation

[日本語版 README](ja/README.md) · [Reproduction ZIP](zip/meg-solar-cell-sim-repro.zip?raw=true)

Python simulations of when multiple exciton generation (MEG) improves the power conversion efficiency (PCE) of single-junction solar cells under AM1.5G illumination. The comparison asks whether the extra short-circuit current from collecting additional electron–hole pairs can offset a reduction in open-circuit voltage or fill factor. The analyses span ideal detailed balance, published lead selenide (PbSe) device data, and simulations of how material changes could affect device performance. [Research design (Japanese)](repro/research-design.md)

![Maximum-power change versus MEG threshold and voltage–fill-factor loss for three generation and collection scenarios](repro/results/threshold_vs_loss.png)

## Reproduce the results

Clone the repository and open a terminal in [`repro/`](repro/), or extract the [reproduction ZIP](zip/meg-solar-cell-sim-repro.zip?raw=true) and open a terminal in the extracted project folder. Both directories contain `requirements.txt`. The reference run used Python 3.13.17. The [validation report](repro/results/validation.json) records the NumPy, SciPy, and Matplotlib versions. The project includes all input data used by the calculations.

For Windows, create and activate a virtual environment in PowerShell.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

For macOS or Linux, use bash or zsh.

```bash
python3 -m venv .venv
source .venv/bin/activate
```

Install the dependencies and run the analyses in the order shown below.

```sh
python -m pip install -r requirements.txt
python -m meg_sim
python -m meg_sim.materials
python -m meg_sim.kinetics
python -m meg_sim.davis_jv
python -m meg_sim.three_axis
python -m meg_sim.loss_diagnostics
python -m meg_sim.virtual_treatments
python -m meg_sim.band_tradeoff
```

To match the three direct dependency versions from the reference run, use the following in place of the installation command above.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
```

On Windows, you can use `.\.venv\Scripts\python.exe` in place of `python` in the install and analysis commands if PowerShell blocks the activation script. The three-axis, loss, virtual-treatment, and band-tradeoff analyses use results from the Davis J–V analysis. The default commands write tables, figures, and validation files under [`results/`](repro/results/), replacing the corresponding bundled outputs. The simulations run locally once the Python dependencies are installed.

Use the verification-only option to run the 31 core checks without rewriting the results.

```sh
python -m meg_sim --verify-only
```

The expected output is `Validation: 31/31 passed`. These checks cover energy conservation, units and integration boundaries, numerical convergence, and recovery of the conventional-cell limits. Use `python -m meg_sim --gap 0.70 --output-dir results-0.70` to change the band gap for the same-gap comparison and loss plots. The ideal efficiency scan still covers 0.50–1.60 eV. The core command also accepts an ASTM G173-03 ZIP or an extracted CSV via `--spectrum`.

## Ideal efficiency and break-even conditions

The ideal model integrates the ASTM G173-03 AM1.5G Global Tilt spectrum to **1000.370656 W/m²**. It assumes a 300 K cell, front-hemisphere emission, a perfect rear reflector, and complete above-gap absorption and charge collection. For a spectral band that generates $m$ pairs per photon, the radiative reverse process recombines $m$ pairs per photon and emission has chemical potential $mqV$. The calculation includes thermal radiation from surroundings at the cell temperature. [Reference spectrum](https://www.nlr.gov/grid/solar-resource/spectra-am1.5) · [Detailed-balance formulation](https://www.mdpi.com/2076-3417/10/16/5558)

| Ideal model | Optimal band gap | Peak PCE | PCE at the same 1.100 eV gap |
| --- | ---: | ---: | ---: |
| Conventional, one pair per photon | 1.336 eV | 33.6926% | 32.9025% |
| MEG, up to two pairs per photon | 0.947 eV | 41.9427% | 41.0975% |
| MEG, multiple pairs with a 20-pair numerical cutoff | 0.698 eV | 44.4083% | 41.7326% |

The benchmark table and sweep report efficiencies and electrical metrics for each model. [Peak benchmarks](repro/results/ideal_benchmarks.csv) · [Full gap scan](repro/results/ideal_scan.csv) · [Same-gap comparison](repro/results/same_gap.csv)

The simplified break-even model compares two cells at the same gap. Both absorb every above-gap photon and collect its first pair. Let $A$ be the fraction of above-gap photons that meet the MEG threshold, $p$ the probability that an eligible photon generates a second pair, and $c$ the probability of collecting that pair. A prescribed relative loss $\delta$ in $V_{\mathrm{oc}}\times FF$ then gives

$$
g = Apc, \qquad
\frac{P_{\max,\mathrm{MEG}}}{P_{\max,\mathrm{ref}}}-1 = (1+g)(1-\delta)-1, \qquad
\delta_{\mathrm{break\text{-}even}} = \frac{g}{1+g}.
$$

For a 1.10 eV gap, 70% extra-pair generation probability, and a 5% loss in $V_{\mathrm{oc}}\times FF$, a threshold of $2.0E_g$ requires **31.3%** extra-pair collection to break even. A threshold of $2.5E_g$ requires **94.4%**. At $3.0E_g$, even complete collection leaves peak power below that of the conventional reference. [Break-even data](repro/results/loss_boundary.csv) · [Worked examples](repro/results/loss_examples.csv) · [Generation and collection contours](repro/results/generation_vs_collection.png)

## Device analyses

The Davis et al. 0.80 eV PbSe nanorod cell provides a measured reference of **0.54% PCE**, with **23.5 mA/cm²** short-circuit current, **80 mV** open-circuit voltage, and **28%** fill factor. At that measured voltage–fill-factor product, the central model reaches only **0.760%** even with ideal second-pair generation and extraction under its fixed optical and first-pair current assumptions. The **1.61%** and **2.52%** design targets come from Davis cells with different gaps. [Davis et al.](https://doi.org/10.1038/ncomms9259) · [Three-axis analysis (Japanese)](repro/three-axis-study.md)

| Analysis | What it models | Details and results |
| --- | --- | --- |
| PbSe material benchmarks | AM1.5G integration of external quantum efficiency and optical inputs for six quantum-dot and nanorod conditions. | [Study (Japanese)](repro/materials-study.md) · [Summary CSV](repro/results/materials/summary.csv) |
| Nanorod kinetics | Two-stage charge transfer competing with Auger decay and trapping, with sensitivity to generation and collection parameters. | [Study (Japanese)](repro/kinetics-study.md) · [Spectral check](repro/results/kinetics/spectral_check.csv) |
| Davis light and dark J–V | Equivalent-circuit fits, fit-window sensitivity, and the effect of additional MEG current on illuminated J–V. | [Study (Japanese)](repro/davis-jv-study.md) · [Fit comparison](repro/results/davis-jv/fit_summary.csv) |
| Joint device targets | Generation probability, extraction time, and $V_{\mathrm{oc}}\times FF$ requirements for the two PCE targets. | [Study (Japanese)](repro/three-axis-study.md) · [Target surfaces](repro/results/three-axis/target_surfaces.csv) |
| Losses and virtual treatments | Effective forward junction losses, published comparison devices, and conditional effects of ZnO and PbSe treatment analogues. | [Study (Japanese)](repro/loss-intervention-study.md) · [Virtual designs](repro/results/loss-interventions/virtual_designs.csv) |
| Band edges and extraction | The trade-off between reduced junction loss and slower charge extraction as the ZnO conduction-band edge and defect parameters change. | [Study (Japanese)](repro/band-tradeoff-study.md) · [Band-edge trade-off plot](repro/results/band-tradeoff/band_voltage_tradeoff.png) |

In one scenario from the coupled model, shifting the ZnO conduction-band edge from +0.15 to +0.23 eV raises open-circuit voltage from 210 to 227 mV. The second charge-transfer step takes 328 ps instead of 78 ps, and PCE falls from 2.409% to 2.208%. [Band-edge profiles](repro/results/band-tradeoff/offset_profiles.csv)

The circuit fits estimate effective losses. The available steady-state J–V and spectral data leave individual microscopic loss rates and extraction times underdetermined. The virtual treatments and band-edge sweeps use assumptions informed by measurements on other devices. Treat their PCE ranges as conditional model scenarios. [Fit identifiability](repro/davis-jv-study.md) · [Treatment assumptions](repro/loss-intervention-study.md) · [Band-edge constraints](repro/band-tradeoff-study.md)

## Data sources and terms

- The ASTM G173-03 spectrum is credited to the U.S. Department of Energy, the National Laboratory of the Rockies (NLR), and the Alliance for Energy Innovation. The archive includes the original spectrum ZIP and its full data notice. [Spectrum source](https://www.nlr.gov/grid/solar-resource/spectra-am1.5) · [NLR data notice](repro/data/NLR-data-notice.txt)
- The Davis spectra, J–V inputs, and Supplementary Figure 5 inputs come from the University of Cambridge Apollo dataset and are provided under CC BY-SA 2.0 UK. This project converted the spectral units, reshaped the main J–V data, and reversed its current sign. The three supplementary CSVs are included unchanged. [Davis dataset](https://doi.org/10.17863/CAM.69060) · [CC BY-SA 2.0 UK](https://creativecommons.org/licenses/by-sa/2.0/uk/) · [Supplementary data provenance](repro/data/materials/davis_si5/README.md)
- The Semonin quantum-dot inputs were digitized from Figure 2. The treatment and band-edge inputs record their literature sources and assumptions in the corresponding study notes. [Digitized inputs](repro/data/materials/semonin.csv) · [Semonin et al.](https://bdt.semi.ac.cn/download/0.95155851241439.pdf) · [Treatment inputs](repro/data/materials/intervention_analogs.csv) · [Band-edge inputs](repro/data/materials/hoye_band_anchors.csv)
