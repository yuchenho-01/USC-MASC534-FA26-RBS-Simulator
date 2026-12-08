## Forward-simulation artifacts (Member 1)

The forward simulator `src/rbs_sim.py` makes physical assumptions that a user of RBS software may not notice. For each assumption below we ask the same three questions: (1) how does it change the RBS spectrum, (2) what wrong interpretation can it cause, and (3) how large is the resulting change in the extracted parameters? All numbers in this section were produced by the scripts listed under *Reproducing the results*.

<!-- TODO (Yuchen): before submitting, check every item marked [verify] in the comments of this file and delete the comments. -->

### A1. Oxygen stopping power: gas versus solid

**Assumption in `rbs_sim`.** The default stopping cross section of oxygen is the NIST ASTAR table for oxygen (`data/O_ASTAR.txt`), which represents gaseous oxygen. <!-- [verify] that the ASTAR "oxygen" entry is the gas phase; this is what the Member 2 code comments state -->  Oxygen in an oxide is a solid, and the stopping cross section of a bound atom is lower. As an estimate of the solid-phase value we used Bragg additivity on the ASTAR SiO₂ and Si tables (SiO₂ = 1 Si + 2 O):

$$\varepsilon_\mathrm{O}^\mathrm{solid}(E) = \frac{\varepsilon_{\mathrm{SiO_2}}(E) - \varepsilon_\mathrm{Si}(E)}{2}$$

The value is an estimate derived from two tabulated quantities and inherits their uncertainty.

**Table 1.** Stopping cross section of oxygen for He, in eV/(10¹⁵ atoms/cm²).

| E (MeV) | gas | solid | solid/gas |
|---|---|---|---|
| 0.5 | 46.09 | 35.65 | 0.773 |
| 1.0 | 47.21 | 38.99 | 0.826 |
| 1.5 | 41.02 | 38.18 | 0.931 |
| 2.0 | 35.31 | 34.16 | 0.968 |
| 2.5 | 30.92 | 29.39 | 0.950 |

The 1.5 MeV values agree with the check in `src/check_inverse.py` (41.019 and 38.178).

**Table 2.** SiO₂ layer on Si (500 nm Si substrate in the simulation), spectra simulated with gas-phase and solid-phase oxygen data.

| SiO₂ thickness | E₀ (keV) | θ (°) | O-signal width, gas → solid (keV) | solid/gas | Si edge shift (keV) | O yield, solid/gas | thickness error if gas data are used |
|---|---|---|---|---|---|---|---|
| 100 nm | 2000 | 170 | 45.59 → 41.07 | 0.901 | +3.4 | 0.9997 | −9.9 % |
| 100 nm | 1700 | 165 | 47.07 → 42.17 | 0.896 | +4.4 | 0.9995 | −10.4 % |
| 20 nm | 2000 | 170 | 9.11 → 8.21 | 0.902 | +0.7 | 0.9999 | −9.8 % |

![Oxygen stopping power, gas versus solid](docs/artifact_oxygen_phase.png)

**Fig. 1.** (a) Oxygen stopping cross section for the gas table and for the solid estimate. (b) Simulated spectrum of 100 nm SiO₂ on Si (2 MeV He, 170°) with each assumption; the small step near 700 keV is the oxygen signal. (c) Difference of the two spectra.

1. **Effect on the spectrum.** With solid-phase data the O signal is about 10 % narrower and the Si edge below the oxide moves up by 0.7–4.4 keV, while the O yield changes by less than 0.05 %.
2. **Wrong interpretation.** An analyst who interprets the spectrum of a solid oxide with gas-phase data underestimates the oxide thickness, because the same energy width is attributed to a thinner layer. The areal density obtained from the yield is unaffected, so the apparent density of the oxide is overestimated by about 11–12 %.
3. **Size.** The thickness error is −9.8 % to −10.4 % for the conditions in Table 2 and does not depend on the layer thickness, since the width is proportional to it. It is larger than the 3 % difference at 2 MeV because the backscattered O ions leave the sample with only about 0.7 MeV, where the solid/gas ratio is about 0.8.

**Limitations.** The solid-phase value is an estimate (see above), and ASTAR energy grids are coarse near 1–1.5 MeV, so differences of a few percent should not be over-interpreted. In the simulation the Si substrate is only 500 nm thick, so the O signal sits on an artificially empty background; in a real spectrum it lies on the Si substrate signal, which makes the width harder to measure. For a 20 nm layer the O signal is only 8–9 keV wide, below typical detector resolutions of 10–20 keV, so the effect can only be observed in thicker oxides. <!-- TODO: cite literature on the stopping-power phase effect -->

### A2. Electron screening of the Rutherford cross section

**Assumption in `rbs_sim`.** By default the cross section is the pure Rutherford cross section for point nuclei. Screening of the nuclear charge by the electrons reduces the cross section, most strongly at low energy and for heavy targets. We implemented the simplified correction of L'Ecuyer *et al.* [1] as an optional switch (`screening="lecuyer"`, default `None`, so that all earlier results are unchanged):

$$\frac{\sigma}{\sigma_\mathrm{R}} = 1 - \frac{0.049\, Z_1 Z_2^{4/3}}{E_\mathrm{CM}\ [\mathrm{keV}]},\qquad E_\mathrm{CM} = E_\mathrm{lab}\frac{M_2}{M_1+M_2}$$

The formula is valid for scattering angles of 90–180° and only when $E_\mathrm{CM}$ is much larger than $0.049\,Z_1 Z_2^{4/3}$ keV. <!-- [verify] the exact form and validity range against the original paper [1] -->

**Table 3.** Screening factor σ/σ_R for He.

| E (MeV) | O | Si | Cu | Ag | Au |
|---|---|---|---|---|---|
| 0.5 | 0.9961 | 0.9924 | 0.9814 | 0.9655 | 0.9322 |
| 1.0 | 0.9980 | 0.9962 | 0.9907 | 0.9828 | 0.9661 |
| 1.7 | 0.9988 | 0.9978 | 0.9945 | 0.9899 | 0.9801 |
| 2.0 | 0.9990 | 0.9981 | 0.9954 | 0.9914 | 0.9831 |
| 3.0 | 0.9993 | 0.9987 | 0.9969 | 0.9943 | 0.9887 |

**Table 4.** 20 nm Au film on Si: Au yield with screening relative to the pure Rutherford yield, and the resulting overestimate of the areal density when screening is neglected.

| E₀ (keV) | θ (°) | Au yield ratio | areal density overestimated by |
|---|---|---|---|
| 500 | 170 | 0.9313 | 7.4 % |
| 1000 | 170 | 0.9658 | 3.5 % |
| 1700 | 165 | 0.9800 | 2.0 % |
| 2000 | 170 | 0.9830 | 1.7 % |

![Electron screening of the Rutherford cross section](docs/artifact_screening.png)

**Fig. 2.** (a) Screening factor versus He energy for five target elements. (b) Ratio of the Au yield with and without screening for a 20 nm Au film on Si versus beam energy (θ = 170°). (c) Au signal at E₀ = 1 MeV with and without screening; edge positions and widths are identical.

1. **Effect on the spectrum.** Screening scales the yield by an energy-dependent factor. The spectral shape and the edge positions are unchanged. The scale factor is slightly below F(E₀) because the ions lose energy in the film before they scatter.
2. **Wrong interpretation.** Neglecting screening overestimates the areal density of heavy elements by the percentages in Table 4. It also biases heavy-to-light composition ratios: from the factors in Table 3 the Au/Si areal density ratio is overestimated by about 1.5 % at 2 MeV and 6.5 % at 0.5 MeV.
3. **Size.** For Au the effect is 1.7 % at 2 MeV, 3.5 % at 1 MeV and 7.4 % at 0.5 MeV; for Si it is only 0.2 % at 2 MeV and 0.8 % at 0.5 MeV. The effect is therefore negligible for light elements at 2 MeV and above but not for heavy elements or low beam energies.

**Limitations.** The simplified formula was taken from the literature and was not validated against another code in this work. The default screening correction of SIMNRA, which Member 2 used for the HZDR comparison, may differ from this formula, so the ≈2 % difference at 1.7 MeV should be read as an order of magnitude only. The formula should not be extrapolated far below 0.5 MeV. <!-- [verify] which screening correction SIMNRA applies by default -->

### Summary of the two artifacts

| Artifact | Effect on the spectrum | Possible wrong interpretation | Size of the parameter change |
|---|---|---|---|
| Oxygen stopping power, gas vs. solid | O signal about 10 % narrower; Si edge below the oxide shifted by 0.7–4.4 keV; O yield unchanged | Oxide thickness underestimated, apparent density overestimated | −9.8 % to −10.4 % in thickness (+11–12 % in apparent density) |
| Electron screening (L'Ecuyer) | Yield of heavy elements reduced; shape and edges unchanged | Areal density of heavy elements overestimated, heavy/light ratios biased | Au: 1.7 % (2 MeV) to 7.4 % (0.5 MeV); Si: 0.2 % (2 MeV) |

### Reproducing the results

Run from the `src` folder (Python 3.9 or later with `numpy` and `matplotlib`; the NIST ASTAR tables must be present in `src/data/`):

```
python3 check.py                    # basic checks of the forward simulator
python3 check_inverse.py            # Member 2 checks: 36/36 pass with the screening option present
python3 artifact_oxygen_phase.py    # A1: writes artifact_oxygen_phase.png
python3 artifact_oxygen_phase.py --E0 1700 --theta 165
python3 artifact_oxygen_phase.py --thickness 20
python3 artifact_screening.py       # A2: writes artifact_screening.png
```

| File | Purpose |
|---|---|
| `src/rbs_sim.py` | forward simulator; new optional argument `screening` |
| `src/artifact_oxygen_phase.py` | analysis A1 |
| `src/artifact_screening.py` | analysis A2 |
| `docs/artifact_oxygen_phase.png`, `docs/artifact_screening.png` | Fig. 1 and Fig. 2 |

### References for this section

[1] J. L'Ecuyer, J. A. Davies, and N. Matsunami, "How accurate are absolute Rutherford backscattering yields," Nucl. Instrum. Methods **160**, 337 (1979). <!-- [verify] authors, title, volume and page -->

[2] M. J. Berger, J. S. Coursey, M. A. Zucker, and J. Chang, *ESTAR, PSTAR, and ASTAR: Computer Programs for Calculating Stopping-Power and Range Tables for Electrons, Protons, and Helium Ions*, NIST Standard Reference Database 124, https://doi.org/10.18434/T4NC7P. <!-- [verify] author list -->

---

## Case B (optional): LaAlO3/SrTiO3 - can roughness fake a La-diffusion signal?

**Script:** `src/artifact_caseB.py` (`python3 artifact_caseB.py`, options `--E0 3000`, `--geometry 7`). **Figure:** `docs/artifact_caseB.png`.

Motivation: Chambers et al. [3] report counts in the valley between the La and Sr RBS signals of 25 u.c. LaAlO3 on SrTiO3 (2 MeV He+, 60 deg incidence / 150 deg scattering) and attribute them to a La tail diffusing deep into SrTiO3. We test whether surface/interface roughness alone can produce such counts.

Models (single scattering, same engine as `rbs_sim.py`, 15 keV FWHM Gaussian resolution): (i) abrupt flat 25 u.c. film; (ii) rough film, Gaussian thickness spread sigma = 1-10 u.c., spectrum = weighted sum of flat-film spectra; (iii) La/Sr cation swap, a fraction f of the film La forming an exponential tail of decay length L in SrTiO3.

1. **How the spectrum changes.** Roughness only smears the La back edge and the Sr front edge; La can never appear deeper than the thickest part of the film, so the valley stays essentially empty. Diffusion adds a smooth tail on the low-energy side of La that fills the valley.
2. **Wrong interpretation.** A valley count or broadened edge may be read as diffusion when it is roughness, or the reverse. Valley counts (not edge width) are the discriminating feature.
3. **How large.** Counts in the La-Sr valley (1696-1760 keV; 2 MeV, 60/150 deg, 15 keV FWHM, 20 uC, 5 msr; ASTAR stopping with Z-interpolated La/Sr): abrupt 1; roughness sigma = 1, 2, 3, 5, 10 u.c. -> 1, 1, 2, 4, 35; diffusion (f = 5 %, L = 10 nm / f = 10 %, L = 20 nm / f = 20 %, L = 20 nm) -> 509 / 2101 / 4192. Even a roughness of sigma = 10 u.c. (about 3.8 nm) adds only 35 counts, 15-100 times fewer than the diffusion cases. Changing the La and Sr stopping power by +-10 % changes the f = 10 % valley counts by only about +-4 % (2018-2180).

Limitations: ASTAR has no La or Sr table (stopping is Z-interpolated from Cu/Ag and Ag/Au; +-10 % test included in the script); plural scattering and pile-up not modelled (Chambers et al. test both experimentally); f and L are assumed, not fitted to the published data.

[3] S. A. Chambers et al., Surf. Sci. Rep. 65, 317 (2010), arXiv:1006.1378. <!-- [verify] volume/pages against the journal -->
