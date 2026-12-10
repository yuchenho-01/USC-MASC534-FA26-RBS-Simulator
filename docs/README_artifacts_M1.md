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

**Literature support.** The quantity compared here is the same one that Bauer *et al.* [8] call the chemical effect in oxides. They define the "solid oxygen stopping cross section" of an oxide X<sub>m</sub>O<sub>n</sub> as eps_O,sol = (eps_XmOn - m eps_X) / n (their Eq. 1), exactly the construction used above for SiO2 (m = 1, n = 2), and they note that for oxygen "not only the chemical environment but also the physical state changes when being incorporated into a solid oxide". Their measured chemical effect, Delta eps = eps_mix - eps_comp with gaseous oxygen in the mixture, is largest for He at about 370 keV, reaches up to 8-9 % of the stopping cross section of SiO2 and Al2O3, and becomes smaller towards higher energy; the experimental uncertainty of their data is +-5 %. Their conclusion is that the chemical effect is smaller for He than for protons but not negligible, so ion beam analysis that assumes simple Bragg additivity carries a systematic error. Because Delta eps = 2 (eps_O,gas - eps_O,sol) for SiO2, a given relative effect on the whole compound corresponds to a larger relative difference for the oxygen alone (see the quantitative comparison below). The data of [8] extend only to about 1 MeV, below the beam energy of the simulations in this work. Other authors dispute a systematic gas-solid difference for slow N and O projectiles [9]; the effect should therefore be quoted as a difference between two tabulated data sets (ASTAR oxygen versus oxygen deduced from ASTAR SiO2 and Si), whose physical origin combines chemical binding and phase.

**Energy dependence (additional run).** The ratio of the 'solid' to the gaseous oxygen stopping cross section from the ASTAR tables is 0.77 (0.5 MeV), 0.83 (1.0 MeV), 0.93 (1.5 MeV), 0.97 (2.0 MeV) and 0.95 (2.5 MeV). The thickness error of 100 nm SiO2 on Si, when the gas data are used to interpret the solid spectrum, is -9.9 % for a 2 MeV beam and -13.6 % for a 1 MeV beam (`python3 artifact_oxygen_phase.py --E0 1000`). The effect grows towards lower energy, in line with [8]. Although the incident beam has 1-2 MeV, the oxygen signal is carried out by He ions scattered from oxygen, which leave with only K_O E0 (K_O = 0.36 at 170 deg), i.e. about 0.7 MeV for a 2 MeV beam and 0.36 MeV for a 1 MeV beam. The outgoing path therefore lies in the energy range (about 0.3-1 MeV) where the data of [8] exist and the chemical effect is largest, and this is why the thickness error is larger than the stopping ratio at the incident energy alone would suggest. `check_chemical_effect.py` converts the same ASTAR tables into the quantity of [8], Delta_eps / eps_SiO2, for a direct comparison.

**Comparison with the measured chemical effect.** `check_chemical_effect.py` converts the ASTAR tables into the quantity of [8]. The gas-solid difference derived from ASTAR (SiO2 minus Si, with ASTAR gaseous oxygen) is Delta_eps / eps_SiO2 = 18.4 % (0.3 MeV), 16.4 % (0.4), 15.2 % (0.5), 13.6 % (0.7), 11.9 % (1.0), 4.4 % (1.5), 2.0 % (2.0) and 3.0 % (2.5 MeV); for the oxygen alone, (eps_O,gas - eps_O,sol) / eps_O,gas is 28 % at 0.3 MeV, 17 % at 1.0 MeV and 3 % at 2.0 MeV. Bauer *et al.* [8] measured a maximum of 8-9 % near 0.37 MeV (uncertainty about +-5 %) that decreases towards higher energy. The ASTAR-derived difference is therefore about twice the measured chemical effect at 0.4 MeV, does not show a maximum near 0.37 MeV, and drops abruptly between 1.0 and 1.5 MeV, which suggests that the SiO2 and the elemental tables are not built in the same way over the whole energy range (not investigated here). A likely contribution is that the oxygen data in [8] are measured gas data while ASTAR oxygen is a table value, and that ASTAR SiO2 may differ from the measured SiO2 data; this was not checked. **The thickness errors quoted above (-9.9 % at 2 MeV, -13.6 % at 1 MeV) should therefore be read as the size of the difference between two ASTAR-based assumptions, and as an upper estimate of the physical gas-solid effect.** If the physical effect is only half as large (`python3 artifact_oxygen_phase.py --E0 1000 --effect-scale 0.5`), the 1 MeV thickness error is -6.8 % instead of -13.6 % (O-signal width 42.18 keV instead of 39.10 keV for the full ASTAR-derived difference, 45.26 keV for gas data); the ratio of the solid to the gas oxygen stopping cross section is then 0.89 (0.5 MeV), 0.91 (1.0 MeV), 0.97 (1.5 MeV) and 0.98 (2.0 MeV). The thickness error for 100 nm SiO2 at 1 MeV therefore lies between about -7 % and -14 %, depending on how large the physical gas-solid effect is.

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

**Limitations.** The simplified formula was taken from the literature and was not validated against another code in this work. The default screening correction of SIMNRA, which Member 2 used for the HZDR comparison, is the Andersen formula, not L'Ecuyer (SIMNRA manual, section 3.5.3; the L'Ecuyer option is described there as only reasonable at sufficiently high energy and backscattering angle). The two can therefore differ, so the ≈2 % difference at 1.7 MeV should be read as an order of magnitude only. As an external check, Barradas et al. [4] report an electron screening correction of 1.3 % of the yield for Sb in Si at 1.5 MeV He and a difference of only 0.04 % between the L'Ecuyer and Andersen formulations; our formula gives 1 − 0.049·2·51^(4/3)/E_CM = 1.3 % for the same case. The formula should not be extrapolated far below 0.5 MeV.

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

[1] J. L'Ecuyer, J. A. Davies, and N. Matsunami, "How accurate are absolute Rutherford backscattering yields," Nucl. Instrum. Methods **160**, 337 (1979). <!-- authors, journal, volume, page confirmed through ref. [61] of Barradas et al. 2007; [verify] the exact title -->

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

[4] N. P. Barradas et al., "International Atomic Energy Agency intercomparison of ion beam analysis software," Nucl. Instrum. Methods B **262**, 281-303 (2007), https://doi.org/10.1016/j.nimb.2007.05.018.

---

## Literature comparison (Member 1): software-to-software and database-to-database

### L1. Software-to-software comparison

Barradas *et al.* [4] compared seven ion-beam-analysis codes on identical inputs: DEPTH, GISA, DataFurnace (NDF), RBX, RUMP, SIMNRA (analytical codes) and MCERD (Monte Carlo). The reference RBS case was Si / 200 nm SiO2 / 50 nm Au, 1.5 MeV He, 150 deg scattering, 16 keV FWHM resolution, Bohr straggling, no screening (Table 3, calculation 1).

| Aspect | Finding in [4] |
|---|---|
| Model class | All analytical codes treat ion paths as straight lines and add multiple collisions as extra energy broadening; only MCERD follows binary collisions. Only NDF and SIMNRA calculate double scattering (and only for RBS). |
| Agreement, same databases | For the Calculation-1 RBS spectrum, the spread (standard deviation) between codes using SRIM03 stopping is 0.12-0.26 % in yields and heights; edge positions agree within 0.1-0.7 keV (0.1 keV for NDF, RUMP, SIMNRA) (Table 12, Sec. 5.1). |
| Main source of differences | The largest differences come from the fundamental databases (stopping power and cross section), not from the algorithms. GISA, which used SRIM91 instead of SRIM03, deviates visibly (Figs. 1, 3, 14). |
| Screening | NDF, RUMP and SIMNRA use Andersen screening, GISA none (Table 10). For Sb in Si at 1.5 MeV the screening correction is 1.3 % of the yield, and the L'Ecuyer and Andersen formulations differ by only 0.04 % (Sec. 4.2). |
| Real data | Sb-implanted Si, certified fluence 48.1(3)e15 at/cm2: codes with SRIM03 stopping agree with the certified value to -0.18 % on average and with each other to 0.11 % (Table 9). |
| Plural scattering | Double scattering adds about +0.25 % to the single-scattering Si yield in this geometry. A background below the Hf signal in the HfO2/Si sample was not reproduced by any code and had to be added ad hoc (Table 10). For heavy-ion ERDA with multiple scattering the single-scattering codes disagree with the Monte Carlo code (Sec. 6, Fig. 17). |
| Roughness | The type of roughness is "difficult, and sometimes impossible" to determine from RBS alone; NDF and SIMNRA use different roughness models (Sec. 4.4). |

For two-dimensional structures, Mayer *et al.* [5] compared four further codes: at high energy and small energy loss all agree, while at low energy or grazing incidence plural scattering matters and codes that model it are more accurate (abstract only; full text not read).

**Relation to `rbs_sim.py`.** Our engine belongs to the same class as the analytical codes in [4] (straight-line, single scattering, Bragg additivity, slab summation). It contains no straggling, pile-up, double scattering or roughness; the Gaussian resolution and the thickness averaging used in the Case B script are added outside the engine. Its own validation (`check.py`: kinematic factor, cross section against the heavy-target limit, edge width against the analytic value) is independent of [4]; the intercomparison supports the expectation that a code of this class, fed with the same stopping and cross-section data, should agree with established codes at the 0.1-1 % level for simple RBS, but this agreement was not tested in this work.

### L2. Database-to-database comparison

Our default He stopping power is NIST ASTAR [2], which follows ICRU Report 49 (ASTAR covers 25 elements and 48 compounds/mixtures [6, Table 1]). The widely used alternative is SRIM [7], which covers all elements. Paul and Schinner [6] compared both with a large collection of experimental data; the mean normalized difference between table and experiment is Delta +- sigma (Delta = systematic difference, sigma = scatter that contains the experimental error). For He in the 16 elemental solids covered by ICRU 49 (Table 8 of [6]):

| E/A (MeV/u) | points | ICRU 49 (ASTAR basis) | SRIM 2003 |
|---|---|---|---|
| 0.01-0.1 | 942 | 2.6 +- 7.9 % | 3.5 +- 7.8 % |
| **0.1-1.0** (RBS with 0.4-4 MeV He) | **1610** | **0.2 +- 5.7 %** | **0.5 +- 5.4 %** |
| 1-10 | 332 | 0.5 +- 3.4 % | -0.1 +- 3.3 % |
| 0-100 (all) | 2989 | 1.1 +- 7.6 % | 1.7 +- 7.3 % |

For elemental gases (Table 9 of [6]) the corresponding 0.1-1.0 MeV/u values are 0.3 +- 3.6 % (ICRU 49) and 0.3 +- 3.2 % (SRIM 2003); the authors note that experimental accuracy on gases is on average twice as good as on solids. They state that SRIM 2003 describes the data better than older tables, with Delta close to zero over most energy ranges, and that where Delta is small the smallest sigma can be read as a measure of the table accuracy (about 7-8 % for solids and 3-4 % for gases averaged over all targets and energies). In addition, Barradas *et al.* [4] find that SRIM03 reproduces the 1.5 MeV He backscattering yield from Si to 0.6 %, while direct measurements of He stopping in Si are only known to about 2 %.

**Consequences for this work.** (i) In the RBS energy range the mean bias of both databases against experiment is below 1 %, and the two cannot be distinguished statistically (difference of the means 0.3 percentage points, averaged over 16 elements); an element-specific difference can be larger, up to the quoted scatter of about 5 %. (ii) The choice of database therefore matters far less than the gas-versus-solid assumption of artifact A1 (about 10 %). (iii) ASTAR has no La or Sr table, which is why Case B interpolates them from neighbouring elements; SRIM would be the practical source for those elements. (iv) A point-by-point comparison of ASTAR against SRIM for Au or Si was not made here (SRIM was not run); the numbers above compare each table with experiment, not with each other.

### Additional references

[5] M. Mayer, P. Malinsky, F. Schiettekatte, and Z. Zolnai, "Intercomparison of ion beam analysis software for the simulation of backscattering spectra from two-dimensional structures," Nucl. Instrum. Methods B **385**, 65 (2016). <!-- [verify] end page and DOI -->

[6] H. Paul and A. Schinner, "Judging the reliability of stopping power tables and programs for protons and alpha particles using statistical methods," Nucl. Instrum. Methods B **227**, 461-470 (2005), https://doi.org/10.1016/j.nimb.2004.10.007.

[7] J. F. Ziegler, M. D. Ziegler, and J. P. Biersack, "SRIM - The stopping and range of ions in matter (2010)," Nucl. Instrum. Methods B **268**, 1818-1823 (2010), https://doi.org/10.1016/j.nimb.2010.02.091.

[8] P. Bauer, R. Golser, D. Semrad, P. Maier-Komor, F. Aumayr, and A. Arnau, "Influence of the chemical state on the stopping of protons and He-ions in some oxides," Nucl. Instrum. Methods B **136-138**, 103-108 (1998). <!-- verified from the full text -->

[9] Paper rebutting a systematic gas-solid difference for N and O ions at v ~ v0 (abstract only). <!-- [verify] title, authors, journal, year: not yet identified -->
