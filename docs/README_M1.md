# Forward RBS simulation, physical artifacts and literature comparison (Member 1)

<!-- TODO (Yuchen), delete this comment before submitting. Items that could not be checked from the sources at hand:
 (1) refs. [2] and [5] were read as abstracts only;
 (2) a paper disputing a gas-solid difference for slow N and O ions was seen as an abstract only and is not cited;
 (3) the launch command of the Streamlit app (Sec. 3.3) must be filled in by the person who owns the app;
 (4) the statement on AI assistance (Sec. 6) must be adjusted to what was really done.
 Image links in this file are relative to the docs/ folder. If this text is pasted into the top-level README.md, add "docs/" in front of every image file name. -->

## 1. Overview

Rutherford backscattering spectrometry (RBS) determines the composition and depth distribution of elements in a thin film from the energy spectrum of light ions (typically 0.5-4 MeV He) scattered backwards from the sample [1]. A simulator that calculates the spectrum from an assumed sample is needed both to plan experiments and to interpret measured spectra. This section documents the forward simulator `src/rbs_sim.py` (single scattering, Rutherford cross section, tabulated stopping power, Bragg additivity), its validation, and two studies of physical effects that a user of RBS software may not notice: the stopping power of oxygen in a solid oxide compared with the gas value (A1) and electron screening of the Rutherford cross section (A2). An optional study (Case B) asks whether surface roughness can mimic La diffusion in a LaAlO<sub>3</sub>/SrTiO<sub>3</sub> film. For each effect we answer three questions: how the spectrum changes, which wrong interpretation can result, and how large the resulting change in the extracted parameter is. The results are compared with the literature on software and database intercomparisons, gas-versus-solid stopping power, screening and plural scattering.

## 2. Introduction: physical background

Three physical ingredients determine an RBS spectrum: the kinematics of the collision, the probability of scattering (cross section), and the energy lost on the way in and out (stopping power) [1].

**Kinematics.** An ion of mass $M_1$ and energy $E_0$ that scatters through the laboratory angle $\theta$ from a target atom of mass $M_2$ at rest leaves with the energy $E_1 = K E_0$ [1], where

$$K = \left[\frac{M_1\cos\theta + \sqrt{M_2^2 - M_1^2\sin^2\theta}}{M_1+M_2}\right]^2 . \qquad (1)$$

$K$ is dimensionless, the masses are in atomic mass units and the energies in keV. Heavier targets give larger $K$, and $K$ changes steeply with $M_2$ for light targets, so the mass resolution is best for light elements [1]. For <sup>4</sup>He at $\theta = 170^\circ$ our code gives $K_\mathrm{C} = 0.2526$, $K_\mathrm{O} = 0.3625$, $K_\mathrm{Si} = 0.5657$, $K_\mathrm{Cu} = 0.7785$ and $K_\mathrm{Au} = 0.9225$. The oxygen signal therefore leaves the sample at only about $0.36\,E_0$, which makes the low-energy stopping power of oxygen important (Sec. 4.3).

**Cross section.** The Rutherford cross section is proportional to $(Z_1 Z_2 / E)^2$ and to $1/\sin^4(\theta/2)$ in the centre-of-mass frame; its laboratory form is Eq. (7) of Ref. [1]. It assumes point nuclei. At low energy it is reduced by electron screening (Sec. 4.4), and at high energy the nuclear force causes deviations. Bozoian's rule of thumb, quoted in [1], gives the energy above which the deviation exceeds 4 %,

$$E_\mathrm{NR}\,[\mathrm{MeV}] = \frac{M_1+M_2}{M_2}\,\frac{Z_1 Z_2}{8}\qquad (Z_1>1), \qquad (2)$$

and Ref. [1] warns that errors of up to 500 keV are possible. Applying Eq. (2) to He gives about 2.5 MeV for O, 4.0 MeV for Si, 9.9 MeV for Sr and 14.7 MeV for La (our calculation). Our default beam energy of 2 MeV is below the estimated threshold for O, but a 3 MeV beam would not be.

**Stopping power.** The ion loses energy to target electrons (electronic stopping, dominant at RBS energies) and to target nuclei. The electronic stopping power rises to a maximum and then decreases with energy [1]. We use the stopping cross section $\varepsilon$ in eV/(10<sup>15</sup> atoms/cm<sup>2</sup>). In a compound, Bragg's rule adds the contributions of the elements [1],

$$\varepsilon_\mathrm{compound} = \sum_i c_i\,\varepsilon_i , \qquad (3)$$

where $c_i$ is the atomic fraction of element $i$. Mayer [1] reports that deviations from Bragg's rule are largest near the stopping maximum and for solid oxides, nitrides and hydrocarbons, of the order of 10-20 %, and that they fall below 2 % for compounds of heavy atoms.

**Detector resolution and straggling.** A silicon detector gives about 12 keV FWHM for 2 MeV He, and electronic energy-loss straggling broadens the signal further [1]. Chu and Liu [2] summarize the history of RBS (abstract only).

## 3. Methods: product description and instructions

### 3.1 What the simulator does

`rbs_sim.py` calculates an ideal spectrum (no detector broadening) in the following steps: the energy of the ion at the boundary of every thin slab on its way in, the kinematic factor of Eq. (1) at each slab, the energy loss on the way out for every element, the Rutherford cross section at the slab energy, and the sum over slabs of the yield spread over the detected-energy interval of each slab. The assumptions are flat and laterally uniform layers, single scattering, Bragg additivity, electronic stopping only, and the Rutherford cross section (optionally with the screening factor of Sec. 4.4). The built-in Bethe stopping formula is only a placeholder; the results in this document use NIST ASTAR tables [7] wherever they exist.

### 3.2 Inputs and outputs

**Table 1.** Main arguments of `simulate(...)`.

| Argument | Meaning | Unit | Default |
|---|---|---|---|
| `E0_keV` | beam energy | keV | 2000 |
| `theta_deg` | scattering angle | degrees | 170 |
| `layers` | list of `Layer(comp, thickness_nm, n_cm3)`: atom fractions, thickness, atomic density | -, nm, atoms/cm<sup>3</sup> | required |
| `Q_uC` | collected charge | $\mu$C | 10 |
| `solid_angle_msr` | detector solid angle | msr | 5 |
| `alpha_deg` | angle of incidence from the surface normal (IBM geometry; exit angle $\beta = 180^\circ - \theta - \alpha$) | degrees | 0 |
| `dz_nm` | slab thickness | nm | 1 |
| `bin_keV` | channel width | keV | 1 |
| `screening` | `None` (pure Rutherford) or `"lecuyer"` | - | `None` |

The function returns a dictionary with the detected-energy axis `E_keV`, the counts per channel `counts` (total and `by_element`), and diagnostic quantities such as the energy of the ion at every slab boundary.

### 3.3 Installation and use

Python 3.9 or later with `numpy` and `matplotlib` is needed. The stopping-power tables must be pasted from NIST ASTAR (helium ions) into `src/data/<Symbol>_ASTAR.txt` (energy in MeV in column 1, electronic stopping power in MeV cm<sup>2</sup>/g in column 2); `load_astar_folder()` reads all tables that are present. A minimal example:

```python
from rbs_sim import *
load_astar_folder()                          # ASTAR tables from src/data
sample = [Layer({"Au": 1.0}, 50, 5.90e22),   # 50 nm Au
          Layer({"Si": 1.0}, 500, 4.99e22)]  # Si substrate
r = simulate(2000, 170, sample)              # 2 MeV He, 170 deg
# r["E_keV"], r["counts"], r["by_element"]["Au"]
```

<!-- TODO: add the launch command of the Streamlit app (folder app/) here. -->

### 3.4 Example result

![Ideal RBS spectra of Au on Si](rbs_demo.png)

**Fig. 1.** Ideal spectra from `src/demo.py` (NIST ASTAR stopping power where available): (a) 50 nm Au on Si, 2 MeV, 170°, with the elements separated and the edges $K E_0$ marked; (b) film thickness (20, 50, 100 nm Au); (c) beam energy (1.5, 2.0, 2.5 MeV); (d) scattering angle (130°, 150°, 170°).

### 3.5 Reproducing the results

Run from the `src` folder:

```
python3 check.py                    # validation of the forward simulator (Sec. 4.1)
python3 check_inverse.py            # Member 2 checks: 36/36 pass with the screening option present
python3 artifact_oxygen_phase.py    # A1: writes artifact_oxygen_phase.png
python3 artifact_oxygen_phase.py --E0 1700 --theta 165
python3 artifact_oxygen_phase.py --thickness 20
python3 artifact_oxygen_phase.py --E0 1000 --effect-scale 0.5
python3 check_chemical_effect.py    # A1: comparison with the measured chemical effect
python3 artifact_screening.py       # A2: writes artifact_screening.png
python3 artifact_caseB.py           # Case B: writes artifact_caseB.png (options --E0 3000, --geometry 7)
```

| File | Purpose |
|---|---|
| `src/rbs_sim.py` | forward simulator; optional argument `screening` |
| `src/check.py` | validation |
| `src/artifact_oxygen_phase.py`, `src/check_chemical_effect.py` | A1 |
| `src/artifact_screening.py` | A2 |
| `src/artifact_caseB.py` | Case B |
| `docs/artifact_oxygen_phase.png`, `docs/artifact_screening.png`, `docs/artifact_caseB.png`, `docs/rbs_demo.png` | Figs. 1-4 |

## 4. Results: validation, literature comparison and artifact studies

### 4.1 Model validation

`check.py` compares the simulator with analytical results (Table 2). The checks use He at 2 MeV and 170° unless stated otherwise.

**Table 2.** Validation of the forward simulator (output of `check.py` with the ASTAR tables of the repository).

| Check | Simulator | Reference | Result |
|---|---|---|---|
| Kinematic factor, forward direction ($\theta = 0^\circ$), Si | 1.0000 | 1 (exact limit) | agrees |
| Kinematic factor, 170°: C, Si, Cu, Au | 0.2526, 0.5657, 0.7785, 0.9225 | Eq. (1) | by construction |
| Au edge energy, 50 nm Au on Si (2 MeV, 170°) | 1845.0 keV | $K E_0$ = 1845.0 keV | agrees |
| Rutherford cross section, Au (2 MeV, 170°) | $8.2055 \times 10^{-24}$ cm<sup>2</sup>/sr | $8.2126 \times 10^{-24}$ cm<sup>2</sup>/sr (heavy-target limit, $1.296\,(Z_1 Z_2/E_\mathrm{MeV})^2/\sin^4(\theta/2)$ mb/sr) | ratio 0.9991 |
| Au signal width, 50 nm Au on Si | 66.17 keV | 65.77 keV (stopping power at the surface energies) | $+0.6$ % |
| Au counts, 50 nm Au on Si | $3.8415 \times 10^{5}$ | $3.7771 \times 10^{5}$ (cross section at $E_0$ for the whole film) | ratio 1.0170 |
| Convergence with slab thickness (1 nm against 0.5 nm) | - | - | ratio of total counts 1.00000 |

The small difference of the cross section from the heavy-target limit is expected, since that limit neglects the finite mass of the projectile. The analytic width uses the stopping power at the surface energies only, so a difference of a few tenths of a percent is expected. The analytic yield uses the cross section at the beam energy for the whole film, whereas the simulation uses the energy at the centre of each slab. Since the cross section grows as $1/E^2$ and the ions lose about 30 keV in 50 nm of Au, the simulated yield should be a little higher, as found (1.7 %). The Bethe placeholder for the stopping power differs strongly from ASTAR for gold (Bethe/ASTAR = 0.24 at 1 MeV and 0.43 at 2 MeV) and by only 2-3 % for silicon, which is why ASTAR tables are used for heavy elements. The checks of Member 2 (`check_inverse.py`, 36 of 36) also pass with the optional screening argument present, so the added argument does not change earlier results.

### 4.2 Comparison with other software and databases

**Software to software.** Barradas *et al.* [4] compared seven ion-beam-analysis codes on identical inputs: DEPTH, GISA, DataFurnace (NDF), RBX, RUMP, SIMNRA and the Monte Carlo code MCERD. The reference RBS case was Si / 200 nm SiO<sub>2</sub> / 50 nm Au with 1.5 MeV He, 150° scattering and 16 keV FWHM resolution.

**Table 3.** Main findings of Ref. [4].

| Aspect | Finding |
|---|---|
| Model class | The analytical codes treat ion paths as straight lines. Only NDF and SIMNRA calculate double scattering, and only MCERD follows binary collisions. |
| Agreement | With the same databases, yields and heights of the reference RBS spectrum agree to 0.12-0.26 % (standard deviation) and edge positions to 0.1-0.7 keV. |
| Source of differences | The largest differences come from the databases (stopping power and cross section), not from the algorithms. |
| Screening | For Sb in Si at 1.5 MeV the correction is 1.3 % of the yield, and the L'Ecuyer and Andersen formulations differ by only 0.04 %. |
| Real data | For Sb-implanted Si (certified fluence $48.1 \times 10^{15}$ atoms/cm<sup>2</sup>) codes with SRIM03 stopping agree with the certified value to $-0.18$ % on average. |
| Plural scattering | Double scattering adds about 0.25 % to the Si yield in this geometry. |
| Roughness | The roughness type is "difficult, and sometimes impossible" to determine from RBS alone. |

For two-dimensional structures, Mayer *et al.* [5] compared four further codes and report agreement at high energy and small energy loss, and larger differences at low energy or grazing incidence (abstract only). Our engine belongs to the class of straight-line, single-scattering analytical codes in [4]. We did not compare it with another code, so agreement at the 0.1-1 % level is an expectation from [4], not a result of this work.

**Database to database.** Our default He stopping power is NIST ASTAR [7], which follows ICRU Report 49 and covers 25 elements and 48 compounds [6]. The common alternative is SRIM [8], which covers all elements. Paul and Schinner [6] compared both with a large body of experimental data (Table 4).

**Table 4.** Mean difference $\Delta \pm \sigma$ between tabulated stopping power and experiment, He in 16 elemental solids [6]. $\Delta$ is the systematic difference and $\sigma$ the scatter, which includes the experimental error.

| $E/A$ (MeV/u) | Data points | ICRU 49 (ASTAR basis) | SRIM 2003 |
|---|---|---|---|
| 0.01-0.1 | 942 | $2.6 \pm 7.9$ % | $3.5 \pm 7.8$ % |
| 0.1-1.0 | 1610 | $0.2 \pm 5.7$ % | $0.5 \pm 5.4$ % |
| 1-10 | 332 | $0.5 \pm 3.4$ % | $-0.1 \pm 3.3$ % |
| all | 2989 | $1.1 \pm 7.6$ % | $1.7 \pm 7.3$ % |

For elemental gases the 0.1-1.0 MeV/u values are $0.3 \pm 3.6$ % (ICRU 49) and $0.3 \pm 3.2$ % (SRIM 2003) [6]. Barradas *et al.* [4] find that SRIM03 reproduces the 1.5 MeV He backscattering yield from Si to 0.6 %. For this work this means: (i) in the RBS energy range both databases have a mean bias below 1 % against experiment and cannot be distinguished statistically; (ii) the choice of database therefore matters much less than the gas-versus-solid assumption of Sec. 4.3, which is about 10 % in our calculation; (iii) ASTAR has no La or Sr table, so Case B interpolates these two elements from neighbouring elements, and SRIM would be the practical source; (iv) we did not compare ASTAR with SRIM point by point, because SRIM was not run, and Table 4 compares each table with experiment, not with each other.

### 4.3 Artifact A1: stopping power of oxygen, gas versus solid

**Assumption in `rbs_sim`.** The default stopping power of oxygen is the NIST ASTAR table for elemental oxygen [7]. The ASTAR composition page for this material lists a density of $1.33151\times10^{-3}$ g/cm<sup>3</sup> and a mean excitation energy of 95 eV, so the table is that of gaseous O<sub>2</sub> (the header of our downloaded file states only "OXYGEN"; the density was checked on the NIST page on 2026-12-09). The effect below is the difference between two tabulated data sets, the ASTAR oxygen (gas) table and the oxygen value deduced from the ASTAR tables of SiO<sub>2</sub> and Si. Oxygen in an oxide is bound in a solid, and the stopping cross section of a bound atom can be lower. As an estimate of the solid value we use Bragg additivity on the ASTAR tables of SiO<sub>2</sub> and Si (SiO<sub>2</sub> = 1 Si + 2 O):

$$\varepsilon_\mathrm{O}^\mathrm{solid}(E) = \frac{\varepsilon_{\mathrm{SiO_2}}(E) - \varepsilon_\mathrm{Si}(E)}{2} . \qquad (4)$$

The value is an estimate derived from two tabulated quantities and inherits their uncertainty.

**Table 5.** Stopping cross section of oxygen for He, in eV/(10<sup>15</sup> atoms/cm<sup>2</sup>).

| $E$ (MeV) | gas | solid | solid/gas |
|---|---|---|---|
| 0.5 | 46.09 | 35.65 | 0.773 |
| 1.0 | 47.21 | 38.99 | 0.826 |
| 1.5 | 41.02 | 38.18 | 0.931 |
| 2.0 | 35.31 | 34.16 | 0.968 |
| 2.5 | 30.92 | 29.39 | 0.950 |

**Table 6.** SiO<sub>2</sub> layer on Si (500 nm Si substrate in the simulation), spectra simulated with gas-phase and solid-phase oxygen data.

| SiO<sub>2</sub> thickness | $E_0$ (keV) | $\theta$ (deg) | O-signal width, gas → solid (keV) | solid/gas | Si edge shift (keV) | O yield, solid/gas | thickness error if gas data are used |
|---|---|---|---|---|---|---|---|
| 100 nm | 2000 | 170 | 45.59 → 41.07 | 0.901 | +3.4 | 0.9997 | $-9.9$ % |
| 100 nm | 1700 | 165 | 47.07 → 42.17 | 0.896 | +4.4 | 0.9995 | $-10.4$ % |
| 20 nm | 2000 | 170 | 9.11 → 8.21 | 0.902 | +0.7 | 0.9999 | $-9.8$ % |

![Oxygen stopping power, gas versus solid](artifact_oxygen_phase.png)

**Fig. 2.** (a) Oxygen stopping cross section for the gas table and for the solid estimate of Eq. (4). (b) Simulated spectrum of 100 nm SiO<sub>2</sub> on Si (2 MeV He, 170°) with each assumption; the small step near 700 keV is the oxygen signal. (c) Difference of the two spectra.

1. **Effect on the spectrum.** With solid-phase data the O signal is about 10 % narrower and the Si edge below the oxide moves up by 0.7-4.4 keV, while the O yield changes by less than 0.05 %.
2. **Wrong interpretation.** An analyst who interprets the spectrum of a solid oxide with gas-phase data underestimates the oxide thickness, because the same energy width is attributed to a thinner layer. The areal density obtained from the yield is unaffected, so the apparent density of the oxide is overestimated by about 11-12 %.
3. **Size.** The thickness error is $-9.8$ % to $-10.4$ % for the conditions in Table 6 and does not depend on the layer thickness, since the width is proportional to it. It is larger than the 3 % difference at 2 MeV because the backscattered O ions leave the sample with only about 0.7 MeV, where the solid/gas ratio is about 0.8.

**Literature support.** The quantity compared here is the one that Bauer *et al.* [9] call the chemical effect in oxides. They define the solid-oxygen stopping cross section of an oxide X<sub>m</sub>O<sub>n</sub> as $(\varepsilon_{X_mO_n} - m\,\varepsilon_X)/n$, the construction of Eq. (4), and note that for oxygen not only the chemical environment but also the physical state changes when it is incorporated into a solid oxide. Their measured chemical effect is largest for He near 370 keV, reaches up to 8-9 % of the stopping cross section of SiO<sub>2</sub> and Al<sub>2</sub>O<sub>3</sub>, becomes smaller towards higher energy, and has an experimental uncertainty of about $\pm 5$ %. They conclude that the effect is smaller for He than for protons but not negligible, so analysis that assumes simple Bragg additivity carries a systematic error [9]. This agrees with the deviations of 10-20 % for solid oxides given in [1]. The data of [9] extend to about 1 MeV. This covers the relevant range, because the oxygen signal is carried by ions that leave the sample with $K_\mathrm{O} E_0$, about 0.7 MeV for a 2 MeV beam and 0.36 MeV for a 1 MeV beam.

**Energy dependence.** The ratio of the solid to the gas stopping cross section is 0.77 (0.5 MeV), 0.83 (1.0 MeV), 0.93 (1.5 MeV), 0.97 (2.0 MeV) and 0.95 (2.5 MeV). The thickness error for 100 nm SiO<sub>2</sub> on Si is $-9.9$ % for a 2 MeV beam and $-13.6$ % for a 1 MeV beam (`--E0 1000`), growing towards low energy as in [9].

**Comparison with the measured effect.** `check_chemical_effect.py` converts the ASTAR tables into the quantity of [9]. The gas-solid difference derived from ASTAR (SiO<sub>2</sub> minus Si, with ASTAR gaseous oxygen) is $\Delta\varepsilon/\varepsilon_{\mathrm{SiO_2}}$ = 18.4 % (0.3 MeV), 16.4 % (0.4), 15.2 % (0.5), 13.6 % (0.7), 11.9 % (1.0), 4.4 % (1.5), 2.0 % (2.0) and 3.0 % (2.5 MeV); for oxygen alone, $(\varepsilon_\mathrm{O,gas} - \varepsilon_\mathrm{O,sol})/\varepsilon_\mathrm{O,gas}$ is 28 % at 0.3 MeV, 17 % at 1.0 MeV and 3 % at 2.0 MeV. Bauer *et al.* measured a maximum of 8-9 % near 0.37 MeV. The ASTAR-derived difference is therefore about twice the measured chemical effect at 0.4 MeV, shows no maximum near 0.37 MeV, and drops abruptly between 1.0 and 1.5 MeV, which suggests that the SiO<sub>2</sub> and the elemental tables are not built in the same way over the whole energy range (not investigated). **The thickness errors above should therefore be read as the size of the difference between two ASTAR-based assumptions and as an upper estimate of the physical gas-solid effect.** If the physical effect is only half as large (`--E0 1000 --effect-scale 0.5`), the 1 MeV thickness error is $-6.8$ % instead of $-13.6$ % (O-signal width 42.18 keV instead of 39.10 keV for the full ASTAR-derived difference and 45.26 keV for gas data). The thickness error for 100 nm SiO<sub>2</sub> at 1 MeV therefore lies between about $-7$ % and $-14$ %.

**Limitations.** The solid value is an estimate, and ASTAR energy grids are coarse near 1-1.5 MeV, so differences of a few percent should not be over-interpreted. The comparison rests on one experimental study [9]. In the simulation the Si substrate is only 500 nm thick, so the O signal sits on an artificially empty background. For a 20 nm layer the O signal is only 8-9 keV wide, below typical detector resolutions of 10-20 keV, so the effect can only be observed in thicker oxides.

### 4.4 Artifact A2: electron screening of the Rutherford cross section

**Assumption in `rbs_sim`.** By default the cross section is the pure Rutherford cross section for point nuclei. Screening of the nuclear charge by the electrons reduces it, most strongly at low energy and for heavy targets. We implemented the correction of L'Ecuyer *et al.* [3] as an optional switch (`screening="lecuyer"`, default `None`, so that all earlier results are unchanged):

$$\frac{\sigma}{\sigma_\mathrm{R}} = 1 - \frac{0.049\, Z_1 Z_2^{4/3}}{E_\mathrm{CM}\ [\mathrm{keV}]},\qquad E_\mathrm{CM} = E_\mathrm{lab}\,\frac{M_2}{M_1+M_2}. \qquad (5)$$

The formula comes from a classical-scattering treatment of a screened nuclear potential (Lenz-Jensen/Thomas-Fermi) in which quadratic terms in the small quantity $0.049\,Z_1 Z_2^{4/3}/E_\mathrm{CM}$ are neglected, so it should only be used when this correction is small. In the original paper the factor does not depend on the scattering angle [3]. Mayer [1] recommends it for scattering angles above 90° and points out that it underestimates the correction for smaller angles, where the angle-dependent form of Andersen *et al.* should be used. The scattering angles used here (150° and 170°) are above 90°, and the code refuses smaller angles. L'Ecuyer *et al.* tested the formula with Bi- and Mn-implanted silicon targets and several ion beams over a wide range of $Z_1/E_0$ and found good agreement [3].

**Checks against the literature.** For 1.0 MeV He on Bi, Eq. (5) gives 35.5 keV in the numerator and a deviation of $35.5/981 = 3.6$ %; L'Ecuyer *et al.* give 35.5 keV and "almost 4 %" [3]. Mayer [1] gives about 3.5 % for 1 MeV He on gold, and Table 7 gives 3.4 %. For Sb in Si at 1.5 MeV, Barradas *et al.* [4] report 1.3 % and Eq. (5) gives 1.3 %.

**Table 7.** Screening factor $\sigma/\sigma_\mathrm{R}$ for He.

| $E$ (MeV) | O | Si | Cu | Ag | Au |
|---|---|---|---|---|---|
| 0.5 | 0.9961 | 0.9924 | 0.9814 | 0.9655 | 0.9322 |
| 1.0 | 0.9980 | 0.9962 | 0.9907 | 0.9828 | 0.9661 |
| 1.7 | 0.9988 | 0.9978 | 0.9945 | 0.9899 | 0.9801 |
| 2.0 | 0.9990 | 0.9981 | 0.9954 | 0.9914 | 0.9831 |
| 3.0 | 0.9993 | 0.9987 | 0.9969 | 0.9943 | 0.9887 |

**Table 8.** 20 nm Au film on Si: Au yield with screening relative to the pure Rutherford yield, and the resulting overestimate of the areal density when screening is neglected.

| $E_0$ (keV) | $\theta$ (deg) | Au yield ratio | areal density overestimated by |
|---|---|---|---|
| 500 | 170 | 0.9313 | 7.4 % |
| 1000 | 170 | 0.9658 | 3.5 % |
| 1700 | 165 | 0.9800 | 2.0 % |
| 2000 | 170 | 0.9830 | 1.7 % |

![Electron screening of the Rutherford cross section](artifact_screening.png)

**Fig. 3.** (a) Screening factor versus He energy for five target elements. (b) Ratio of the Au yield with and without screening for a 20 nm Au film on Si versus beam energy ($\theta = 170^\circ$). (c) Au signal at $E_0 = 1$ MeV with and without screening; edge positions and widths are identical.

1. **Effect on the spectrum.** Screening scales the yield by an energy-dependent factor. The spectral shape and the edge positions are unchanged. The scale factor is slightly below $F(E_0)$ because the ions lose energy in the film before they scatter.
2. **Wrong interpretation.** Neglecting screening overestimates the areal density of heavy elements by the percentages in Table 8. It also biases heavy-to-light composition ratios: from Table 7 the Au/Si areal density ratio is overestimated by about 1.5 % at 2 MeV and 6.5 % at 0.5 MeV.
3. **Size.** For Au the effect is 1.7 % at 2 MeV, 3.5 % at 1 MeV and 7.4 % at 0.5 MeV; for Si it is only 0.2 % at 2 MeV and 0.8 % at 0.5 MeV. The effect is negligible for light elements at 2 MeV and above but not for heavy elements or low beam energies.

**Limitations.** The formula was taken from the literature and was not validated against another code in this work. The default screening correction of SIMNRA, which Member 2 used for the HZDR comparison, is the Andersen formula, not L'Ecuyer (SIMNRA manual, section 3.5.3), but the two differ by only 0.04 % in the Sb case of [4]. The formula should not be extrapolated far below 0.5 MeV.

**Table 9.** Summary of A1 and A2.

| Artifact | Effect on the spectrum | Possible wrong interpretation | Size of the parameter change |
|---|---|---|---|
| Oxygen stopping power, gas vs. solid | O signal about 10 % narrower; Si edge below the oxide shifted by 0.7-4.4 keV; O yield unchanged | Oxide thickness underestimated, apparent density overestimated | $-7$ % to $-14$ % in thickness for 100 nm SiO<sub>2</sub> (upper bound $-9.9$ % at 2 MeV, $-13.6$ % at 1 MeV from the ASTAR tables) |
| Electron screening (L'Ecuyer) | Yield of heavy elements reduced; shape and edges unchanged | Areal density of heavy elements overestimated, heavy/light ratios biased | Au: 1.7 % (2 MeV) to 7.4 % (0.5 MeV); Si: 0.2 % (2 MeV) |

### 4.5 Case B (optional): can roughness fake a La-diffusion signal in LaAlO<sub>3</sub>/SrTiO<sub>3</sub>?

**Experimental basis.** Chambers *et al.* [11] measured 25 u.c. LaAlO<sub>3</sub> on SrTiO<sub>3</sub> with 2 MeV He<sup>+</sup> at 60° incidence and 150° scattering. They found counts between 1700 and 1760 keV, in the valley between the La and Sr signals, which should be empty for an abrupt interface; without La indiffusion their fit in the valley was poor. At 2 MeV the fitted La tail extends about 100 nm into SrTiO<sub>3</sub> and overlaps the Sr peak, and a 3 MeV spectrum puts the end of the La profile at about 50 nm. They tested three artifacts experimentally: pile-up (no effect up to 15 nA; the valley yield grows only at 30 nA), straggling (the La tail does not change with film thickness, 8-18 nm) and plural scattering (valley counts almost equal at 2 and 3 MeV, slightly higher at 1 MeV), and concluded that none of them explains the valley. As a control, a Sn-Zn oxide film on SiO<sub>2</sub>/Si, where no intermixing is expected, shows a symmetric Sn peak and no valley counts. Roughness is not tested directly in their RBS analysis: they refer to RHEED oscillations and AFM terraces for layer-by-layer growth, and they discuss interface roughness only for ARXPS data of 4 u.c. films. Our study therefore adds one thing, a calculation of how much valley signal roughness alone can give in the same geometry.

**Models** (single scattering, same engine as `rbs_sim.py`, 15 keV FWHM Gaussian resolution, script `src/artifact_caseB.py`): (i) abrupt flat 25 u.c. film; (ii) rough film, Gaussian thickness spread $\sigma$ = 1-10 u.c., spectrum = weighted sum of flat-film spectra; (iii) La/Sr cation swap, a fraction $f$ of the film La forming an exponential tail of decay length $L$ in SrTiO<sub>3</sub>. We assumed 2 MeV, 60° incidence, 150° scattering, 20 $\mu$C and 5 msr.

![Roughness versus La diffusion](artifact_caseB.png)

**Fig. 4.** (a) Roughness only (Gaussian thickness spread). (b) La diffusion into SrTiO<sub>3</sub> for three assumed profiles. The grey band is the La-Sr valley (1696-1760 keV). (c) Counts in the valley.

**Table 10.** Counts in the La-Sr valley (1696-1760 keV; ASTAR stopping with La and Sr interpolated).

| Model | Valley counts |
|---|---|
| abrupt | 1 |
| roughness $\sigma$ = 1, 2, 3, 5, 10 u.c. | 1, 1, 2, 4, 35 |
| diffusion $f$ = 5 %, $L$ = 10 nm | 509 |
| diffusion $f$ = 10 %, $L$ = 20 nm | 2101 |
| diffusion $f$ = 20 %, $L$ = 20 nm | 4192 |

1. **Effect on the spectrum.** Roughness only smears the La back edge and the Sr front edge; La can never appear deeper than the thickest part of the film, so the valley stays essentially empty. Diffusion adds a smooth tail on the low-energy side of La that fills the valley.
2. **Wrong interpretation.** A valley count or broadened edge may be read as diffusion when it is roughness, or the reverse. Valley counts, not edge width, are the discriminating feature.
3. **Size.** Even $\sigma$ = 10 u.c. (about 3.8 nm) adds only 35 counts, 15-100 times fewer than the diffusion cases. Changing the La and Sr stopping power by $\pm 10$ % changes the $f$ = 10 % valley counts by only about $\pm 4$ % (2018-2180).

**Roughness in RBS simulation.** Malinsky *et al.* [12] simulate RBS spectra of rough samples (2 MeV He, 15 keV detector resolution) by summing many ion trajectories over a polyline surface. They conclude that neglecting roughness may seriously mislead the analysis. For a rough layer on a smooth substrate the heavy-element signal acquires a low-energy asymmetry, and for a smooth layer on a rough substrate extra low-energy satellites appear above about 30-40° incidence, because the ion crosses the layer more than once. Our thickness-spread model corresponds to the first type only and treats every ion as crossing the film once. It does not describe repeated crossings at 60° incidence or the lateral size of the roughness, so our valley counts for roughness are not an upper bound for rough *interfaces*. The roughness in [12] (about 50 nm Au layers with 40 nm wide features) is also much larger than our $\sigma$ of 1-10 u.c. (0.4-4 nm).

**Limitations.** ASTAR has no La or Sr table (stopping is interpolated in $Z$ from Cu/Ag and Ag/Au; a $\pm 10$ % test is included). Plural scattering and pile-up are not modelled; Chambers *et al.* test both experimentally [11]. The parameters $f$ and $L$ are assumed, not fitted: the fitted La profile of [11] (Table 3 there, for example 0.3 at.% La in a layer 5-11 nm below the interface, about 1.5 % of the A sites) is smaller than our cases ($f$ = 5-20 %), so our diffusion counts must not be read as a fit of their data, and we did not repeat Case B with their profile.

### 4.6 Plural scattering (literature discussion only)

`rbs_sim.py` treats each ion as travelling on straight lines to one scattering point. Eckstein and Mayer [10] calculated spectra of about 100 nm Au on Si with the Monte Carlo code TRIM.SP (all collisions; 0.5 and 1 MeV He; 165°) and compared them with measurements and with SIMNRA in the single- and dual-scattering approximations.

- **Effect on the spectrum.** A nearly flat background below the low-energy edge of the heavy-element signal, a less steep low-energy slope of the Au peak, and a modified Si signal, because ions backscattered from Si are also deflected in the Au layer. The background comes mainly from ions first scattered nearly parallel to the surface and then towards the detector.
- **Size.** At 0.5 MeV single scattering fails clearly (the background is not reproduced at all); at 1 MeV the effect is smaller and single scattering describes the spectrum relatively well. The dual-scattering approximation reproduces the background of high-$Z$ elements to within about 30 % for exit angles near the surface normal, and fails progressively for more grazing exit angles.
- **Other measurements.** Double scattering changes the Si yield by 0.25 % [4]; plural scattering contributes about 0.1 % of the Au peak height for a 50 nm Au layer [12]; and it does not explain the La-Sr valley in [11].
- **Possible wrong interpretation (our inference, not stated in [10]).** A single-scattering fit of a spectrum that contains a plural-scattering background would attribute that background to something else, such as a thicker or intermixed layer. We did not test this.

We did not implement plural scattering.

### 4.7 How well is each result supported?

**Table 11.** Support of our results by the literature.

| Result | Support | Strength |
|---|---|---|
| Screening formula and its size (Au 3.4 % at 1 MeV, Bi 3.6 %, Sb in Si 1.3 %) | [1], [3], [4] agree with our values | Strong |
| Kinematics, cross section and Bragg additivity in the simulator | [1]; validation in Table 2 | Strong |
| ASTAR as the stopping-power database | [6] (mean bias below 1 %, scatter about 5 %) | Strong |
| Single scattering is adequate for simple RBS | [4], [10] (at 1 MeV and above, near-normal geometry) | Medium |
| A gas-solid difference of oxygen stopping exists | [9], [1] | Partial: the ASTAR-derived size is about twice the measured one |
| Thickness error $-7$ % to $-14$ % for 100 nm SiO<sub>2</sub> | our calculation; range from the scale test | Our estimate, bounded above by the ASTAR data |
| La diffusion fills the La-Sr valley | [11] explains the measured valley with La diffusion | Medium (qualitative) |
| Roughness alone does not fill the valley | our calculation; [12] supports the roughness model type only | Weak (not verified in the literature) |

## 5. Discussion: limitations, competing techniques and future improvements

**Limitations of the model.** The simulator uses single scattering, the Rutherford cross section (above about 2.5 MeV for He on O the nuclear force matters, Eq. (2)), the electronic stopping power from tables, Bragg additivity, and no straggling or detector response in the engine. The artifact results depend on tabulated stopping power: A1 on the estimate of Eq. (4), Case B on interpolated La and Sr values. The gas-solid comparison rests on one experimental study [9]; another paper disputing a gas-solid difference for slow N and O ions was seen only as an abstract and is not cited. We ran no direct comparison with SIMNRA or SRIM.

**Competing techniques.** RBS is quantitative without reference samples, non-destructive, has a depth resolution of the order of several nm and a sensitivity for heavy elements of the order of ppm, but a low sensitivity for light elements, which is why it is often combined with nuclear reaction analysis or elastic recoil detection analysis [1]. For the interface studied in Case B, Chambers *et al.* [11] combined RBS with ToF-SIMS, HAADF-STEM/EELS, angle-resolved XPS and medium-energy ion scattering (MEIS), and give some trade-offs: ToF-SIMS is very sensitive but destructive, needs standards for absolute concentrations and can show spurious film atoms in the substrate through knock-on [11]. The overlap of the La tail with the Sr signal in RBS (Sec. 4.5) shows where a second technique or a different beam energy is needed.

**Future improvements.** (i) Repeat Case B with the fitted La profile of [11] and at 3 MeV (`--E0 3000`). (ii) Add double scattering or a Monte Carlo option and non-Rutherford cross sections for oxygen above about 2.5 MeV. (iii) Add the angle-dependent Andersen screening for scattering angles below 90°. (iv) Replace the interpolated La and Sr stopping power by SRIM data. (v) Compare spectra with SIMNRA and with measured data. (vi) Model repeated crossings of rough interfaces at oblique incidence.

## 6. Use of AI assistance

<!-- TODO (Yuchen): adjust this statement to what was really done. -->
The code of the artifact scripts, the literature reading and the drafting of this text were done with the assistance of Claude (Anthropic). All numbers in this document come from the scripts listed in Sec. 3.5 or from the cited sources.

## References

[1] M. Mayer, "Rutherford Backscattering Spectrometry (RBS)," lectures given at the Workshop on Nuclear Data for Science and Technology: Materials Analysis, Trieste, 19-30 May 2003, Max-Planck-Institut für Plasmaphysik, Garching, Germany, report LNS0822003.

[2] W. K. Chu and J. R. Liu, Mater. Chem. Phys. **46**, 183 (1996), https://doi.org/10.1016/S0254-0584(97)80012-0.

[3] J. L'Ecuyer, J. A. Davies, and N. Matsunami, Nucl. Instrum. Methods **160**, 337 (1979).

[4] N. P. Barradas *et al.*, Nucl. Instrum. Methods Phys. Res., Sect. B **262**, 281 (2007), https://doi.org/10.1016/j.nimb.2007.05.018.

[5] M. Mayer, P. Malinsky, F. Schiettekatte, and Z. Zolnai, Nucl. Instrum. Methods Phys. Res., Sect. B **385**, 65 (2016), https://doi.org/10.1016/j.nimb.2016.08.010.

[6] H. Paul and A. Schinner, Nucl. Instrum. Methods Phys. Res., Sect. B **227**, 461 (2005), https://doi.org/10.1016/j.nimb.2004.10.007.

[7] M. J. Berger, J. S. Coursey, M. A. Zucker, and J. Chang, *Stopping-Power and Range Tables for Electrons, Protons, and Helium Ions (ESTAR, PSTAR, ASTAR)*, NIST Standard Reference Database 124 (NISTIR 4999; data content updated July 2017 by S. M. Seltzer and P. M. Bergstrom), https://doi.org/10.18434/T4NC7P (ASTAR tables retrieved 4 December 2026).

[8] J. F. Ziegler, M. D. Ziegler, and J. P. Biersack, Nucl. Instrum. Methods Phys. Res., Sect. B **268**, 1818 (2010), https://doi.org/10.1016/j.nimb.2010.02.091.

[9] P. Bauer, R. Golser, D. Semrad, P. Maier-Komor, F. Aumayr, and A. Arnau, Nucl. Instrum. Methods Phys. Res., Sect. B **136-138**, 103 (1998).

[10] W. Eckstein and M. Mayer, Nucl. Instrum. Methods Phys. Res., Sect. B **153**, 337 (1999), https://doi.org/10.1016/S0168-583X(98)01011-8.

[11] S. A. Chambers, M. H. Engelhard, V. Shutthanandan, Z. Zhu, T. C. Droubay, L. Qiao, P. V. Sushko, T. Feng, H. D. Lee, T. Gustafsson, E. Garfunkel, A. B. Shah, J.-M. Zuo, and Q. M. Ramasse, Surf. Sci. Rep. **65**, 317 (2010).

[12] P. Malinsky, V. Hnatowicz, and A. Mackova, Nucl. Instrum. Methods Phys. Res., Sect. B **371**, 101 (2016), https://doi.org/10.1016/j.nimb.2015.10.001.
