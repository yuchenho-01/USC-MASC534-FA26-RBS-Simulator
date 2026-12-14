# Inverse RBS analysis: film thickness and composition from measured spectra (Member 2)

**USC MASC 534 – Fall 2026 · Team project *RBS Simulator* · Member 2: Yukai Jin (GitHub [SHirakawa7865](https://github.com/SHirakawa7865)) · Objectives 2 and 3**

## 1. Abstract

Rutherford backscattering spectrometry (RBS) counts how many atoms of each element a film contains per unit area,
but turning a measured spectrum into areal densities, thicknesses and compositions needs a physical model, an energy
calibration and assumptions that the spectrum itself cannot check. This section describes the inverse half of our
tool: a Python module (`src/rbs_inverse.py`) and a Streamlit page that fit measured spectra with the forward model of
Objective 1 and report areal density, thickness and composition with counting and systematic uncertainties, together
with a test of whether each fitted quantity is actually determined by the counts. We validated the analysis on
synthetic spectra with known answers, on five blind tests with hidden parameters, and on 46 measured spectra of
Fe / Au / Cr / SiO₂ / Si from the HZDR Ion Beam Center that come with the authors' own SIMNRA analyses. Against those
analyses our Au areal densities are 4.1 ± 2.3 % higher and our total Fe 3.5 ± 2.9 % lower (mean ± SD, 46 spectra), and
the main causes of these offsets are identified. The largest effects are silent: oxygen stopping from the gas-phase table instead
of the solid gives O/Si = 1.80 instead of 2.02 for the buried thermal oxide at the same goodness of fit, and a
stopping-power error passes fully into every areal density when the dose is fitted from the substrate. In the Case A
spectra (Nichterwitz *et al.*, 2022), scaling the fixed oxide cap by ±25 % moves the Fe layer by 6–22 % but total Fe by
at most 1.1 % in seven of eight spectra: standard RBS fixes total Fe, not its split between oxide and metal.

## 2. Introduction: physical background

An RBS spectrum is a histogram of the energies of light ions (here ⁴He at 1.7–2 MeV) scattered backwards from the
sample [1]. The forward model of Objective 1 (Member 1, `src/rbs_sim.py`) predicts that histogram from an assumed
sample; the inverse analysis runs it backwards. It inverts the four relations below and combines them in a
full-spectrum fit.

**Kinematics and element identification.** An ion of mass $M_1$ and energy $E_0$ scattered through the laboratory
angle $\theta$ by a target atom of mass $M_2$ at the surface leaves with $E_1 = KE_0$ [1], where

$$K = \left[\frac{M_1\cos\theta + \sqrt{M_2^2 - M_1^2\sin^2\theta}}{M_1+M_2}\right]^2 . \qquad (1)$$

A signal edge at $E_\mathrm{edge}$ therefore gives $K = E_\mathrm{edge}/E_0$ and, by inverting Eq. (1), the mass
$M_2$. This holds only for atoms at the surface: ions that reach a buried layer lose energy on the way in and out, so
its edge lies below $KE_0$ and Eq. (1) returns a mass that is too small (Sec. 4.3).

**Energy loss: the width method.** With the stopping cross section $\varepsilon$ in eV per 10¹⁵ atoms/cm², a surface
film of areal density $Nt$ gives a signal of width

$$\Delta E = [\varepsilon]_0\,Nt, \qquad [\varepsilon]_0 = \frac{K\,\varepsilon(E_0)}{\cos\alpha} + \frac{\varepsilon(KE_0)}{\cos\beta} \qquad (2)$$

in the surface-energy approximation [1], where $\alpha$ and $\beta = 180^\circ - \theta - \alpha$ are the angles of
incidence and exit from the surface normal. We measure $\Delta E$ between the half-maximum points of the two edges and
invert $\Delta E(Nt)$ with the full energy-loss integral and NIST ASTAR stopping powers [2]; for compounds the
stopping cross sections of the elements are added (Bragg's rule).

**Yield: the area method.** The number of counts in the signal of element $X$ is

$$A_X = \frac{Q\Omega\,\bar\sigma_X\,(Nt)_X}{\cos\alpha} \quad\Longrightarrow\quad (Nt)_X = \frac{A_X\cos\alpha}{Q\Omega\,\bar\sigma_X} , \qquad (3)$$

where $Q\Omega$ is the number of incident ions times the detector solid angle (ions × sr) and $\bar\sigma_X$ the
Rutherford cross section in cm²/sr averaged over the ion energies inside the layer (iterated, because those energies
depend on $Nt$) [1]. The area method needs $Q\Omega$ but not the stopping power, to first order.

**Composition.** For two elements A and B with separated signals in one thin layer, the dose and the stopping power
cancel:

$$\frac{N_A}{N_B} = \frac{A_A/\sigma_A}{A_B/\sigma_B} . \qquad (4)$$

**Full-spectrum fit.** The whole spectrum in a window is fitted by minimising the Poisson deviance

$$D = 2\sum_i\left[y_i\ln\frac{y_i}{\mu_i} - (y_i-\mu_i)\right] \;\longrightarrow\; \min, \qquad \mu_i = S_i(\mathbf{p}) + b , \qquad (5)$$

where $y_i$ are the measured counts in channel $i$, $S_i$ is the forward model with Gaussian detector resolution
evaluated on the fitted energy axis, and $b$ is a flat background. The free parameters $\mathbf{p}$ are the areal
densities of the layers, the compositions of two-element layers, the dose $Q\Omega$, the energy calibration (offset
and gain), the resolution (FWHM) and $b$. Counting errors follow from the Fisher information of the Poisson counts,

$$F_{ab} = \sum_i\frac{1}{\mu_i}\,\frac{\partial\mu_i}{\partial p_a}\,\frac{\partial\mu_i}{\partial p_b}, \qquad \sigma_a = \sqrt{\left(F^{-1}\right)_{aa}} , \qquad (6)$$

and the goodness of fit is reported as

$$\chi^2_\mathrm{red} = \frac{1}{n-k}\sum_i\frac{(y_i-\mu_i)^2}{\mu_i} \qquad (7)$$

for $n$ channels and $k$ fitted parameters. *Converged is not the same as determined*: an optimiser can stop
"successfully" at a value the counts say nothing about (a window without the layer's signal, or a film much thinner
than the resolution with the dose free, where only dose × $Nt$ is fixed). After every fit, each parameter is therefore
tested with $F$: it is *not determined* if the expected counts do not depend on it, if it lies in a direction of $F$
with zero curvature, if it stops at a bound, or if its counting error exceeds a limit (areal density 50 %, fraction
0.2, dose 30 %, resolution 50 %, offset 20 keV, gain 0.01), and *poorly determined* above 20 %, 0.05, 5 %, 15 %,
3 keV and 0.002 or when it is nearly degenerate with another parameter. Quantities that are not determined are not
shown.

**From areal density to thickness.** RBS measures atoms per area. A thickness needs the atomic density $n$:

$$t_\mathrm{nm} = 10^{7}\,\frac{Nt}{n}, \qquad n = \frac{\rho\,N_\mathrm{A}}{\bar M} , \qquad (8)$$

with $Nt$ in atoms/cm², $n$ in atoms/cm³, the mass density $\rho$ in g/cm³ and the mean atomic mass $\bar M$ in g/mol.
The spectrum contains no information about $\rho$.

**Oxygen stopping in a solid.** ASTAR's oxygen table is for O₂ gas; in a solid oxide the stopping per O atom is lower
(the solid–gas difference [3]). With gaseous O, Bragg's rule gives SiO₂ stopping 3–14 % above ASTAR's own SiO₂ table
for 1.7–0.6 MeV He. We therefore derive solid-phase oxygen stopping from the SiO₂ and Si tables,

$$\varepsilon_\mathrm{O,solid} = \tfrac{1}{2}\left(3\,\varepsilon_{\mathrm{SiO_2}} - \varepsilon_\mathrm{Si}\right) , \qquad (9)$$

and treat gas versus solid as a systematic test. This choice applies only inside the inverse analysis.

**Rough layers** (artifact study, Sec. 4.4). Following Mayer [4], a rough layer is a distribution of local areal
densities $d$ with mean $\bar d$ and standard deviation $\sigma$, taken as a Gamma distribution,

$$p(d) = \frac{\beta^{\alpha} d^{\alpha-1} e^{-\beta d}}{\Gamma(\alpha)}, \qquad \alpha = \frac{\bar d^{2}}{\sigma^{2}}, \quad \beta = \frac{\bar d}{\sigma^{2}} , \qquad (10)$$

and the spectrum is the average of flat-layer spectra at 16 equal-probability thicknesses (roughness parameter
$r = \sigma/\bar d$).

**Robustness of a claim.** For a published or measured effect we use

$$R = \frac{|\text{claimed effect}|}{\sqrt{\sum_k u_k^2}} , \qquad (11)$$

with only the uncertainty terms $u_k$ that do not cancel for that kind of claim (absolute values carry all
systematic terms; sample-to-sample differences only those that vary between spectra). $R \ge 3$: robust;
$1 \le R < 3$: marginal; $R < 1$: not supported by RBS alone.

**Assumptions.** Flat, laterally uniform layers; single scattering; Rutherford cross section without electron
screening (about 2 % for Au and 0.5 % for Fe at 1.7 MeV [5]); Bragg additivity; electronic stopping from ASTAR;
Gaussian detector resolution; Poisson counting noise; a flat background. Energy straggling, pile-up shape, plural
scattering and the low-energy detector tail are not modelled.

**TABLE I.** Uncertainty budget (1σ). Terms are added in quadrature; each systematic term is obtained by repeating the
whole fit with the perturbed input, which keeps the correlations inside the fit.

| Source | 1σ used | Basis | How it enters |
|---|---|---|---|
| Counting statistics | from the fit | Poisson likelihood | Eq. (6) |
| Stopping power | 4 % (assumed input) | experimental He stopping data carry 2.2–5.5 % total uncertainty [6] | fit repeated with stopping × 1.04 |
| Dose (ions × sr) | 3 % when taken from the charge (assumed input); about 1 % needs a dedicated calibration [7] | — | fit repeated with dose × 1.03; replaced by the stopping term when the dose is fitted from the substrate |
| Detector resolution | fitted | — | free parameter |
| Element identification | — | mass resolution | analysis repeated with the next candidate |
| Film density (nm only) | 3 % (assumed) | — | Eq. (8) |

## 3. Methods: product description and instructions

### 3.1 What the product does

The page *Thickness and composition* (`app/pages/2_Thickness_and_Composition.py`, part of the team app) runs the
analysis of Sec. 2 interactively; the same functions run in batch from `src/rbs_inverse.py`. The page has six tabs:

1. **① Elements** – edges and element candidates within ±2σ of the edge mass (Eq. 1), on the fitted energy
   calibration once a fit exists; the substrate edge is recognised and the energy loss in the layers above it is
   computed from the fitted layers (Sec. 4.3).
2. **② Thickness: fit the layers** – layer table → full-spectrum fit (Eq. 5) with counting, stopping and dose
   uncertainties; areal densities and thicknesses; independent area check (Eq. 3) and width check (Eq. 2) where the
   signal is wide enough; spectrum, fit and residuals; comparison with the SIMNRA fit for bundled spectra.
3. **③ Composition** – compositions of two-element layers; the area ratio (Eq. 4) only for separated signals; refit
   with gas-phase oxygen stopping.
4. **④ Assumptions & formats** – model assumptions, fit checks and accepted file formats.
5. **⑤ Physical model** – the core formulas of this section.
6. **⑥ Measured-data results** – Fig. 5 of this section.

### 3.2 Installation and launch

Python 3.10 or later.

```bash
git clone https://github.com/yuchenho-01/USC-MASC534-FA26-RBS-Simulator.git
cd USC-MASC534-FA26-RBS-Simulator
python -m pip install -r requirements-m2.txt                # numpy, scipy, matplotlib, pandas, altair, streamlit>=1.51
streamlit run app/streamlit_app.py                          # team app; choose "Thickness and composition"
streamlit run app/pages/2_Thickness_and_Composition.py      # this page alone
```

The browser opens at http://localhost:8501. The page starts with a bundled measured spectrum (18_04_09/KL_83_1); on
tab ② press **Fit the spectrum** (the first fit can take a few minutes; results are cached). Use the browser at 100 % zoom; at 125 % the results table needs
horizontal scrolling.

### 3.3 Inputs

**TABLE II.** Inputs of the page (sidebar and tab ②).

| Input | Unit | Default | Notes |
|---|---|---|---|
| Spectrum source | — | measured (HZDR, 46 bundled) | also: upload (HZDR raw, SIMNRA 5.x `.nra`, `energy_keV, counts`, or `channel, counts` with a calibration), five blind tests, synthetic generator |
| Beam energy $E_0$, scattering angle $\theta$, incidence angle $\alpha$ | keV, deg | from the file (1700, 170, 0) | |
| Detector resolution | keV FWHM | from the file (16–17) | starting value; fitted by default |
| Dose | ions × sr | fitted from the substrate signal | or from charge (µC) × solid angle (msr) for He⁺ |
| Layer stack | per layer: composition, starting $Nt$ (10¹⁵ at/cm²), fit Nt, fit fraction, density (g/cm³) | from the SIMNRA file (layer order only) | presets for single films, oxides and alloys; starting values need not be good (a coarse search runs first) |
| Fit window, free calibration / resolution / background | keV | 480–1650 keV for KL_83_1 | |
| Oxygen stopping | — | solid (Eq. 9) | gas for comparison |
| Uncertainty assumptions | % | stopping 4, dose 3, density 3 | Table I |

A result is shown only while the spectrum, measurement conditions, dose entry, layer table, window, free parameters
and oxygen stopping are those it was fitted with; otherwise the page says what changed and asks for a new fit.

### 3.4 Outputs and an example

![The page after a fit](figures/fig_m2_app.png)

**FIG. 1.** Tab ② after fitting the measured spectrum KL_83_1 (1.7 MeV ⁴He⁺, 170°). Top: the layer table and fit
options. Metrics: χ²_red = 10.25, optimiser converged, all parameters determined, fitted FWHM 17.5 keV, fitted dose
1.946 × 10¹¹ ions × sr (from the generic starting value 2.0 × 10¹¹). Table: areal densities with counting, stopping and total errors, thicknesses for the
densities in the table, e.g. Au 61.97 ± 2.43 × 10¹⁵ at/cm² (10.49 ± 0.52 nm) and Fe 59.14 ± 2.14 × 10¹⁵ at/cm²
(6.97 ± 0.33 nm). Not shown: the independent checks (Au signal area 62.76, +1.3 % from the fit; Fe width method not
used because the Fe signal, 21.9 keV, is narrower than 2 × FWHM) and the spectrum with fit and residuals.

### 3.5 Data

46 standard (vacuum) RBS spectra of electrodeposited Fe on Au / Cr / SiO₂ / Si(100) (1.7 MeV ⁴He⁺, 170°, two at
165°, about 10⁶ counts each) with the authors' SIMNRA 5.x projects [8], redistributed unchanged under CC BY 4.0 from the
RODARE record of Ref. [9] (`data/real_hzdr/`). We take the layer order and, in 43 capped samples, the fixed Fe₀.₄O₀.₆
cap of 40 × 10¹⁵ at/cm² from the authors; everything else is fitted from generic starting values. Five synthetic blind
spectra with a hidden answer key are in `data/test_spectra/`.

### 3.6 Tests and reproduction

```bash
cd src
python check_inverse.py                                   # 36 self-checks of the analysis (~2 min)
python check_page.py [--full]                             # scripted run of the page: 31 checks, 43 with --full
python check_artifacts.py                                 # 29 checks of screening, roughness, intermixing
python validate_real_data.py run ../data/real_hzdr        # Table IV, Fig. 5 (~30 min)
python validate_real_data.py cap ../data/real_hzdr        # oxide-cap sensitivity
python validate_real_data.py fwhm ../data/real_hzdr       # resolution fixed at the header value
python validate_thickness.py                              # Figs. 2-3
python validate_composition.py                            # composition studies
python make_blind_tests.py && python analyze_blind.py     # Table III
python artifact_study.py matrix && python artifact_study.py plot      # Table V, Fig. 6
python case_a_audit.py cap_residuals && python case_a_audit.py plot_cap   # Fig. 7
python robustness.py                                      # Eq. (11) for Case A
```

Every number in Sec. 4 comes from these scripts and their output files in `docs/results/`. Details beyond this
section: `docs/M2_methods_results.md` and `docs/M2_artifacts_results.md`.

## 4. Results: quantitative analysis and validation

### 4.1 Synthetic spectra with known answers

Spectra generated with the forward model, Gaussian resolution and Poisson noise (2 MeV ⁴He⁺, 170°, 15 keV FWHM,
10 µC × 5 msr unless stated) test how the methods behave when inputs are perturbed. Because generation and analysis
share the same physics, they do not test missing physics; the measured spectra of Sec. 4.2 do.

![Thickness methods](figures/fig_m2_thickness_methods.png)

**FIG. 2.** (a) Synthetic Au films on Si; arrows mark the signal width $\Delta E = [\varepsilon]Nt$ of Eq. (2).
(b) Mean ± SD of 12 noisy spectra per thickness for the three methods (known dose). Shaded: $\Delta E$ smaller than
the FWHM.

* **Which method works when.** The width method overestimates $Nt$ by 66 % at 10 nm, 176 % at 5 nm and still 17 % at
  20 nm ($\Delta E$ = 26 keV); for Au, $\Delta E$ equals the 15 keV FWHM at about 11 nm, and from 50 nm on the
  method is within 0.3 %. The area method and the full fit deviate by less than 0.15 % on average from 2 to 200 nm.
  The page therefore refuses the width method when the signal is narrower than 2 × FWHM.

![Uncertainty studies](figures/fig_m2_thickness_uncertainty.png)

**FIG. 3.** (a) Scatter of 12 spectra versus counts in the Au signal; dashed: 1σ predicted by Eq. (6). (b) A 20 nm Au
film at different resolutions. (c) Spectra generated with stopping 5 % below or above the tables, analysed with the
tables.

* **Counting statistics.** The precision follows $1/\sqrt{N}$, from 1.7 % (fit) or 2.7 % (area) with 3 × 10³ counts to
  0.08 % with 9 × 10⁵ counts, and the error bars from Eq. (6) match the observed scatter.
* **Resolution.** A fit that assumes 15 keV is biased by −11 % if the true FWHM is 8 keV and by +40 % if it is
  30 keV; with the FWHM fitted the bias is below 0.2 %.
* **Stopping power.** A 5 % stopping error moves the width result by 5 % and the area result by 0.06 %; the full fit
  with known dose moves by 4 %, and with the dose fitted from the substrate by the full 5 %.
* **Composition.** Ti, Cr, Fe and Cu are identified uniquely (mass ± 0.3–0.5 u); near Au one FWHM spans 20 u (Pt, Au,
  Ir). For separated Au–Ag signals (25 nm films) the area ratio and the fit recover the Au fraction with a mean
  deviation below 0.0003 and a scatter of 0.0003–0.0015. When the signals
  touch (100 nm Au₀.₃Ag₀.₇) a naive split gave $x_\mathrm{Au}$ = 0.006, so the page refuses Eq. (4) there and keeps
  the fit (0.3005 for the true 0.3000). For TiO₁.₉ on Si, where the O signal sits on the substrate, the fit recovers
  O/Ti within 2 % (20–80 nm) while a straight background under the O peak scatters by 7–50 %.

**TABLE III.** Blind tests: five spectra generated with hidden dose (±1–2.5 %), resolution (14–16.5 keV instead of
15), calibration offset (a few keV) and stopping power (±2–3 %). $z$ = (estimate − truth)/σ_total.

| Spectrum (told to the analyst) | Identified | Quantity | Best method | Estimate ± σ_total | Truth | $z$ |
|---|---|---|---|---|---|---|
| A: unknown film on Si | Pt (Au, Ir possible) | Nt (10¹⁵ at/cm²) | fit, dose known | 233.6 ± 10.9 | 218.3 (Au) | +1.4 |
| B: unknown film on Si | Ag (Pd possible) | Nt | fit, dose known | 483.8 ± 15.6 | 498.1 (Ag) | −0.9 |
| C: unknown film, low dose | Pt (Au, Ir possible) | Nt | fit, dose known | 40.5 ± 1.7 | 39.7 (Pt) | +0.5 |
| D: unknown binary alloy | Au + Ag | $x_\mathrm{Au}$ | area ratio | 0.3009 ± 0.0009 | 0.300 | +1.0 |
| E: unknown oxide | Ti + O | O/Ti | fit | 1.88 ± 0.23 | 1.90 | −0.1 |

All 17 valid estimates lie within 2σ of the hidden truth (largest: width method for A, +10.8 %, $z$ = 2.0); one
width-method estimate (C, a 20 keV wide signal) was correctly rejected. Spectrum A is gold, but its edge is 1.4 keV
from platinum's; the identification term of Table I covers this.

### 4.2 Forty-six measured spectra compared with the authors' SIMNRA fits

![Fit of KL_83_1](figures/fig_m2_real_example.png)

**FIG. 4.** Full-spectrum fit of the measured spectrum KL_83_1 (Fe / Au / Cr / SiO₂ / Si) with the contribution of
each element; lower panel: residuals.

The model with a fitted resolution and a flat background of about 7 counts per channel describes the spectra from
450 to 1600 keV, but not perfectly: χ²_red is 10.2 for KL_83_1 and 9–23 (median 10.5) over the 46 spectra. The
residuals are structured at the Au signal (a low-energy tail the model lacks), at the Fe/Cr pair and at the SiO₂/Si
step, so the counting errors are lower limits and the systematic terms of Table I dominate. All 92 fits (46 spectra ×
two oxygen-stopping choices) converged with every parameter determined. Before any fitting, the forward model with the
authors' layers reproduces SIMNRA's yields within 0.2–0.5 % per element, except Au (+2.1 %, the screening correction
that SIMNRA applies and our cross section omits [5]).

![46 measured spectra](figures/fig_m2_real_data.png)

**FIG. 5.** All 46 measured spectra. (a) Our areal densities against the authors' SIMNRA fits of the same spectra.
(b) Signed difference per spectrum for the full fit and the area check; the grey band is the ±5 % assumed input
uncertainty (stopping 4 % ⊕ dose 3 %), not a result. (c) O/Si of the buried oxide with solid- and gas-phase oxygen
stopping.

**TABLE IV.** This work relative to the authors' SIMNRA fits (46 spectra; mean ± SD of the signed difference;
statistical errors per spectrum are 0.2 % for Au and 1.2 % for Fe).

| Quantity | Full fit | Outside ±5 % | Area check | Outside ±5 % |
|---|---|---|---|---|
| Au layer | +4.1 ± 2.3 % | 16 / 46 | +5.8 ± 2.4 % | 31 / 46 |
| Total Fe (layer + cap) | −3.5 ± 2.9 % | 16 / 46 | −2.2 ± 2.6 % | 5 / 46 |
| Fe layer alone | −4.8 ± 4.1 % | 27 / 46 | — | — |
| Cr layer | −5.0 ± 4.4 % | — | — | — |
| SiO₂ layer | −2.1 ± 1.2 % | — | — | — |

SIMNRA's numbers are a second analysis of the same counts, not an independent measurement of the true thickness, so
Table IV tests the analysis, not the absolute accuracy. The offsets have identifiable causes:

* **Dose.** The dose fitted from the Si substrate with ASTAR stopping is 3.0 ± 0.8 % below the value in the authors'
  files, which raises all our areal densities by about 3 %: an absolute areal density needs either the stopping power
  or the dose.
* **Screening.** Our unscreened cross section is 2 % larger for Au and 0.5 % for Fe, which lowers them.
* **How closely each analysis follows the counts.** In the authors' projects the simulated spectrum holds a median
  4.8 % fewer counts than the measured one in the Au window and 2.0 % more in the Fe window. Combining the window
  counts, the dose ratio and the screening factor predicts about +6 % for our Au area check; we observe +5.8 %. For Fe the same estimate leaves about 3 % unexplained.
* **Detector resolution.** The fitted FWHM is 18.4 ± 0.3 keV, above the 16–17 keV of the file headers, because energy
  straggling and interface roughness add to it. Refitting all spectra with the FWHM fixed at the header value moves
  the Au difference from +4.1 ± 2.3 % to +10.6 ± 3.6 % and total Fe from −3.5 ± 2.9 % to −10.5 ± 3.6 %, and raises
  the median χ²_red from 10.5 to 19.4: a fit with a wrong resolution compensates by changing the areal densities,
  as in Fig. 3(b).

**Composition of the buried oxide.** O/Si = 2.019 ± 0.035 (SD over 46 spectra) with solid-phase oxygen stopping and
1.802 ± 0.030 with the gas-phase table, at the same χ² (median 10.5 and 10.4). The spectrum cannot tell which is right;
only the known stoichiometry of thermal SiO₂ (O/Si = 2) shows that the solid-phase values are appropriate. For light
elements the stopping-power choice is the largest systematic effect we found.

**Thickness.** With bulk densities (Au 19.32, Fe 7.87, Cr 7.19, SiO₂ 2.20 g/cm³), KL_83_1 gives Au 10.5 ± 0.5 nm,
Fe 7.0 ± 0.3 nm, Cr 2.0 ± 0.1 nm and SiO₂ 104.5 ± 5.7 nm (counting, stopping and a 3 % density term).

### 4.3 Element identification on measured spectra

* **Calibration first.** With the calibration written in the file header, the strongest edge of KL_83_1 reads about
  40 keV too high (39–44 keV for the 44 spectra at 170°, about 5 keV too low at 165°) and gives no sensible element;
  tab ① switches to the fitted calibration once a fit exists.
* **Buried layers look lighter.** After the fit the strongest edge lies at 1564.4 keV and reads 191.2 u, with Ir,
  Pt, Au and W all within 2σ. It belongs to the Au layer *under* the Fe: the Fe above lowers the Au edge by a few keV,
  and near Au each keV corresponds to about 1.4 u.
* **The substrate edge.** The same effect is larger for the substrate. In the blind spectrum D (Au–Ag alloy film on
  Si) the lowest edge, 1107.2 keV, reads 27.1 u, i.e. Al, although the substrate is Si (surface edge 1131.5 keV). The
  page recognises it as the substrate (a plain step whose signal continues to low energy, with other signals above
  it) and computes the energy lost in the layers above from the fitted layers: 25.5 keV, which puts the Si edge at
  1106.0 keV against 1105.4 keV measured. For KL_83_1 the fitted layers take 71.2 keV off the Si edge (predicted
  890.6 keV, measured 889.9 keV), and the lower O edge at 596.5 keV, which sits on the Si signal, is not taken for the
  substrate. Edges identify surface elements; buried ones need the layer model.

### 4.4 Artifacts: biases that the fit does and does not reveal

Spectra were generated with one artifact (1.7 MeV ⁴He⁺, 170°, 16 keV, about 10⁶ counts) and analysed with the usual
model without it, on the same noise realisation as an artifact-free reference.

![Artifact matrix](figures/fig_m2_art_matrix.png)

**FIG. 6.** Bias of the analysis that ignores the artifact. Hatched bars: χ²_red within 20 % of the artifact-free fit,
i.e. nothing in the spectrum warns the analyst.

**TABLE V.** Largest biases (dose fitted from the substrate unless stated).

| Artifact in the data, not in the analysis | Au film on Si | Case A stack (Fe / Au / Cr / O/Si) | Fit warns? |
|---|---|---|---|
| stopping power +4 % | +3.8 % | +4.0 / +3.8 / +4.9 / +0.1 % | **no** (with the dose fixed: yes) |
| gas- instead of solid-phase O stopping | — | O/Si **+12.2 %** | **no** for an oxide film, weakly in the stack |
| electron screening (Andersen) | −0.4 % | +1.0 / −1.5 / +1.6 / −0.2 % | no, but small |
| intermixing, $s$ = 15 × 10¹⁵ at/cm² (in the stack limited to 6.1 by the thin Cr layer) | +0.6 % | ≤ 0.4 % | no, but small |
| roughness $r$ = 0.3 | +5.3 % | +4.7 / +1.0 / 0.0 / −2.4 % | yes (χ²_red 2.2–19) |
| resolution 18.4 keV analysed with 16 keV fixed | +2.9 % | −4.8 / +6.1 / −2.2 / −3.4 % | yes (χ²_red 2.8–18) |
| dose +3 % (dose fixed) | +0.9 % | −1.6 / +2.2 / +1.3 / −2.2 % | yes (χ²_red 2.0–2.6) |

The dangerous artifacts are the silent ones (stopping power and the phase of oxygen stopping): they can only be caught
with information from outside the spectrum, such as a known stoichiometry, a reference sample or a calibrated charge
measurement. Wrong resolution and roughness bias results by 3–6 % but raise χ²_red by a factor of 2–18. Roughness and
interface intermixing are partly degenerate: for a 17 nm Au film, intermixed data fitted with a rough-film model
leave a deviance difference below 3.2 at 2.3 × 10⁴ Au counts for every mixing width up to 30 × 10¹⁵ at/cm², whereas
rough data fitted as intermixed exceed ΔD = 9 (a reference level, not a significance test) above σ ≈ 15 × 10¹⁵ at/cm². Edge broadening alone therefore does not prove
interdiffusion; an independent roughness measurement is needed [10].

### 4.5 Case A: the HZDR Fe / Au / Cr / SiO₂ / Si spectra (Nichterwitz *et al.*, 2022)

The paper [11] follows self-terminated Fe electrodeposition with EQCM and in situ liquid-cell RBS (its Fig. 4) and takes
the oxide/metal ratio from ARXPS (its Fig. 5). Its dataset [9] also contains the 46 standard (vacuum) RBS spectra
analysed here, which are not shown in the main text. Our Case A is therefore an audit of the standard-RBS layer
analysis in the dataset and a statement of what standard RBS alone can decide; it does not test Figs. 4 or 5 directly.

![Cap residuals](figures/fig_m2_caseA_cap_residuals.png)

**FIG. 7.** Left: spectrum 11_links fitted with the authors' fixed oxide cap scaled by ×0.75, ×1.0 and ×1.25 (dotted:
Fe in the cap; dashed: Fe in the layer; shaded: Fe window); bottom: normalised residuals. Right: all eight cap-test
spectra, deviance relative to cap ×1 divided by χ²_red, in the Fe window (dots) and over the whole spectrum (crosses),
against the change of the Fe layer; a relative score without a significance level.

1. **Total Fe is insensitive to the cap assumption; the Fe layer is not.** Every capped SIMNRA project uses the same
   cap, Fe₀.₄O₀.₆ with 40 × 10¹⁵ at/cm². Scaling it by ±25 % moves the Fe layer by 6–22 % (mean ±11.5 %) but total Fe
   by at most 1.1 % in seven spectra and 2.5 % in one (KL_83_24); in 11_links the Fe layer goes from 45.7 to
   37.5 × 10¹⁵ at/cm² while total Fe stays at 57.5–57.8. The three assumptions leave similar, structured residuals
   around the Fe signal (Fig. 7). Within this model, these spectra do not decide how Fe is shared between an oxide cap
   and the metal layer; RBS Fe thicknesses should be read as total Fe, and the split needs ARXPS, as in the paper.
2. **The Au low-energy tail is consistent with energy straggling.** A rough Au layer lowers χ²_red by 22–27 %
   (KL_83_1: 10.3 → 8.1), and the fitted FWHM drops to 15.8–17.0 keV, close to the 16 keV detector value. Bohr
   straggling at the Au back edge (8.3–9.7 keV FWHM) combined with the 16 keV detector gives 18.0–18.7 keV, consistent
   with our fitted 17.5–18.9 keV. Our model has no straggling, so a fitted roughness can absorb it; these results
   cannot separate straggling from Au thickness non-uniformity.
3. **Absolute versus relative claims.** With Eq. (11), a sample-to-sample difference in total Fe between two standard
   spectra of this kind needs about 7.7 % to be robust ($R$ = 3), an absolute total-Fe value about 12.6 % (the
   stopping-power term dominates). These thresholds belong to the standard spectra and must not be carried over to
   the in situ points of the paper's Fig. 4.

### 4.6 Performance limits

**TABLE VI.** Performance limits of the inverse analysis (2 MeV ⁴He⁺, 170°, 15 keV FWHM, 10 µC × 5 msr, unless
stated).

| Quantity | Limit | What sets it | Where |
|---|---|---|---|
| Depth resolution (width method) | the signal width equals the FWHM for about 11 nm of Au; the width is used only when it exceeds 2 × FWHM (the 2–8 nm Fe layers of the HZDR samples are refused) | detector FWHM and the energy-loss factor of Eq. (2) | Fig. 2 |
| Mass resolution (edges, Eq. 1) | about 20 u per FWHM near Au (Pt, Au and Ir not separable), 6 u near Ag; Ti, Cr, Fe and Cu identified uniquely (± 0.3–0.5 u) | $K$ changes slowly with $M_2$ for heavy targets; FWHM | Secs. 4.1, 4.3 |
| Counting precision of $Nt$ | 1.7 % (fit) or 2.7 % (area) with 3 × 10³ counts; 0.08 % with 9 × 10⁵ counts | Poisson statistics, Eq. (6) | Fig. 3(a) |
| Absolute areal density | about 4 % (stopping power) or 3 % (dose from the charge) | stopping-power tables; dose calibration | Table I |
| Thickness in nm | a further 3 % (assumed density) | RBS does not measure the density, Eq. (8) | Sec. 4.2 |
| Composition, separated signals | Au fraction: mean deviation below 0.0003, scatter 0.0003–0.0015 (25 nm Au–Ag) | counting statistics | Sec. 4.1 |
| Composition, light element on a heavier substrate | O/Ti within 2 % with the full fit (20–80 nm TiO₁.₉); O/Si changes by 12 % between gas- and solid-phase oxygen stopping | overlap with the substrate signal; oxygen stopping | Secs. 4.1, 4.2 |
| Detection limit of a thin film | see the detection-limit section of Member 3 | Poisson threshold on a blank spectrum | — |

## 5. Discussion: limitations, competing techniques and future improvements

### 5.1 Limitations

* **Model.** Single scattering; Rutherford cross section without screening; no energy straggling, roughness (except
  in the artifact study), interdiffusion, pile-up shape or low-energy detector tail. On measured spectra this leaves
  χ²_red ≈ 10 and an effective resolution above the detector's, so the fit errors are lower limits.
* **Reference.** The comparison is with another analysis of the same counts; the absolute thickness would need an
  independent measurement (XRR or a certified standard).
* **Fixed inputs.** The layer order and, in 43 of 46 spectra, the oxide cap come from the authors; the cap
  composition was not varied.
* **Identification.** Heavy elements within about 20 u (W, Pt, Au, Ir) are not separable at 15–18 keV resolution;
  buried elements read lighter; the energy calibration must be established first.
* **Absolute scale and thickness.** Every absolute areal density depends on the stopping power or the dose (4 % and
  3 % assumed); every thickness depends on an assumed density; light elements depend on the stopping power assigned
  to them.
* **Software.** The oxygen-stopping, stopping-scaling and screening choices act by temporarily changing shared state
  of `rbs_sim` under a lock; another page that calls `rbs_sim` in the same app without the lock could see them while a
  Member 2 calculation runs.

### 5.2 Competing and complementary techniques

RBS gives absolute numbers of atoms per area without reference samples and without destroying the sample [1], but not
the density, the chemical state or the lateral structure. Published comparisons show where it agrees with other
techniques and where an assumption decides the answer.

**TABLE VII.** Technique-to-technique comparisons from the literature.

| System | Techniques | Agreement | What decides it | Ref. |
|---|---|---|---|---|
| Sb implanted in Si (certified reference material) | RBS, INAA, ICP-IDMS | agree: 4.81 × 10¹⁶ cm⁻² ± 0.09 × 10¹⁶ (k = 2) | full, traceable uncertainty budgets (dose, stopping, gain for RBS) | [12] |
| HfO₂ gate layers, 0–6 nm | SE, TEM, RBS, ARXPS, XRR, ERD | disagree with the bulk density assumed; agree for thicker layers with the lower XRR density | density (RBS gives at/cm², not nm) | [13] |
| Ultrathin sputtered Au on glass and Si | RBS, AFM | RBS nm values assume bulk density, which may differ | density; discontinuous films | [14] |
| Electrodeposited Fe on Au (Case A) | EQCM, in situ RBS, ARXPS, TEM, AFM | RBS and EQCM agree for conventional deposition, differ for self-terminated films | depth assignment (layer vs electrolyte); oxide/metal split from ARXPS | [11] |

For our problem this means: XRR measures thickness and density directly and would turn our at/cm² into nm without an
assumed density; ARXPS gives the chemical state that standard RBS cannot (the oxide/metal split of Case A); AFM and
TEM give the roughness that RBS confuses with intermixing (Sec. 4.4); EQCM measures mass in situ. Light elements on a
heavier substrate (O on Si) sit on the substrate signal and depend on the stopping power (Sec. 4.2).

### 5.3 Future improvements

(i) Add energy straggling to the forward model, which should remove most of the Au tail and the excess resolution of
Sec. 4.2. (ii) Apply the Andersen screening correction [15] by default in fits of measured spectra. (iii) Model the
liquid cell (window and electrolyte) to fit the in situ spectra of the paper's Fig. 4 with Fe in the layer or in the
electrolyte. (iv) Vary the composition of the oxide cap. (v) Make the physics choices per thread instead of through
shared state of `rbs_sim`.

## 6. Member 2 contributions

Inverse analysis module `src/rbs_inverse.py` (width, area and full-spectrum fit; element identification; atomic
ratios; estimability test; roughness and intermixing models); file reader `src/spectrum_io.py`; the Streamlit page
`app/pages/2_Thickness_and_Composition.py`; validation on synthetic spectra, blind tests and the 46 HZDR spectra
(`src/validate_*.py`, `src/real_data.py`, `src/make_blind_tests.py`, `src/analyze_blind.py`); artifact study, Case A
audit and robustness indicator (`src/artifact_study.py`, `src/case_a_audit.py`, `src/robustness.py`); tests
(`src/check_inverse.py`, `src/check_page.py`, `src/check_artifacts.py`); additional ASTAR tables (Fe, O, Ti, Ag, Pt,
Cu, SiO₂); the technique-to-technique part of `docs/literature_comparison.md`; this section and the Member 2 video
segment.

## 7. Use of AI assistance

Claude (Anthropic) was used to write and debug the code, to run and plot the analyses, to search the literature and
to draft this text. All numbers in this section come from the scripts in Sec. 3.6 and their output files in
`docs/results/`; the references were checked against the publishers' or authors' pages, and the physics, equations
and results were reviewed by the author.

## References

[1] W. K. Chu, J. W. Mayer, and M. A. Nicolet, *Backscattering Spectrometry* (Academic Press, New York, 1978).

[2] M. J. Berger, J. S. Coursey, M. A. Zucker, and J. Chang, *Stopping-Power and Range Tables for Electrons, Protons,
and Helium Ions (ESTAR, PSTAR, ASTAR)*, NIST Standard Reference Database 124, https://doi.org/10.18434/T4NC7P (ASTAR
tables retrieved 4 December 2026).

[3] H. Paul, Nucl. Instrum. Methods Phys. Res., Sect. B **267**, 9 (2009), https://doi.org/10.1016/j.nimb.2008.10.065.

[4] M. Mayer, Nucl. Instrum. Methods Phys. Res., Sect. B **194**, 177 (2002),
https://doi.org/10.1016/S0168-583X(02)00689-4.

[5] J. L'Ecuyer, J. A. Davies, and N. Matsunami, Nucl. Instrum. Methods **160**, 337 (1979),
https://doi.org/10.1016/0029-554X(79)90612-8.

[6] M. V. Moro, P. M. Wolf, B. Bruckner, F. Munnik, R. Heller, P. Bauer, and D. Primetzhofer, Nucl. Instrum. Methods
Phys. Res., Sect. B **498**, 1 (2021), https://doi.org/10.1016/j.nimb.2021.04.010.

[7] J. L. Colaux and C. Jeynes, Anal. Methods **6**, 120 (2014), https://doi.org/10.1039/C3AY41398E.

[8] M. Mayer, AIP Conf. Proc. **475**, 541 (1999), https://doi.org/10.1063/1.59188.

[9] M. Nichterwitz, K. Duschek, J. Zehner, S. Oswald, R. Heller, and K. Leistner, *Stabilization of nanoscale iron films
by self-terminated electrodeposition in sulfate electrolyte* (dataset), Rossendorf Data Repository (RODARE) (2022),
https://doi.org/10.14278/rodare.1858, CC BY 4.0.

[10] M. Mayer, W. Eckstein, H. Langhuth, F. Schiettekatte, and U. von Toussaint, Nucl. Instrum. Methods Phys. Res.,
Sect. B **269**, 3006 (2011), https://doi.org/10.1016/j.nimb.2011.04.066.

[11] M. Nichterwitz, K. Duschek, J. Zehner, S. Oswald, R. Heller, and K. Leistner, Electrochim. Acta **415**, 140170
(2022), https://doi.org/10.1016/j.electacta.2022.140170; Corrigendum, Electrochim. Acta **436**, 141398 (2022),
https://doi.org/10.1016/j.electacta.2022.141398.

[12] W. Pritzkow *et al.*, Fresenius J. Anal. Chem. **371**, 867 (2001), https://doi.org/10.1007/s002160100987.

[13] H. Bender *et al.*, *Physical characterization of thin HfO₂ layers by the combined analysis with complementary
techniques*, 203rd Meeting of The Electrochemical Society, ECS Meeting Abstracts, abstract 736 (2003).

[14] P. Malinský *et al.*, Nanoscale Res. Lett. **7**, 241 (2012), https://doi.org/10.1186/1556-276X-7-241.

[15] H. H. Andersen, F. Besenbacher, P. Loftager, and W. Möller, Phys. Rev. A **21**, 1891 (1980).
