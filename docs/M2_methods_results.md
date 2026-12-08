# Inverse analysis: film thickness and composition from measured RBS spectra (Objectives 2 and 3)

*Member 2 section for the team README (Methods and Results). Figures are in `docs/figures/`, the numbers
behind every figure and table in `docs/results/`, and every result can be regenerated with the scripts
named in the captions (Section G).*

**Summary.** We analysed 46 measured RBS spectra of Fe / Au / Cr / SiO₂ / Si samples from the HZDR Ion
Beam Center [11] with the forward model of Objective 1. From the raw counts we fitted the areal densities of
the four main layers (Fe, Au, Cr, SiO₂; in the 43 capped samples the thin Fe–O cap stays at the authors'
value), the composition of the buried oxide, the dose, the energy calibration, the resolution and the
background. Compared with the authors' own SIMNRA fits of the same spectra, our Au areal densities are on
average 4.1 % higher and our total Fe 3.5 % lower; in 16 of 46 spectra the difference exceeds 5 % for each.
The buried thermal oxide comes out as O/Si = 2.02 with solid-phase oxygen stopping but 1.80 with the
gas-phase table, at the same goodness of fit. Synthetic spectra, in which one effect is changed at a time,
show why: which method fails when, and how detector resolution, stopping power, dose and counting
statistics enter each result.

## A. Data

### A.1 Measured spectra (main data set)

46 standard vacuum RBS spectra (1.7 MeV ⁴He⁺; scattering angle 170°, two spectra at 165°; about 10⁶
counts each) of electrodeposited Fe on Au / Cr / SiO₂ / Si(100), published with the authors' SIMNRA 5.x
analyses (RODARE record 1858, CC BY 4.0) [11]. The raw files and the SIMNRA projects are in
`data/real_hzdr/`.

What we take from the authors and what we fit:

| Taken from the authors' SIMNRA files | Fitted here from the raw spectrum (generic starting values) |
|---|---|
| the layer sequence | areal densities of the Fe, Au, Cr and SiO₂ layers |
| the iron-oxide cap of 43 of the 46 samples: Fe₀.₄O₀.₆, 40 × 10¹⁵ at/cm², the value the authors used for every capped sample; kept fixed | O fraction of the SiO₂ layer |
| | dose (ions × solid angle), constrained by the Si substrate signal |
| | energy calibration (offset and gain): at the Au edge the header calibration lies 39–44 keV above SIMNRA's for the 44 spectra at 170° and about 5 keV below it for the two at 165° |
| | resolution FWHM and a flat background (pile-up, electronic noise) |

The Fe of the thin cap cannot be told apart from the Fe layer below it, so we compare **total Fe** (layer +
cap) as well as the Fe layer alone. **SIMNRA's numbers are a reference analysis of the same spectra, not an
independent measurement of the true thickness:** agreement shows that two analyses read the same counts
the same way; the absolute accuracy of either would need an independent measurement (e.g. XRR or a
calibrated standard).

### A.2 Synthetic spectra (supporting studies)

To see one effect at a time, we also generated spectra with the forward model of Objective 1, Gaussian
detector resolution and Poisson noise (2 MeV ⁴He⁺, 170°, 15 keV FWHM, 10 µC × 5 msr unless stated) and
analysed them many times. Because generation and inversion use the same physics, these studies show how
the methods behave when inputs (dose, resolution, stopping power, calibration) are perturbed, not how they
cope with physics that the model lacks; the measured spectra test the latter.

## B. Methods

### B.1 From a spectrum to an areal density

RBS measures the **areal density** $Nt$ of a layer (atoms per cm², here in $10^{15}$ at/cm²), not its
thickness. Three routes use different physics of the forward model:

1. **Width (energy loss).** A surface film of element *X* gives a signal of width
   $\Delta E = [\varepsilon]\,Nt$, with $[\varepsilon]_0 = K\varepsilon(E_0)/\cos\alpha + \varepsilon(KE_0)/\cos\beta$
   in the surface-energy approximation [1]. We measure $\Delta E$ between the half-maximum points of the two
   edges and invert $\Delta E(Nt)$ with the full energy-loss integral and the NIST ASTAR stopping powers of
   the forward model [7]. *Needs* the stopping power; *fails* when $\Delta E$ is not much larger than the
   detector FWHM.
2. **Area (yield).** The counts in a signal are $A = (Q\Omega)\,\bar\sigma\,Nt/\cos\alpha$, with $Q\Omega$ the
   number of ions times the detector solid angle and $\bar\sigma$ the Rutherford cross section averaged over
   the ion energies in the layer [1]. *Needs* $Q\Omega$; independent of the stopping power to first order.
   For the measured spectra we use it as an **area check**: the counts in each element's window, minus the
   background and the other elements' fitted counts, converted with the fitted dose. It counts every atom of
   the element whatever its depth profile.
3. **Full-spectrum fit.** The whole spectrum is fitted with the forward model, Gaussian resolution, a flat
   background and Poisson statistics by minimising the deviance
   $D = 2\sum_i\left[\mu_i - y_i + y_i\ln(y_i/\mu_i)\right]$ ($y_i$ measured, $\mu_i$ expected counts).
   Statistical uncertainties come from the inverse Fisher information
   $F_{ab} = \sum_i (\partial\mu_i/\partial p_a)(\partial\mu_i/\partial p_b)/\mu_i$, checked against the scatter
   of repeated synthetic spectra (Fig. 4a). A coarse cross-correlation search sets the starting energy offset.

Thickness follows from an **assumed** atomic density *n*: $t = Nt/n$; the spectrum contains no information
about *n*.

**Converged is not the same as determined.** An optimiser can stop "successfully" at a value about which the
counts say nothing: in a window that holds no counts at all, the fit stays at its starting value with a
zero error; for a film much thinner than the resolution with the dose free and the substrate outside the
window, only the product dose × $Nt$ is fixed. After every fit we therefore test each parameter with the
Fisher information $F$ of the counts in the window, separately from convergence. A parameter is reported as
*not determined* if the expected counts do not depend on it, if it lies in a direction of $F$ with zero
curvature (only a combination of parameters is fixed), if it stops at a limit of its allowed range, or if
its counting error exceeds a limit (areal density 50 %, fraction 0.2, dose 30 %, resolution 50 %, offset
20 keV, gain 0.01). It is reported as *poorly determined* above 20 %, 0.05, 5 %, 15 %, 3 keV or 0.002, or
when it is nearly degenerate with another parameter (variance inflation above 10³). The page shows no number
for a quantity that is not determined and skips the systematic refits and checks for that fit
(`rbs_inverse.estimability`; regression tests in `src/check_inverse.py`).

### B.2 Identifying elements

With $E_0$ and $\theta$ fixed, an atom at the surface backscatters at $E = K(M_2)E_0$, so the edge energy gives
the target mass $M_2$ (we invert $K$ analytically). Edges are found as sharp steps or significant peaks in the
smoothed spectrum; thin-layer peaks are located by centroid plus half their intrinsic width. With a 1σ
edge uncertainty of 3 keV, all candidates within ±2σ in mass are reported from a candidate list that the
user restricts to elements plausible for the sample. Two conditions are essential and both show up in the
measured data (Section C.4): the energy calibration must be checked first, and an element *below* other
layers appears lighter than it is.

### B.3 Atomic ratios

For two elements with separated signals, the dose cancels: $N_A/N_B = (A_A/\sigma_A)/(A_B/\sigma_B)$; for a thin
film the stopping power and the $E^{-2}$ dependence of σ cancel as well. Whether the signals are separated
is judged from the fitted model, **for each element on its own**: the window of the heavier element A runs from
the split energy (where A's signal first exceeds B's) to $K_AE_0 + 3\,$FWHM, B's window from the onset of its
signal (−2 FWHM) to the split. The area ratio is used only if each element keeps at least 99 % of its own
counts in its window and all other signals (the other element, deeper layers, the substrate) add less than
1 % of that element's counts to it; on measured spectra the fitted flat background is subtracted. A criterion
on the combined counts would hide a weak signal next to a strong one (Section D.3). Otherwise, and for light
elements on a heavier substrate (O on Si), the composition is a free parameter of the full fit.

### B.4 Stopping-power data

The forward model reads NIST ASTAR tables [7]; we added Fe, O, Ti, Ag, Pt, Cu and SiO₂ (checked against the
NIST page) and interpolate Cr between Ti and Fe. ASTAR's oxygen table is for O₂ **gas**; in a solid oxide the
stopping per O atom is lower (solid–gas difference [8]). With gaseous O, Bragg's rule gives SiO₂ stopping
3–14 % above ASTAR's own SiO₂ table for 1.7–0.6 MeV He. We use solid-phase O stopping derived from ASTAR's
SiO₂ and Si tables, $\varepsilon_\mathrm{O,solid} = (3\varepsilon_\mathrm{SiO_2} - \varepsilon_\mathrm{Si})/2$, and treat
gas vs solid as a systematic test. Fit, model curve and χ² are always computed with the same choice. The
choice applies only inside the inverse analysis: the forward simulator of Objective 1 keeps ASTAR's gas-phase
table.

### B.5 Uncertainty budget

| Source | 1σ used | Basis | How it enters |
|---|---|---|---|
| Counting statistics | from the fit | Poisson likelihood | Fisher information |
| Stopping power | 4 % (assumed input) | experimental He stopping data carry 2.2–5.5 % total uncertainty [9] | fit repeated with stopping × 1.04 |
| Dose (ions × solid angle) | 3 % (assumed input) when it is taken from the charge; ~1 % needs dedicated calibration [10] | — | fit repeated with dose × 1.03; when the dose is fitted from the substrate, this term is replaced by the stopping term |
| Detector resolution | fitted | — | free parameter |
| Element identification | — | mass resolution | analysis repeated with the next candidate |
| Film density (nm only) | 3 % (assumed) | — | $\delta t/t = \delta n/n$ |

Terms are added in quadrature. Repeating the whole fit with each perturbed input carries the correlations
inside the fit. The Streamlit page uses the same procedure.

## C. Results on the measured spectra

### C.1 What a fit of a measured spectrum looks like

![Real spectrum fit](figures/fig_m2_real_example.png)

**FIG. 1.** Full-spectrum fit of the measured spectrum KL_83_1 (Fe / Au / Cr / SiO₂ / Si) with element
contributions; lower panel: residuals on the full scale. KL_83_1 is the reference with the most carefully
fitted SIMNRA values and agrees better than the typical spectrum (Fig. 2b). *(`src/plot_results.py real_example`)*

The forward model of Objective 1 with a fitted resolution and a flat background of about 7 counts per
channel describes the spectrum from 450 to 1600 keV, but not perfectly: χ²_red is 10.2 here and 9–23
(median 10.5) over the 46 spectra. The residuals are structured at the Au signal (a low-energy tail that the
model lacks: interdiffusion or roughness), at the Fe/Cr pair and at the SiO₂/Si step. The statistical
errors from the fit are therefore lower limits; the systematic terms dominate. Before any fitting, the
forward model with the authors' layers reproduces SIMNRA's element-by-element yields within 0.2–0.5 %; Au is
2.1 % higher, which is the electron-screening correction SIMNRA applies and our cross section omits [12].

### C.2 Areal densities and thickness

![Real data](figures/fig_m2_real_data.png)

**FIG. 2.** All 46 measured spectra. (a) Our areal densities against the authors' SIMNRA fits of the same
spectra. (b) Signed difference per spectrum for the full fit and the area check. The grey band is the ±5 %
assumed input uncertainty (stopping 4 % ⊕ dose 3 %), not a result. (c) O/Si of the buried oxide with
solid- and gas-phase oxygen stopping. *(`src/validate_real_data.py`)*

**TABLE I.** This work relative to the authors' SIMNRA fits of the same spectra (46 spectra; mean and SD of
the signed difference; statistical errors per spectrum are 0.2 % for Au and 1.2 % for Fe).

| Quantity | Full fit | outside ±5 % | Area check | outside ±5 % |
|---|---|---|---|---|
| Au layer | +4.1 ± 2.3 % | 16 / 46 | +5.8 ± 2.4 % | 31 / 46 |
| Total Fe (layer + cap) | −3.5 ± 2.9 % | 16 / 46 | −2.2 ± 2.6 % | 5 / 46 |
| Fe layer alone | −4.8 ± 4.1 % | 27 / 46 | — | — |
| Cr layer | −5.0 ± 4.4 % | — | — | — |
| SiO₂ layer | −2.1 ± 1.2 % | — | — | — |

All 92 fits (46 spectra × two oxygen stopping choices) converged, and in all of them every fitted
parameter was determined by the data in the sense of Section B.1 (the CSV records both, separately); each had
0.57–0.93 × 10⁶ counts in the fit window.

For KL_83_1 (Fig. 1) the differences are +0.6 % for Au and −0.9 % for Fe. The systematic offsets have
identifiable causes:

* **Dose.** The dose we infer from the Si substrate with ASTAR stopping is 3.0 ± 0.8 % below the value in the
  authors' files, which raises all our areal densities by about 3 %. This is the stopping-power uncertainty
  appearing through the substrate: an absolute areal density needs either the stopping power or the dose.
* **Screening.** Our unscreened cross section is 2 % larger for Au and 0.5 % for Fe, which lowers them.
* **How closely each analysis follows the counts.** In the authors' SIMNRA projects the simulated spectrum
  holds 4.8 % fewer counts than the measured one in the Au window (1500–1600 keV on SIMNRA's calibration) and
  2.0 % more in the Fe window (1240–1310 keV); medians over the 46 projects, fewer in 37/46 and more in 18/46
  by over 3 %. An approximate decomposition of our Au area check relative to SIMNRA,
  $\frac{N_\mathrm{area}}{N_\mathrm{SIMNRA}} \approx \frac{Y_\mathrm{meas}}{Y_\mathrm{SIMNRA}}\cdot
  \frac{(Q\Omega)_\mathrm{SIMNRA}}{(Q\Omega)_\mathrm{ours}}\cdot F_\mathrm{scr}$ (window counts, dose ratio, and
  the L'Ecuyer screening factor $F_\mathrm{scr} = 0.981$ for Au at 1.7 MeV that SIMNRA applies and we do not),
  gives about +6 % (mean +6.1 %, median +6.2 % over the 46 spectra); we observe +5.8 %. The three factors are
  treated as independent, so this is an explanation of the size of the offset, not a fit. The fit gives less
  Au than the area check because the measured Au signal has a low-energy tail that neither model contains.
  For Fe the same decomposition predicts +1.1 % against −2.2 % observed: the window also holds Cr counts, and
  about 3 % remain unexplained, comparable to the scatter. *(`src/validate_real_data.py windows`,
  `docs/results/real_data_simnra_windows.csv`)*
* **Round-number reference values.** Many SIMNRA values are round numbers (the cap is 40 × 10¹⁵ at/cm² in every
  capped file; SiO₂ is 650, 670 or 700), so a few-percent scatter between the two analyses is expected.
* **The fixed cap.** In 8 representative capped spectra we scaled the fixed cap's areal density by 0.75 and
  1.25 (±10 × 10¹⁵ at/cm², composition kept at Fe₀.₄O₀.₆) and refitted. Total Fe changed by at most 1.1 % in
  seven of them and by 2.5 % in one, Au by at most 0.3 % and O/Si by at most 0.04, while the Fe layer alone
  changed by 6–22 %: the Fe layer absorbs the change. Within this test, total Fe and Au are insensitive to the
  cap assumption and the Fe layer alone is not, which is why we compare total Fe. This is the sensitivity to
  one assumption, not the precision of total Fe (the resolution treatment alone moves it by 7 %, C.3); the
  three cap assumptions also leave similar residuals around the Fe signal (`M2_artifacts_results.md` E.2). The cap's
  composition was not varied.
  *(`src/validate_real_data.py cap`, `docs/results/real_data_cap_sensitivity.csv`)*

Thicknesses follow with bulk densities (Au 19.32, Fe 7.87, Cr 7.19, SiO₂ 2.20 g/cm³); for KL_83_1:
Au 10.5 ± 0.5 nm, Fe 7.0 ± 0.3 nm, Cr 2.0 ± 0.1 nm, SiO₂ 104.5 ± 5.7 nm, where the errors combine counting,
stopping power and a 3 % density uncertainty.

### C.3 Detector resolution matters on measured spectra

The effective FWHM fitted from the spectra is 18.4 ± 0.3 keV (17.5–18.9 keV; KL_83_1 has the lowest), larger
than the 16–17 keV detector value in the file headers, because energy straggling and interface roughness add to it. When we refit all 46 spectra
with the FWHM fixed at the header value (16 keV in 39 files, 17 keV in 7), the difference from SIMNRA grows from
+4.1 ± 2.3 % to +10.6 ± 3.6 % for Au, from −4.8 ± 4.1 % to −14.7 ± 5.2 % for the Fe layer and from −3.5 ± 2.9 % to
−10.5 ± 3.6 % for total Fe, and the median χ²_red rises from 10.5 to 19.4. All 46 of these fits converged and were
determined. These are changes of our difference from SIMNRA's fits, which kept the resolution fixed at
15–17 keV (16 keV in 44 of the 46 projects); they show how strongly the result depends on the resolution
assumed, not which analysis is right. This is the effect
isolated in Fig. 4b: a fit with a wrong resolution compensates by changing the areal densities.
*(`src/validate_real_data.py fwhm`, `docs/results/real_data_results_fwhm_header.csv`)*

### C.4 Composition and element identification on measured spectra

* **Buried oxide.** O/Si = 2.019 ± 0.035 (SD over 46 spectra; ±0.03 statistical per spectrum) with solid-phase
  oxygen stopping, 1.802 ± 0.030 with the gas-phase ASTAR table; the oxide areal density differs by about
  10 % between the two. The two fits have the same χ² (median 10.5 and 10.4), so the spectrum cannot tell
  which stopping power is right. Only the known stoichiometry of thermal SiO₂ (O/Si = 2) shows that the
  solid-phase values are the appropriate ones: for light elements the stopping-power choice is the largest
  systematic effect we found.
* **Calibration first.** For KL_83_1 (170°), with the calibration written in the file header, the strongest
  edge reads about 40 keV too high and gives no sensible element; after the fitted calibration it lies at
  1564 keV. This offset holds for the 44 spectra at 170° (39–44 keV at the Au edge); for the two at 165°
  the header calibration is about 5 keV low instead.
* **Buried elements look lighter.** That edge belongs to the Au layer *under* the Fe. Read as a surface edge
  it gives 191 u, and Ir, Pt, Au and W are all within 2σ: the Fe layer above lowers the Au edge by a few keV,
  and near Au each keV corresponds to about 1.4 u. Edges identify surface elements; buried ones need the
  layer model.

## D. What controls the accuracy (synthetic studies)

### D.1 Which method works when

![Thickness methods](figures/fig_m2_thickness_methods.png)

**FIG. 3.** (a) Synthetic Au films on Si; arrows mark the true signal width $\Delta E=[\varepsilon]Nt$. (b) Mean
± SD of 12 noisy spectra per thickness, for known dose, 2 MeV He, 170° and 15 keV FWHM. Shaded: $\Delta E$
smaller than the FWHM. *(`src/validate_thickness.py A`)*

Under these conditions, the width method overestimates $Nt$ by 66 % at 10 nm and 176 % at 5 nm and still by
17 % at 20 nm ($\Delta E$ = 26 keV); for Au, $\Delta E$ equals the 15 keV FWHM at about 11 nm. From 50 nm on it is
within 0.3 %. The area method and the full fit have mean deviations below 0.15 % from 2 to 200 nm. In the
measured spectra the same limit applies: the Fe layers (2–8 nm) give signals narrower than 2 × FWHM, so the
page refuses the width method there.

### D.2 Counting statistics, resolution, stopping power, density

![Thickness uncertainty](figures/fig_m2_thickness_uncertainty.png)

**FIG. 4.** Synthetic studies (known dose unless stated). (a) Scatter of 12 spectra versus counts in the Au
signal; dashed: 1σ predicted by the fit. (b) A 20 nm Au film measured with different resolutions.
(c) Spectra generated with stopping 5 % below or above the tabulated values, analysed with the tabulated
values. *(`src/validate_thickness.py B C D`)*

* **Counting statistics.** Precision follows $1/\sqrt{N}$: from 1.7 % (fit) or 2.7 % (area) with 3 × 10³ counts
  to 0.08 % with 9 × 10⁵ counts; the fitted error bars match the scatter.
* **Resolution.** The width method is biased by +9 % at 12 keV and +98 % at 40 keV for the 20 nm film. A fit
  that assumes 15 keV is biased by −11 % if the true FWHM is 8 keV and +40 % if it is 30 keV; with the FWHM
  fitted, the bias is below 0.2 %. Section C.3 shows the same effect in measured data.
* **Stopping power.** A 5 % stopping error moves the width result by 5 % and the area result by 0.06 %. The full
  fit with known dose moves by 4 %, because at high statistics the edge positions carry more information than
  the area. With the dose fitted from the Si substrate the result moves by the full 5 %, as the dose does.
* **Density** enters only $t = Nt/n$: a film 5 % less dense than the bulk is reported 5 % too thin.

### D.3 Composition methods

![Composition](figures/fig_m2_composition.png)

**FIG. 5.** Synthetic studies. (a) Mass resolved by one 15 keV FWHM and identification of 10 nm films of
seven metals (labels: candidates within ±2σ). (b) Au fraction of 25 nm AuₓAg₁₋ₓ films, 6 spectra each.
(c) O/Ti of TiO₁.₉ films on Si, 5 spectra each. *(`src/validate_composition.py`)*

* **Identification.** Ti, Cr, Fe and Cu are identified uniquely (mass ± 0.3–0.5 u). Near Ag one FWHM
  corresponds to 6 u (Ag or Pd), near Au to 20 u (Pt, Au and Ir; their edges differ by about 1.4 keV).
* **Separated signals** (25 nm Au–Ag). Area ratio and fit recover the Au fraction with mean deviations below
  0.0003 and scatter 0.0003–0.0015 over x = 0.1–0.9. For a **100 nm** Au₀.₃Ag₀.₇ film the two signals touch:
  Au keeps only 98.4 % of its counts in its window and other signals add 1.5 % to it (Ag: 98.2 % and 2.0 %).
  A naive split at the data minimum then gave $x_\mathrm{Au}$ = 0.006, so the analysis refuses the area ratio
  there and keeps the fit (0.3005 for the true 0.3000).
* **A weak signal next to a strong one.** For 100 nm Au₀.₀₂Ag₀.₉₈ fewer than 0.3 % of *all* counts cross the
  split, so a criterion on the combined counts would accept the area ratio; but Au loses 3.5 % of its own
  counts below the split, and the area ratio reads $x_\mathrm{Au}$ = 0.0196 instead of 0.0200 even without
  noise (0.00476 instead of 0.0050 for 0.5 % Au). The per-element criterion of Section B.3 refuses both; at
  25–70 nm all of them pass and the noise-free area ratio is within 10⁻⁵ of the truth. *(regression tests in `src/check_inverse.py`)*
* **Overlapping signals** (TiO₁.₉ on Si). A straight background under the O peak gives O/Ti scattering by
  7–50 %; the fit recovers O/Ti within 2 % for 20–80 nm and 3.5 % for 10 nm. Gas-phase O stopping lowers O/Ti
  by 9 % and the areal density by 6 %, as in the measured oxide.

### D.4 Blind tests with hidden parameters

![Blind tests](figures/fig_m2_blind_tests.png)

**FIG. 6.** Five synthetic spectra generated with hidden dose (±1–2.5 %), resolution (14–16.5 keV instead of
15), calibration offset (a few keV) and stopping power (±2–3 %); estimate / truth − 1 with the total 1σ
budget. *(`src/make_blind_tests.py`, `src/analyze_blind.py`)*

**TABLE II.** Blind-test results (areal density in $10^{15}$ at/cm²; *z* = (estimate − truth)/σ_total).

| Spectrum (told to the analyst) | Identified | Quantity | Best method | Estimate ± σ_total | Truth | *z* |
|---|---|---|---|---|---|---|
| A: unknown film on Si | Pt (Au, Ir possible) | $Nt$ | fit, dose known | 233.6 ± 10.9 | 218.3 (Au) | +1.4 |
| B: unknown film on Si | Ag (Pd possible) | $Nt$ | fit, dose known | 483.8 ± 15.6 | 498.1 (Ag) | −0.9 |
| C: unknown film, low dose | Pt (Au, Ir possible) | $Nt$ | fit, dose known | 40.5 ± 1.7 | 39.7 (Pt) | +0.5 |
| D: unknown binary alloy | Au + Ag | $x_\mathrm{Au}$ | area ratio (bands separated) | 0.3009 ± 0.0009 | 0.300 | +1.0 |
| E: unknown oxide | Ti + O | O/Ti | fit | 1.88 ± 0.23 | 1.90 | −0.1 |

In these five synthetic spectra, all 17 valid estimates lie within the stated 2σ of the hidden truth
(largest: width method for A, +10.8 %, *z* = 2.0); one width-method estimate (C, 6 nm Pt, signal 20 keV wide)
was rejected for insufficient resolution. Because generation and inversion share the same physics model,
this shows robustness to parameter perturbations, not to missing physics. Spectrum A is gold, but its edge
is 1.4 keV from platinum's: analysed as Pt the areal density is 7 % high, as Au 2.8 % (consistent with the
hidden +2.5 % dose); the identification term of the budget covers this. For E the straight-background area
ratio overestimates O/Ti by 14 %, the fit is within 1 %, and gas-phase O stopping would give 1.66.

## E. Limitations

* **Model:** single scattering; Rutherford cross section without screening (≈2 % for Au, 0.5 % for Fe at
  1.7 MeV [12]); no energy straggling, roughness, interdiffusion or low-energy detector tail. On measured
  spectra this leaves χ²_red ≈ 10 and an effective resolution above the detector's; fit errors are lower limits.
* **Reference:** the comparison is with another analysis of the same counts; it does not test the absolute
  thickness, for which an independent method (XRR, a certified standard) would be needed.
* **Fixed inputs:** the oxide cap (43/46 spectra) and the layer order come from the authors.
* **Identification:** heavy elements within ~20 u (W, Pt, Au, Ir) are not separable at 15–18 keV resolution;
  buried elements appear lighter; the energy calibration must be established first.
* **Absolute scale:** every absolute areal density depends on either the stopping power or the dose; their
  assumed uncertainties (4 % and 3 %) dominate the budget at normal statistics.
* **Thickness** depends on an assumed density; **light elements** depend on the stopping power assigned to them.

## F. Using the Streamlit page

`streamlit run app/pages/2_Thickness_and_Composition.py` (also a page of the team app).

* **Input.** Default: the 46 bundled HZDR spectra. Uploads: HZDR raw files (detector D1, calibrated from the
  header), SIMNRA 5.x `.nra` (experimental spectrum, its calibration and the authors' layers; all 46 bundled
  projects read as uploads, with Windows line endings and numeric sample names), two columns
  `energy_keV, counts` on a uniform grid, or two columns `channel, counts` with the calibration entered in the
  sidebar; anything else (e.g. SIMNRA 6/7 `.xnra`) is refused with a message. Synthetic blind tests and a
  synthetic-spectrum generator are also available.
* **Workflow.** ① edges and element candidates (on the fitted calibration once a fit exists);
  ② layer table (preset from the SIMNRA file for bundled spectra; single film, oxide, alloy or HZDR presets
  otherwise) → full fit with counting, stopping and dose uncertainties, area check, width check where it
  applies, comparison with SIMNRA for bundled spectra; ③ composition of two-element layers, area ratio only
  for separated signals, gas vs solid oxygen refit.
* **Assumptions.** Synthetic spectra and the single-film presets use a Si substrate (edit the last row for
  another). The dose is fitted from the substrate by default for measured spectra; for entered charges the
  page assumes He⁺ (one charge per ion), whereas `rbs_sim.simulate()` uses 2e per ion — compare runs by
  ions × solid angle.
* **Robustness.** A coarse grid search sets the starting areal densities and fractions before the fit, so
  rough starting values are enough (a 100 nm Au₀.₃Ag₀.₇ film started at a sixth of its areal density is
  recovered to 0.1 %); if the optimiser hits its evaluation limit it restarts once from where it stopped.
* **Status.** Each fit reports χ²_red, whether the optimiser converged and, separately, whether each parameter
  is determined by the data (Section B.1); quantities that are not determined are shown as "—" with the
  reason, and the systematic refits and checks are skipped for that fit. Further warnings: too few counts,
  χ²_red > 5. The thickness column states which density was used (entered, bulk value, nearest listed
  compound, or an atomic-volume estimate for alloys).
* **Results belong to their inputs.** A result is shown only while the spectrum, measurement conditions, dose
  entry, layer table, window, free parameters, oxygen stopping and systematic settings are those it was fitted
  with; otherwise the page says what changed and asks for a new fit (densities for nm can be changed without
  refitting). Tab ① uses the fitted calibration only for the same beam energy and angles.
* **SIMNRA comparison** (bundled spectra and uploaded `.nra` files). Layer by layer only when the fitted layer
  structure matches the SIMNRA file's; the total areal density of each element above the substrate is always
  compared, because it does not depend on how the layers are split.
* **Synthetic spectra** are made with the charge × solid angle entered in the sidebar (optionally times a
  built-in dose error), so with "dose from charge" the analysis assumes the true dose unless an error is
  built in.
* **Requirements.** Streamlit ≥ 1.51 (1.50 fails on `st.altair_chart(width=…)`; the page says so instead of
  crashing). Each session's oxygen-stopping choice, the temporary stopping scaling of the systematic refits
  and the screening choice are kept per thread and applied only during Member 2's own calls into `rbs_sim`,
  by temporarily changing shared state of `rbs_sim` under a lock. Member 2 sessions therefore never see each
  other's choices, but a call into `rbs_sim` from another thread that does not take the same lock (for
  example a Member 1 page in the same app) can see them while a Member 2 calculation runs. Before such a page
  is added, either wrap its calls in `with rbs_inverse.STOPPING_LOCK:` or make the isolation per thread, and
  test the screening and the oxygen / stopping tables separately.
* **Page and batch.** The page runs the same fit as `src/real_data.py` plus a coarse start search, so
  unrounded values can differ in the last digits; for KL_83_1 they agree at the displayed precision.

## G. Reproducing the results

```bash
cd src
python check_inverse.py                     # 36 self-checks, exit code 1 on failure (~2 min)
python check_page.py [--full]               # scripted run of the Streamlit page (~2 min; --full adds KL_83_1, ~6 min)
python validate_real_data.py run ../data/real_hzdr   # Table I, Fig. 2 (~30 min on 2 cores)
python validate_real_data.py cap ../data/real_hzdr   # oxide-cap sensitivity (~10 min)
python validate_real_data.py fwhm ../data/real_hzdr  # resolution fixed at the header value (~15 min)
python validate_real_data.py windows ../data/real_hzdr   # SIMNRA window comparison (seconds)
python validate_thickness.py                # Fig. 3-4 (~15 min)
python validate_composition.py              # Fig. 5 (~10 min)
python make_blind_tests.py && python analyze_blind.py   # Fig. 6, Table II (~10 min)
python plot_results.py && python plot_results.py real_example
```

## References (to merge with the team list)

[1] W. K. Chu, J. W. Mayer, and M. A. Nicolet, *Backscattering Spectrometry* (Academic Press, New York, 1978).
[7] M. J. Berger, J. S. Coursey, M. A. Zucker, and J. Chang, *ESTAR, PSTAR, and ASTAR: Computer Programs for
Calculating Stopping-Power and Range Tables for Electrons, Protons, and Helium Ions*, NIST Standard
Reference Database 124, https://physics.nist.gov/Star (accessed Dec. 4, 2026).
[8] H. Paul, "The solid–gas difference in stopping powers, and statistical analysis of stopping power data,"
Nucl. Instrum. Methods Phys. Res. B **267**, 9–14 (2009).
[9] M. V. Moro, P. M. Wolf, B. Bruckner, F. Munnik, R. Heller, P. Bauer, and D. Primetzhofer, "Experimental
electronic stopping cross section of tungsten for light ions in a large energy interval," Nucl. Instrum.
Methods Phys. Res. B (2021), https://doi.org/10.1016/j.nimb.2021.04.010.
[10] J. L. Colaux and C. Jeynes, "High accuracy traceable Rutherford backscattering spectrometry of ion
implanted samples," Anal. Methods (2014), https://doi.org/10.1039/C3AY41398E.
[11] M. Nichterwitz, K. Duschek, J. Zehner, S. Oswald, R. Heller, and K. Leistner, *Stabilization of nanoscale
iron films by self-terminated electrodeposition in sulfate electrolyte* (dataset), RODARE (2022),
https://doi.org/10.14278/rodare.1858, CC BY 4.0.
[12] J. L'Ecuyer, J. A. Davies, and N. Matsunami, "How accurate are absolute Rutherford backscattering
yields," Nucl. Instrum. Methods **160**, 337–346 (1979), https://doi.org/10.1016/0029-554X(79)90612-8.
