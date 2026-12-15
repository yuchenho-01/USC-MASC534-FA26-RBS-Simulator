# RBS detector, detection limit, and ultrathin Au analysis

- [Objective 4: Detector response and detection limit](#objective-4-detector-response-and-detection-limit)
- [Resolution and dose](#resolution-and-dose)
- [Case C: Ultrathin Au on glass and Si](#case-c-ultrathin-au-on-glass-and-si)

Install the dependencies in `requirements-m2.txt` and run the commands below
from the project root. Each `--output-dir` can point to a temporary directory
to reproduce the figures and tables without overwriting repository files.

## Objective 4: Detector response and detection limit

The synthetic Au/Si benchmark gives a detection limit of
**1.20619 × 10¹⁵ atoms/cm²** at 95% detection probability. At that limit,
100,000 Poisson trials gave a detection rate of 94.978%.

### Model and decision rule

`src/detector.py` applies Gaussian broadening and supports adding a
constant expected background before drawing independent Poisson counts.
`src/detection_limit.py` sums the expected spectrum over a fixed,
preselected window. The blank mean B includes the modeled target-free
spectrum and flat background. A measured window total is counted as a
detection when it is at least k, the smallest integer with
`P(Poisson(B) >= k) <= alpha`. The code searches for the first sampled
crossing of the target power `1 - beta` and refines it using the full
expected spectrum with the film present. It returns `None` when it finds
no crossing within the search range. The calculation assumes a known
blank mean and a smooth crossing at the scan scale. The threshold and
detection-limit definitions follow [Currie (1968)](https://doi.org/10.1021/ac60259a007).

The Au/Si studies in the first two sections use 2 MeV He⁺, 170° scattering,
normal incidence, 5 msr, and 2 keV channels. Charge is collected charge
in µC. The detection-limit baseline uses **0.10 µC**, **15 keV FWHM**, a
fixed **1810–1880 keV** window, **2 background counts/channel** and
`alpha = beta = 0.05`. The window includes 36 channel centers and negligible
modeled Si counts, so B = 72. The threshold is **87 counts**, its actual
false-positive probability is **4.6979%**, and the total mean required
for 95% detection probability is **102.8893 counts**. The limit converts
to **0.20444 nm** at a bulk Au atomic density of 5.90 × 10²² atoms/cm³.

For a hand check with B = 1, the Poisson probability of at least 3 counts
is 0.08030 and that of at least 4 is 0.01899. At alpha = 0.05 the threshold
is therefore 4. For the Au/Si blank, the limit, and twice the limit,
100,000 trials per point gave detection rates of 4.753%, 94.978%, and
100.000%, respectively. The centered-peak detector check recovered
15.0005 keV FWHM and 1,000 integrated counts for an input with 1,000 counts.

### Reproduce and inspect

```bash
python src/demo_detection_limit.py --output-dir /tmp/rbs-objective4
python src/check_inverse.py
python src/check_page.py
```

[Detection probability curve](figures/objective4_power.png) ·
[Supplemental sensitivity table](results/objective4_sensitivity.csv)

The supplemental table contains charge points of 0.01 and 0.03 µC and
background points of 0, 1, 5 and 10 counts/channel. The baseline and the
other charge and resolution points appear in the two instrument scan
tables below. All three tables retain the actual false-positive probability
for their conditions.

## Resolution and dose

In the synthetic 20 nm Au/Si study, using an incorrect detector FWHM caused
a substantial thickness bias. Increasing the actual dose reduced counting
scatter. Changing the assumed dose for the same spectrum biased inferred
thickness and worsened the full-spectrum fit.

`src/analyze_resolution_dose.py` reads Yukai's thickness-scan tables for
resolution and actual dose, adds Objective 4 detection limits on the same
parameter grids, and runs a fixed-spectrum calibration study. The thickness
studies use 8 replicates per FWHM and 12 per actual dose. Empirical SD is
the sample standard deviation, and predicted 1σ values are averaged over
the fits.

### Detector resolution

The 20 nm thickness study uses **10 µC**. From 8 to 40 keV FWHM, the
Au peak height fell from 23,073 to 12,968 counts per 2 keV channel, the
measured width at half maximum rose from 26.71 to 52.44 keV, and integrated
Au yield stayed near 304,204 counts. At true FWHM of 40 keV, the width method
overestimated thickness by 98.4%. A fit that assumed 15 keV overestimated
it by 68.2%. With the correct FWHM the mean fit bias was within 0.10% across
the grid.

The detection-limit resolution table uses **0.10 µC** and the Objective 4
window and background. From 15 to 40 keV FWHM the limit rose from
1.206 × 10¹⁵ to 1.249 × 10¹⁵ atoms/cm² (+3.5%). Most of the modeled dilute
Au signal stays inside this window even at 40 keV.

[Au spectra and detection limits at 0.10 µC](figures/instrument_resolution.png) ·
[Resolution and detection-limit table](results/instrument_resolution.csv)

### Actual dose and dose calibration bias

With FWHM fixed at 15 keV, increasing collected charge from 0.10 to 10 µC
raised the expected Au yield of the 20 nm film from 3,042 to 304,204
counts. The fitted thickness SD fell from 1.73% to 0.12% of the true
thickness. Mean predicted counting uncertainty fell from 1.31% to 0.13%.
With the modeled flat background fixed, the detection limit fell from
1.206 × 10¹⁵ to 1.206 × 10¹³ atoms/cm². The required excess counts stay
fixed while the signal grows roughly in proportion to actual charge.
For low Au coverage, the expected window signal is approximately
`S ≈ c Q N`, where `Q` is actual collected charge, `N` is Au areal
density, and `c` is fixed by the geometry, FWHM and energy window.
With a fixed blank and a fixed target detection probability, the required
excess counts `S_req` are constant, so `N_DL ≈ S_req / (c Q) ∝ 1/Q`.
High-dose limits are model projections for areal coverage and can
correspond to equivalent bulk thicknesses below one monolayer.

The calibration study reuses one deterministic 20 nm spectrum generated
at 10 µC and 15 keV FWHM. Only the assumed charge changes, from 8 to 12 µC.
The 1200–2050 keV Au integration window always contains 304,204 expected
counts. The full-spectrum fit uses 900–2050 keV and varies only the Au
amount, keeping the Si substrate and energy calibration fixed.

| Assumed charge | Area-method thickness bias | Full-fit thickness bias | Full-fit reduced χ² |
|---|---:|---:|---:|
| 9 µC | +11.03% | +2.39% | 29.3 |
| 10 µC | −0.00006% | 0.00% | 0.0 |
| 11 µC | −9.04% | −2.31% | 23.7 |

Inverse-dose scaling alone predicts +11.11% and −9.09% at 9 and 11 µC.
The Si signal and Au peak shape constrain the full fit, so changing
only the Au thickness leaves the normalization mismatch visible in
the residuals.

### Reproduce and inspect

```bash
python src/analyze_resolution_dose.py --output-dir /tmp/rbs-instrument-analysis
```

[Fixed-spectrum dose calibration bias](figures/instrument_dose.png) ·
[Actual-dose and detection-limit table](results/instrument_actual_dose.csv) ·
[Calibration table](results/instrument_dose_calibration.csv)

### Experimental checks for the Au/Si studies

- Confirm the Au energy window, detector FWHM near that window, and the
  chosen alpha and beta. The resolution dependence of the detection limit
  depends on how much signal and background stay in the selected window.
- Confirm whether the logged dose is collected charge, incident ions or
  ions × sr, and verify the ion charge state and detector solid angle.
  At the same collected charge, He²⁺ corresponds to half as many ions as He⁺.
- Verify the background against blank measurements and check its dose
  dependence. The modeled blank is known and fixed. Using an estimated
  blank requires accounting for its uncertainty to interpret error rates.
- Report Au areal density alongside any equivalent thickness, and state
  the Au density used for the conversion.

## Case C: Ultrathin Au on glass and Si

The digitized 5 s glass peak is about 1.58 times as wide as the Si peak
and has a low-energy tail. A broader Gaussian response can reproduce a
similar width ratio, while a model with varying Au thickness also
produces low-energy asymmetry.

Source: Malinský, Slepička, Hnatowicz and Švorčík, *Nanoscale Research Letters*
7, 241 (2012), [DOI 10.1186/1556-276X-7-241](https://doi.org/10.1186/1556-276X-7-241).
Figure 4 was traced from [the open PDF, page 4](https://d-nb.info/1239536003/34#page=4).
The paper is CC BY 2.0.

### Experimental evidence

| Passage | Evidence used |
|---|---|
| Methods, pp. 1–2 | Au was sputtered simultaneously onto glass and Si(100). RBS used 1.75 MeV ⁴He, normal incidence, 170° laboratory scattering and a typical detector FWHM of 15 keV. |
| Figure 4, p. 4 | The 5 s curves are plotted against channel number with equalized maxima. The glass peak is wider and extends farther on the low-channel side. |
| Table 2, p. 5 | At 5 s the reported moment widths σ are 4.6 keV on glass and 2.9 keV on Si. The S column is a width expressed on an areal-density scale, as indicated by the table heading. The growth-model coverages below come from Eq. (2) and Table 1. |
| Figures 2, 5 and 6, pp. 3, 5–6 | The published AFM images show bare, 30 s and 150 s specimens. Figure 6 summarizes roughness versus time. The discussion describes isolated grains of different sizes at early deposition on glass. These observations support a morphology interpretation, with the image examples taken at different times from the 5 s RBS comparison. |

No public raw counts or channel-to-keV calibration for these two traces
were located. Approximate marker centers were digitized from Figure 4 within
the peak region and normalized to each digitized maximum. Figure 4 is plotted
in channels and the simulations are plotted in keV. Each plot is centered on
its peak. The trace values are suitable for a relative shape comparison.

### Can resolution explain the spectrum?

The digitized FWHM is approximately 6.30 channels for Si and 9.99 for
glass, a ratio of 1.58. To quantify the asymmetry, the half-width index is
(low-side half-width − high-side half-width) / FWHM. The index is about
0.001 for Si and 0.121 for glass. Marker placement and the truncated trace
limit the precision of these estimates.

The model uses the reported beam and geometry and takes the Au signal
from the top film. It compares uniform films at the 5 s coverages predicted
by Eq. (2), sweeping the hypothetical glass response from 10 to 24 keV.
At the nominal 15 keV detector FWHM the two modeled peak widths are
15.09 keV for Si and 15.03 keV for glass. A hypothetical glass-only FWHM
of 24 keV produces a width ratio of 1.59 relative to the Si model at 15 keV.
Its asymmetry index remains below 0.001. The hypothetical 24 keV is a
sensitivity check. The reported nominal FWHM is 15 keV.

An illustrative glass model lets 95% of the area have half the mean Au
coverage and the other 5% carry the remainder, preserving the same mean.
At 15 keV this model produces a low-energy tail, an asymmetry index of
0.090 and a width of 18.81 keV. This example explains how varying Au
thickness can produce asymmetry. The area fractions are modeling
assumptions. The model width ratio is about 1.25, compared with about 1.58
in the traced data. The published σ and nominal FWHM should be checked
against the authors' calibration and width procedure before any absolute
deconvolution. For example, a 15 keV Gaussian has σ ≈ 6.37 keV.

### Equivalent thickness

Eq. (2) with the published Table 1 parameters gives 5 s coverages of
6.10 × 10¹⁵ atoms/cm² for glass and 1.01 × 10¹⁶ atoms/cm² for Si. These
are evaluations of the authors' fitted growth curves. The observed Figure 4
peaks are used only for shape metrics.

| Assumed Au atomic density | Au on glass (nm) | Au on Si (nm) |
|---|---:|---:|
| Bulk (5.90 × 10²² atoms/cm³) | 1.03 | 1.71 |
| 80% of bulk | 1.29 | 2.13 |
| 60% of bulk | 1.72 | 2.84 |

These values describe area-averaged equivalent thicknesses. Local island
heights require spatial measurements or additional morphology constraints.

### Reproduce and review

```bash
python src/analyze_case_c.py --output-dir /tmp/rbs-case-c
```

[Shape figure](figures/case_c_spectrum.png) ·
[Digitized markers](results/case_c_figure4_trace.csv) ·
[Shape metrics](results/case_c_shape_metrics.csv) ·
[Density sensitivity](results/case_c_density.csv)

Before using this case in the report, check the Figure 4 normalization,
the Table 2 width convention, and the specimen times in the AFM captions.
An absolute fit would require the raw spectra, energy calibration and
sample-specific detector response. Report the coverage in atoms/cm² and
state the density assumption for any conversion to nm.

## Integrated Streamlit app

Launch from the repository root after installing `requirements-m2.txt`.

```bash
python -m streamlit run app/streamlit_app.py
```

Choose Forward simulation, Thickness and composition, or Detection limit
in the sidebar. All three pages use the same sidebar layout. Beam energy,
scattering angle, incidence angle, and FWHM carry across pages using shared
geometry. The inverse page uses shared geometry by default for synthetic
spectra. Measured, uploaded, and blind spectra start with the settings
available for that spectrum. Enable **Use shared beam geometry** to use
the shared values there as well.

Each page keeps its own charge, charge state, and solid angle. Forward
starts at He²⁺, 10 µC and 5 msr, the synthetic inverse example at He⁺,
10 µC and 5 msr, and detection at He⁺, 0.10 µC and 5 msr. The sidebar shows
the resulting ions × sr. On the forward page, FWHM is disabled until
detector broadening is enabled. On the measured inverse page, charge
inputs are disabled when fitting dose from the substrate. The synthetic
inverse case still uses those inputs to generate the spectrum.

The forward page supports a pure film on Si, an optional L’Ecuyer correction
(default off), and download of a two-column expected spectrum. It scales
the existing forward model's yield to the charge state selected in the
app, using the same dose conversion as the inverse and detection pages.
The count metrics sum the displayed channels for the total, selected film,
and Si substrate using the current broadening setting.
In **Make a synthetic spectrum**, **Resample** draws new Poisson counts at
the same measurement settings. Changing fit options keeps the sampled
spectrum. Use **Advanced settings → Noise seed** and enter **1** to
reproduce the handbook example. Fit again after resampling.
The standalone inverse page remains available through
`python -m streamlit run app/pages/2_Thickness_and_Composition.py`.
The detection page assumes a pure surface film, a Si substrate, a fixed
energy window, and a known background in the calculation modes. Fit and detection windows are
page-specific. The measured inverse fitted dose is shown in the inverse
result and is not automatically reused on the detection page. The power
curve displays areal density in scientific notation (atoms/cm²). The
**Calculation** shows the selected element, the bulk atomic density used
for equivalent thickness, and the theoretical surface edge from the beam
energy and elastic scattering kinematic factor.

Choose **Background model** in the Detection Limit sidebar:

- **Flat background** adds the same number of expected counts per channel to
  the simulated Si spectrum. The default Au/Si benchmark still uses 2 counts/channel.
- **Linear background** interpolates between the two entered counts/channel
  at the window boundaries. Each channel centre inside the window uses its
  interpolated value. The blank mean includes the sum of these values and the
  Si contribution. Outside the interval, the added background is held at the
  nearest endpoint. With 2 and 4 counts/channel at 1810 and 1880 keV, the
  default window contains 36 channels and the added background totals 108 counts.
- **Overlapping element (Pt)** uses a Pt film on Si as the blank. The sample
  adds Au above Pt. This mode appears only when Au is selected and the Pt
  layer starts at 5 nm. Selecting another target restores Flat background
  if Pt overlap was active. The model includes Pt and Si scattering and
  the change in their spectra caused by the Au film.

Selecting a different target resets the default window around its
theoretical surface edge, aligned to the 2 keV output grid. The default
Au setup (2000 keV, 170°) retains 1810–1880 keV. Manual window edits persist
while the target element stays selected.

On first load and whenever a sidebar input changes, **Calculation** uses
the smallest integer threshold that satisfies the false-positive cap and
automatically recalculates the detection limit, equivalent thickness,
probability curve, and its downloadable CSV.

Editing **Detection threshold** in the results area immediately updates
the actual false-positive rate and **Satisfied** or **Unsatisfied**.
The comparison uses the unrounded probability. Click **Update** beside
the detection limit to apply the edited threshold to the results and
CSV. **Update** is available only when the threshold satisfies the cap.
**Reset to automatic threshold** restores the threshold in the input
box. Click **Update** to apply that reset to the results. For the default Au/Si example, 86 counts gives 5.89%
(**Unsatisfied**) and 87 counts gives 4.70% (**Satisfied**).

Forward simulation has **Simulation** and **Physical model** tabs. The
model notes cover charge, solid angle and film units, elastic scattering
kinematics, energy loss, Rutherford yield, optional L’Ecuyer screening
and Gaussian detector resolution. Detection limit has **Calculation**
and **Physical model** tabs. Its model notes explain the window sum,
Poisson threshold, target detection probability, coverage search,
bulk-equivalent thickness and assumptions about the blank and background.
On this tab, the saved resolution plots appear on the right: the 20 nm
Au spectrum at 10 µC above the detection-limit curve at 0.10 µC.
The plots use the recorded settings independently of the live controls.
Below the model, **Worked example: measured bare Si reference** shows
Kalas et al. (2020), Figure 13(a), cropped to the RBS panel from the
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) original. The
published conditions are 1.6 MeV He⁺, a 165° scattering angle, and 20 keV
detector resolution. The horizontal axis is detector channel number,
the vertical axis is yield in counts, and plus signs mark the measured
bare Si reference. Other markers are measurements on SiGe films and red
lines are simulations. A window covering the Si plateau accumulates more
blank counts than the region near the Ge signal. The figure illustrates
window selection. Independent per-channel blank counts and matched
acquisition conditions are needed for a quantitative detection limit.
[Source article](https://doi.org/10.1038/s41598-020-74881-5)

### Confirm before the team demo

- Confirm the final repository branch and include the new app files and
  Liting files in the team handoff.
- Confirm He⁺ or He²⁺, whether logged dose means charge in µC, incident ions,
  or ions × sr, and the detector solid angle. For a comparison across pages,
  enter and verify the same ions × sr.
- Confirm whether the report uses pure Rutherford or L’Ecuyer screening.
  Screening is available on the forward page and remains off in the
  current inverse and detection models.
- Verify the chosen material densities, fit window and detection window.
  For measured limits, verify the blank background and account for any
  uncertainty of its estimate before reporting error rates.
- Run the three pages on the submission machine with the final team
  settings. Start with the bundled synthetic Au/Si examples.

### Case Studies walkthrough

Open **Case Studies** from the Streamlit sidebar. Each tab uses saved case
conditions independently of the beam and dose controls on the analysis pages.

- **Case A** compares fitted Fe and total Fe for HZDR samples with Fe on
  Au/Cr/SiO₂/Si and an iron oxide cap where present. The multiplier scales
  the fixed Fe₀.₄O₀.₆ cap from its nominal 40 × 10¹⁵ atoms/cm². Total Fe
  equals fitted Fe layer plus 0.40 times the scaled cap areal density.
  The selected measured trace uses its acquisition-file calibration. The
  fixed KL_83_1 fit and residuals use fitted energy calibration. The two
  panels label their input files.
- **Case B** shows Member 1's simulated roughness and diffusion comparison.
  Select abrupt, roughness or diffusion to read the 1696–1760 keV valley
  counts from Table 10. [Chambers et al. (2010)](https://doi.org/10.1016/j.surfrep.2010.09.001)
  provides the experimental background.
- **Case C** places the digitized Figure 4 shapes next to the simulated
  scenarios. Use the FWHM selector to filter the saved shape metrics and the
  density selector to compare the two equivalent thicknesses. The figure
  stays fixed as a reference.

The page reads repository results and does not rerun or overwrite the studies.
