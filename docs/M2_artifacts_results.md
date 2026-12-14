# Artifacts: how they bias thickness and composition, and how far published RBS claims survive them

*Sections for the README: Roughness Model, Artifact-induced Parameter Bias, Parameter Ambiguity, Absolute vs
Relative Claims, Robustness Indicator and Case A Analysis. Numbers come from the
CSV files in `docs/results/`; every figure and table can be regenerated with the commands in Section G.
Literature: `docs/literature_comparison.md`.*

**Summary.** We added three artifacts to the inverse analysis (electron screening, rough layers, intermixed
interfaces) and asked, for each of seven artifacts, how far an analysis that ignores it is biased and whether
the fit warns the analyst. The dangerous artifacts are the **silent** ones: a 4 % stopping-power error passes
fully into every areal density when the dose is taken from the substrate, and gas- instead of solid-phase
oxygen stopping shifts O/metal ratios by 12 %, both with no increase in χ². Wrong resolution and roughness of a
heavy top film bias results by 3–6 % but are **loud** (χ²_red rises 2–18×). Roughness and intermixing are
partly degenerate: a rough-film model fits intermixed spectra almost as well as the true model, so edge
broadening alone does not prove interdiffusion. On the standard RBS spectra of Case A, scaling the fixed oxide
cap by ±25 % moves the Fe layer by about 11.5 % on average but total Fe by at most 1.1 % in 7 of 8 spectra, and
the three cap assumptions leave similar, structured residuals around the Fe signal: within this model and test
range, these spectra do not decide how Fe is shared between cap and layer. That is a low sensitivity of total Fe to one assumption, not its measurement
precision (a different resolution treatment moves total Fe by 7.2 % on average). The Au low-energy tail is
consistent with the energy straggling our model lacks; these results cannot say how much of it is straggling
and how much roughness. The paper's conclusions on stability (Fig. 4, in situ
liquid-cell RBS with EQCM) and on the oxide/metal ratio (Fig. 5, ARXPS) rest on measurements our spectra do
not cover; what our analysis adds is why a layer split from standard RBS alone would be model-dependent.

## A. Roughness model

**Model.** Following Mayer [M02], a rough layer is described by a distribution of local areal densities d with
mean d̄ and standard deviation σ, taken as a Gamma distribution (only positive thicknesses):
$p(d) = \beta^\alpha d^{\alpha-1} e^{-\beta d}/\Gamma(\alpha)$, $\alpha = \bar d^2/\sigma^2$, $\beta = \bar d/\sigma^2$.
The spectrum is the average of flat-layer spectra (forward model of Objective 1) at n equal-probability
thicknesses $d_k = F^{-1}((k+\tfrac12)/n)$, rescaled so that their mean is exactly d̄ (the layer keeps its atoms).
Layers below the rough layer move with it; correlations between the thickness seen on the way in and out are
neglected, as in [M02] (acceptable near 180°, not at grazing angles). Parameter: r = σ/d̄ (`Setup.rough = {i: r}`,
fit parameter `"rough:i"`), n = 16 by default.

**Intermixing** (for comparison): the concentration of layer i's material across the interface with layer i+1
follows ½ erfc(z/√2 s), cut into 8 sublayers over ±2.5 s; both neighbours give 2.5 s of their own areal density,
so atoms are conserved (`Setup.mix = {i: s}`, fit parameter `"mix:i"`; s limited to 95 % of the thinner
neighbour).

**Validation** (`src/check_artifacts.py`, 29 checks; all 29 pass with the current `rbs_sim`. With an `rbs_sim` that predates Member 1's `screening` switch, 26 pass and the 3 checks of that interface are reported as skipped):

| Check | Expected (literature or exact) | Result |
|---|---|---|
| r → 0 | flat-layer spectrum | identical (difference < 10⁻⁶ of the maximum) |
| atoms of the rough layer | conserved | Au signal area within 0.06 / 0.24 / 0.66 % at r = 0.3 / 0.6 / 1.0 (the small rise is the 1/E² cross section in thicker parts) |
| high-energy edge | unaffected until r ≈ 0.6, then lower [M02] | height ratio 0.999 / 0.980 / 0.887 at r = 0.3 / 0.6 / 1.0 |
| low-energy half-height E½ of a resolved film | robust thickness measure until r ≈ 0.6 [M02] | moves 1.6 / 6.3 keV at r = 0.3 / 0.5 for a 142 keV wide Au signal (< 5 %) |
| fit of a rough synthetic Au film (r = 0.3, 2.3×10⁵ Au counts) | recovers r and Nt | r = 0.297 ± 0.003, Nt within 0.13 %; the flat-model fit is biased by +6.5 % with χ²_red 34.9 vs 0.79 |
| intermixing | atoms conserved, s recovered | exact; s = 21.7 for a true 20 (10¹⁵ at/cm²) |
| intermixing on both sides of a thin layer (Au 60 / Cr 30 / Si 300, s = 12 on each side) | the two zones together take at most 95 % of the Cr; no atoms created | Cr core 1.5, layers handed to the simulator contain Cr 30 / Au 60 / Si 300; applied s = 5.7 on each side is reported (input 12); single-interface results identical to before |
| screening factor | L'Ecuyer 1 − 0.049 Z₁Z₂^{4/3}/E_c (the same function as `rbs_sim`'s `screening="lecuyer"`); Andersen as in SIMNRA | Au 0.980 (L'Ecuyer), 0.980 (Andersen) at 1.7 MeV, 170°; screening in `rbs_sim` and in the inverse code at the same time is refused |

## B. Artifact-induced parameter bias

Spectra were generated with one artifact (1.7 MeV ⁴He⁺, 170°, 16 keV, ~10⁶ counts, Poisson noise) and analysed
with the usual model without it, on the same noise realisation as an artifact-free reference
(`src/artifact_study.py matrix`, `artifacts_matrix.csv`). "Dose fit" = ions × sr fitted from the substrate
(our default for measured spectra); "dose fixed" = taken from the charge.

![Artifact matrix](figures/fig_m2_art_matrix.png)

**FIG. A1.** Bias of the naive analysis. Hatched bars: the fit still looks fine (χ²_red within 20 % of the
artifact-free fit) — nothing in the spectrum warns the analyst.

**TABLE A1.** Largest biases (dose fitted from the substrate unless stated).

| Artifact (in the data, not in the analysis) | Au film on Si | Case A stack (Fe / Au / Cr / O/Si) | TiO₁.₉ on Si (Nt / O/Ti) | Fit warns? |
|---|---|---|---|---|
| stopping power +4 % | +3.8 % | +4.0 / +3.8 / +4.9 / +0.1 % | +3.5 / −1.8 % | **no** (χ²_red 1.04–1.10 vs 1.07–1.34); with dose fixed: yes |
| gas- instead of solid-phase O stopping | — | O/Si **+12.2 %** | +8.6 / **+12.3 %** | **no** for the oxide film (1.02 vs 1.34), weakly in the stack (1.32 vs 1.07) |
| screening (Andersen) | −0.4 % | +1.0 / −1.5 / +1.6 / −0.2 % | +0.1 / +0.5 % | no, but small |
| intermixing, s = 15×10¹⁵ at/cm² (input; in the stack the 16×10¹⁵ Cr layer limits the Au/Cr zone to s = 6.1) | +0.6 % | ≤ 0.4 % | −0.2 / −1.6 % | no, but small |
| roughness r = 0.3 (Au film; Au layer in the stack; oxide) | +5.3 % | +4.7 / +1.0 / 0.0 / −2.4 % | +1.8 / +1.5 % | yes (χ²_red 2.2–19) |
| resolution 18.4 keV analysed with 16 keV fixed | +2.9 % | −4.8 / +6.1 / −2.2 / −3.4 % | ≈ 0 | yes (χ²_red 2.8–18) |
| dose +3 % (dose fixed) | +0.9 % | −1.6 / +2.2 / +1.3 / −2.2 % | −0.8 / −3.9 % | yes (χ²_red 2.0–2.6) |

Two things follow. (1) A full-spectrum fit uses both the heights and the edge positions of the signals, so an
artifact that changes only heights (screening, dose) is partly resisted by the width information; with
~10⁶ counts the edges carry more information than the area (also seen in `M2_methods_results.md` D.2).
(2) The silent artifacts can only be caught with information from outside the spectrum: a known stoichiometry
(thermal SiO₂ has O/Si = 2), a reference sample, or a dose from a calibrated charge measurement.

## C. Parameter ambiguity

`src/artifact_study.py ambiguity` → `artifacts_ambiguity.csv`, `artifacts_correlations.csv`.

![Ambiguity](figures/fig_m2_art_ambiguity.png)

**FIG. A2.** Roughness or intermixing? A 100×10¹⁵ at/cm² (17 nm) Au film on Si generated with one and fitted
with the other; deviance of the wrong model minus the true model, at three dose levels. The dashed line
ΔD = 9 is a reference level only: the two models are not nested, so it is not a calibrated significance test.

* **Rough data, fitted as intermixed:** ΔD exceeds 9 above σ ≈ 15×10¹⁵ at/cm² (2.3×10⁴ Au counts), ≈ 12
  (2.3×10⁵) and ≈ 8 (2.3×10⁶). (For σ ≥ 20×10¹⁵ the intermixing fit reaches its limit: the mixed zone
  cannot be wider than the film.)
* **Intermixed data, fitted as rough:** ΔD stays below 3.2 at 2.3×10⁴ counts for every width up to
  30×10¹⁵ at/cm², and exceeds 9 only above s ≈ 17 at 2.3×10⁵ and s ≈ 11 at 2.3×10⁶ counts. A rough-film model can imitate an
  intermixed interface; the reverse is harder. **An RBS claim of interdiffusion from edge broadening needs an
  independent roughness measurement** (AFM, cross-section TEM/STEM). This concerns broadened edges of a few
  nanometres. A deep tail that fills the valley between two signals is a different situation: the Case B
  analysis of Member 1 (`docs/README_artifacts_M1.md`, `src/artifact_caseB.py`) finds that thickness
  non-uniformity of plausible size adds far fewer valley counts than La diffusion does.
* In every case the flat model is clearly worse once the broadening exceeds ~10–15×10¹⁵ at/cm²: the broadening is
  measurable, its cause is not.

**TABLE A2.** Parameter pairs that trade off (synthetic, ~10⁶ counts).

| Pair | Result | Consequence |
|---|---|---|
| oxide cap Nt vs Fe layer Nt (Case A stack, cap free) | correlation −0.990 (errors 4.3 % and 2.5 %) | only their sum, total Fe, is well determined |
| Au Nt vs FWHM (5, 10, 51 nm Au) | correlation −0.07 / −0.25 / −0.40 when the FWHM is fitted | fitting the resolution costs little; fixing a wrong one biases Nt (Table A1) |
| dose (fitted from substrate) vs stopping power | data with stopping +4 %: dose −3.75 %, Au Nt +3.83 % | a substrate-normalised areal density is only as good as the stopping power |

## D. Absolute vs relative claims

An **absolute** claim (this film has 59×10¹⁵ Fe atoms/cm²) carries every systematic term. A **relative**
claim (sample A has more Fe than sample B, measured and analysed the same way) carries only the part of each
term that differs from spectrum to spectrum. For each systematic we computed the mean shift over the spectra
(absolute) and the SD of the shift between spectra (relative) (`src/case_a_audit.py relative` →
`caseA_relative.csv`).

![Case A](figures/fig_m2_caseA.png)

**FIG. A3.** Left: effect on total Fe of the Case A samples — mean shift vs spectrum-to-spectrum spread of the
shift. Right: χ²_red of five spectra with the extra artifact models (Section E).

**TABLE A3.** Total Fe (Case A).

| Systematic | n | Mean shift (absolute) | SD of the shift (relative) |
|---|---|---|---|
| stopping power ×1.04, dose from substrate | all | +4.0 % | 0 (common factor) |
| dose from charge ×1.03 | all | +3.0 % | 0 (common factor) |
| resolution fixed at header value instead of fitted | 46 | −7.2 % | 2.7 % |
| oxygen stopping gas instead of solid | 46 | −0.7 % | 0.6 % |
| oxide cap ×0.75 / ×1.25 | 8 | +0.1 / −0.3 % | 1.1 / 0.4 % |
| screening (Andersen) | 5 | −0.4 % | 0.8 % |
| + rough Au / + Au–Cr / + Fe–Au intermixing | 5 | −0.4 / 0.0 / −0.3 % | 0.4 / 0.5 / 0.8 % |

For the Fe **layer alone** the oxide cap ×0.75 / ×1.25 shifts the mean by +11.5 / −11.6 % (SD 4.9 / 3.7 %).
Refits that change one small modelling choice move total Fe by 0.4–0.8 % in different directions from spectrum
to spectrum; this sets a floor for sample-to-sample comparisons in addition to counting statistics (1.2 % for Fe).
These numbers belong to the standard (vacuum) spectra analysed here. They are not uncertainties of the in situ
liquid-cell spectra behind the paper's Fig. 4 (different stack: Si₃N₄ window and electrolyte, 100 s spectra,
possible beam effects).

## E. Case A: the HZDR Fe / Au / Cr / SiO₂ / Si spectra (Nichterwitz et al. 2022)

**Which result rests on which measurement** (full text and corrigendum read):

| Published result | Measurement in the paper | Covered by our spectra? |
|---|---|---|
| Thickness control of self-terminated layers (Figs. 1–3) | EQCM (Sauerbrey equation) | no |
| Deposition and stability after switching the potential off (Fig. 4) | in situ liquid-cell RBS (1.7 MeV He⁺ through a 150 nm Si₃N₄ window coated with 4 nm Cr and 100 nm Au, 100 s spectra, SIMNRA), compared with EQCM | no — the liquid-cell spectra of RODARE 1858 are not in our repo |
| Metallic vs oxidised Fe; higher iron oxide/iron ratio after self-termination (Fig. 5) | ARXPS; the authors state the smooth-layer assumption and that air oxidation during transfer may mask differences | no |
| Island growth; smoother self-terminated layers (Fig. 6) | TEM; AFM (RMS 1.9 vs 1.1 nm) | no |
| — | standard (vacuum) RBS of Fe on Au / Cr / SiO₂ / Si: 46 spectra with SIMNRA 5.80 projects, in the dataset but not shown in the main text (supplementary material not checked) | **yes: this is what we analysed** |

The corrigendum (Electrochim. Acta 436, 141398, 2022) corrects the current-density model calculations of the
supplementary Fig. S1 and the related text, and states that the general findings and conclusions are
unaltered; it does not concern RBS. Our Case A is therefore an audit of the **standard-RBS layer analysis in
the dataset**, plus a statement of what standard RBS alone can and cannot decide. It does not test Fig. 4 or
Fig. 5 directly.

**What we did.** Besides the earlier 46-spectrum analysis, cap test and resolution test
(`M2_methods_results.md` C.2–C.4): refits of five representative spectra with screening, a rough Au layer, or
intermixed Au/Cr or Fe/Au interfaces (`caseA_variants.csv`), and a residual check of the three cap assumptions
on the eight cap-test spectra (`caseA_cap_residuals.csv`).

**Findings.**

1. **Total Fe is insensitive to the cap assumption; the Fe layer is not.** Every capped SIMNRA project uses the
   same cap, Fe₀.₄O₀.₆ with 40×10¹⁵ at/cm². Scaling it by ±25 % (composition fixed) moves the Fe layer by
   6–22 % (mean ±11.5 %) but total Fe by at most 1.1 % in seven spectra and 2.5 % in one (KL_83_24). With the
   cap free, cap and Fe layer are anticorrelated (r = −0.99, synthetic). This is the sensitivity to **one**
   assumption, not the precision of total Fe: fixing the resolution at the header value instead of fitting it
   moves total Fe by −7.2 % on average (46 spectra), and our total Fe differs from SIMNRA's by −3.5 ± 2.9 %.
2. **The three cap assumptions leave similar residuals around the Fe signal.** In the channels where the Fe
   signal is above 10 % of its maximum (≈ 1255–1290 keV, 20–21 channels), the deviance changes by −0.4 to −1.5
   (cap ×0.75) and +0.6 to +2.0 (cap ×1.25) after dividing by the global χ²_red; over the whole spectrum by
   −3.0 to +4.5. These scores are a relative measure only: the residuals are structured (χ² per channel 5–11
   in the Fe window), so no significance level is attached to them. The differences are small compared with
   the 6–22 % change of the Fe layer, and the residual pattern around the Fe peak is nearly the same for all
   three (Fig. A5), i.e. the misfit there comes from something the three settings share. In the Fe window the
   thinner cap scores slightly better and the thicker one slightly worse in all eight spectra; over the whole
   spectrum this does not hold for every spectrum (180 scores worse with the thinner cap). **Within this model
   and test range, these spectra do not decide how Fe is shared between an oxide cap and the metal layer.**
3. **The Au low-energy tail is at the back of the Au layer and is consistent with straggling.** A rough Au layer lowers
   χ²_red by 22–27 % (e.g. KL_83_1: 10.3 → 8.1) and the fitted FWHM drops from 17.5–18.8 keV to 15.8–17.0 keV,
   close to the 16 keV detector value. Fe/Au intermixing goes to zero; Au/Cr intermixing runs into the limit set
   by the thin Cr layer and hardly helps (10.3 → 10.1). But the fitted Au "roughness" (σ/mean = 0.24–0.35) is
   only 1.3–1.4× the spread that would broaden the Au back edge as much as Bohr straggling does (0.18–0.24;
   `caseA_rough_vs_straggling.csv`), and our model has no straggling. The tail is therefore compatible with the
   energy straggling our model leaves out, possibly together with some Au thickness non-uniformity; the present
   results cannot separate the two (Bohr is only an upper estimate of the straggling), and they do not show
   interface roughness.
4. **Two-way audit: three apparent disagreements with SIMNRA come from our model** (no straggling → effective
   FWHM 18.4 keV; no screening → Au 2 % off; gas-phase O → O/Si 1.80). The Bohr straggling at the Au back edge
   (8.3–9.7 keV FWHM) combined with the 16 keV detector gives 18.0–18.7 keV, consistent with our fitted
   17.5–18.9 keV (`caseA_straggling.csv`). None of these is a criticism of the authors.
5. **A remark on the dataset, not on a published figure.** In the standard-RBS SIMNRA projects the simulated
   spectrum holds a median 4.8 % fewer counts than the measured one in the Au window (fewer by > 3 % in 37 of
   46) and 2.0 % more in the Fe window, and many layer values are round numbers (SiO₂ 650, 670 or 700)
   (`M2_methods_results.md` C.2). These projects are not the basis of a
   main-text figure.
6. **Absolute scale (standard spectra).** Our dose from the Si substrate is 3.0 ± 0.8 % below the value in the
   files, the size of a stopping-power uncertainty; an absolute areal density from these standard spectra
   carries a ~4 % stopping-power / dose term. This estimate comes from the vacuum spectra and says nothing about
   the calibration of the liquid-cell measurements (window, electrolyte, beam effects), so we do not use it to
   judge the RBS–EQCM difference in Fig. 4b.

![Cap residuals](figures/fig_m2_caseA_cap_residuals.png)

**FIG. A5.** Left: spectrum 11_links (Fe-layer change closest to the median) fitted with the fixed cap ×0.75,
×1 and ×1.25, all on the energy calibration of the ×1 fit (same channels); dotted and dashed lines are the
Fe in the cap and in the layer; bottom: normalised residuals, similar and structured for all three. Right: all
eight spectra — deviance relative to cap ×1, divided by χ²_red, in the Fe window (dots) and over the whole
spectrum (crosses), against the change of the Fe layer; a relative score without a significance level.

**Robustness** (`robustness.csv`, standard spectra only): with counting statistics, the cap (±25 %) and the
interface model as uncertainties and screening applied as a correction, total Fe has σ ≈ 4.2 % as an absolute
value (stopping power dominates) and σ ≈ 2.6 % for a sample-to-sample difference, so differences below about
8 % between two **standard** spectra of this kind are not robust (R < 3). This threshold must not be carried
over to the in situ points of Fig. 4.

**Constructive comments, matched to the measurements.**

* **Oxide/metal split (Fig. 5).** The paper takes metallic vs oxidised Fe from ARXPS, which is the right tool:
  our check shows that, within our model, standard RBS alone does not fix how Fe is shared between an oxide
  cap and a metal layer (similar residuals, Fe layer ±11.5 %). Where RBS Fe thicknesses are quoted, they should be read as total Fe.
* **Overshoot after switch-off (Fig. 4).** The first explanation offered — Fe²⁺ near the electrode counted as
  layer Fe — is a depth-assignment question of the same kind: RBS counts Fe atoms per area, and placing them in
  the solid layer or in a thin electrolyte zone above it changes only their depth. A direct test would fit the
  in situ spectra at matched times before and after switch-off with both placements in a liquid-cell model
  (window + electrolyte) and report whether the spectra tell them apart, and how much Fe is retained. We have
  not done this; the liquid-cell spectra are in RODARE 1858.
* **Beam ion.** Section 2 states a 1.7 MeV He⁺ beam; Section 3.2 mentions He²⁺. One word of clarification
  would help: for a dose taken from the charge, the charge state is a factor of two (no effect if the dose is
  fitted).
* **Dataset.** For the standard-RBS projects shared in RODARE, fitting the simulations to the counts (or giving
  the residuals) would make them usable as reference values (Au window −4.8 % median).

## F. Robustness indicator

$$R = \frac{|\text{claimed effect}|}{\sqrt{\sum_k u_k^2}}$$

with only the terms $u_k$ that do not cancel for the kind of claim (Section D). R ≥ 3: robust; 1 ≤ R < 3: marginal
(name the measurement that would settle it); R < 1: not supported by RBS alone. Implemented in
`src/robustness.py` (`robustness(effect, terms)`, `minimum_effect(terms)`); results in `robustness.csv`:

| Case | Claim | u terms | R / minimum robust effect |
|---|---|---|---|
| A (standard spectra only) | total Fe, sample vs sample | statistics 1.7 %, cap 1.6 %, interface model 1.1 % (two spectra) | ≈ 7.7 % needed |
| A (standard spectra only) | total Fe, absolute | statistics 1.2 %, stopping 4 %, cap 0.2 %, model 0.3 % | ≈ 12.6 % needed |

## G. Limitations and reproduction

* Our forward model has no energy straggling; on measured spectra we fit an effective resolution, and a fitted
  roughness can absorb straggling (Section E.1). The straggling numbers are Bohr estimates (upper bounds).
* Roughness: uncorrelated Gamma thickness distribution of one layer at a time; no substrate roughness, no
  shadowing; not valid at grazing angles [M02]. Intermixing: one erfc profile per interface; the zones may take
  at most 95 % of a layer, jointly for a layer intermixed on both sides (`mix_cuts`). When that limit acts, the
  applied width is smaller than the input: `applied_mix` reports it and `fit_diagnostics` warns. Two fitted
  widths on both sides of one layer are bounded so that they cannot reach the joint limit together; these
  default bounds are computed from the starting areal densities, so if the fit lowers the shared layer the
  limit can still act (Cr 30 → 20 with both widths at 4.56: 3.8 is used on each side, with the warning). A width
  to be fitted next to a fixed intermixed interface that already uses up the shared layer stops the fit with
  an explanation instead of an optimiser error.
* Plural scattering, pile-up and non-Rutherford cross sections are not modelled in this part (they are
  covered elsewhere in the project).
* Screening and the oxygen / stopping choices act by temporarily changing shared state of `rbs_sim` under a
  lock. Member 2's calls are safe against each other; a call into `rbs_sim` from another thread that does not
  take the lock can see them while a Member 2 calculation runs (see the note in `rbs_inverse.py`). This
  matters only once another page calls `rbs_sim` in the same app.
* Synthetic studies show what an artifact *can* do under stated conditions; the numbers change with beam energy,
  geometry, counts and sample.
* Case A covers the standard (vacuum) spectra only; the in situ liquid-cell spectra of Fig. 4 were not analysed.

```bash
cd src
python check_inverse.py            # 36 earlier self-checks (unchanged behaviour)
python check_artifacts.py          # 29 checks of screening, roughness, intermixing (~2 min)
python artifact_study.py matrix    # Table A1, Fig. A1 data (~10 min)
python artifact_study.py ambiguity # Fig. A2, Table A2 (~15 min)
python artifact_study.py plot
python case_a_audit.py straggling && python case_a_audit.py variants   # ~1.5 h on 2 cores (roughness fits)
python case_a_audit.py relative && python case_a_audit.py rough_vs_straggling && python case_a_audit.py plot
python case_a_audit.py cap_residuals && python case_a_audit.py plot_cap   # Fig. A5 (~20 min)
python robustness.py               # robustness.csv
```

## References

[M02] M. Mayer, "Ion beam analysis of rough thin films," Nucl. Instrum. Methods Phys. Res. B **194**, 177 (2002),
https://doi.org/10.1016/S0168-583X(02)00689-4.
[M11] M. Mayer, W. Eckstein, H. Langhuth, F. Schiettekatte, U. von Toussaint, "Computer simulation of ion beam
analysis: possibilities and limitations," Nucl. Instrum. Methods Phys. Res. B **269**, 3006 (2011),
https://doi.org/10.1016/j.nimb.2011.04.066.
[LE79] J. L'Ecuyer, J. A. Davies, N. Matsunami, "How accurate are absolute Rutherford backscattering yields,"
Nucl. Instrum. Methods **160**, 337 (1979), https://doi.org/10.1016/0029-554X(79)90612-8.
[A80] H. H. Andersen, F. Besenbacher, P. Loftager, W. Möller, "Large-angle scattering of light ions in the weakly
screened Rutherford region," Phys. Rev. A **21**, 1891 (1980).
[P09] H. Paul, Nucl. Instrum. Methods Phys. Res. B **267**, 9 (2009).
[CJ14] J. L. Colaux, C. Jeynes, Anal. Methods **6**, 120 (2014), https://doi.org/10.1039/C3AY41398E.
[N22] M. Nichterwitz, K. Duschek, J. Zehner, S. Oswald, R. Heller, K. Leistner, "Stabilization of nanoscale iron
films by self-terminated electrodeposition in sulfate electrolyte," Electrochim. Acta **415**, 140170 (2022),
https://doi.org/10.1016/j.electacta.2022.140170; Corrigendum, Electrochim. Acta **436**, 141398 (2022),
https://doi.org/10.1016/j.electacta.2022.141398; data: RODARE (2022), https://doi.org/10.14278/rodare.1858, CC BY 4.0.
[C10] S. A. Chambers et al., Surf. Sci. Rep. **65**, 317 (2010), https://doi.org/10.1016/j.surfrep.2010.09.001.
