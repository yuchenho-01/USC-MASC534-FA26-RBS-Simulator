# Rutherford backscattering simulator, inverse analysis, and detection limits

**USC MASC 534 · Fall 2026 · Team project**

| Member | GitHub | Contribution |
|---|---|---|
| Yu-Chen Ho | [`yuchenho-01`](https://github.com/yuchenho-01) | Forward RBS simulation, physical artifacts, and Case B |
| Yukai Jin | [`SHirakawa7865`](https://github.com/SHirakawa7865) | Inverse thickness and composition analysis, measured-spectrum validation, and Case A |
| Liting Yin | [`LitingYin0305`](https://github.com/LitingYin0305) | Streamlit integration, detector response and detection-limit analysis, and Case C |

**Walkthrough video.** [Walkthrough Video.mp4](Walkthrough%20Video.mp4)

## 1. Abstract

The RBS Simulator combines Rutherford backscattering spectrometry (RBS) spectrum prediction, film thickness and composition retrieval, and fixed-window detection-limit estimation in a Streamlit application. The forward calculation reproduces the expected surface energy of Au on Si and quantifies how oxygen stopping and electronic screening alter the inferred film properties. Inverse estimates from five blind spectra fall within twice their estimated uncertainty, while fits of 46 measured spectra give mean differences of +4.1% for Au and −3.5% for total Fe relative to the corresponding published analyses. For a simulated Au film on Si, the 95% detection limit is 1.206 × 10¹⁵ atoms/cm² at 0.10 µC and rises to 3.792 × 10¹⁵ atoms/cm² with 5 nm of overlapping Pt. Three literature cases examine an uncertain Fe oxide cap, the distinguishability of La diffusion and roughness, and the origin of an asymmetric Au peak on glass.

## 2. Introduction and physical model

### 2.1 Scattering, yield, and energy loss

RBS records the detected energy of ions scattered from a sample. A surface collision at laboratory angle $\theta$ gives a scattered energy $KE_0$, with incident energy $E_0$ and projectile and target masses $M_1$ and $M_2$ expressed in the same units.<sup>1</sup>

$$
K=\left[\frac{M_1\cos\theta+\sqrt{M_2^2-M_1^2\sin^2\theta}}{M_1+M_2}\right]^2 . \qquad\qquad (1)
$$

The solver computes the finite-mass Rutherford cross section and electronic energy loss along the incident and exit paths of each slab. For a sufficiently thin layer, areal density measured normal to the surface $N_X$ of element $X$ gives approximately the integrated yield in Eq. (2). Here $Q$ is collected charge in C, $z$ is the ionic charge state, $e$ is elementary charge, $\Omega$ is detector solid angle in sr, $\phi$ is incidence angle from the normal, and $\overline{\sigma}_X$ is the layer-averaged differential cross section in cm²/sr. The dose $D$ is expressed in ions × sr, and $N_X$ in atoms/cm².

$$
D=\frac{Q\Omega}{ze},\qquad A_X\simeq\frac{D\,N_X\,\overline{\sigma}_X}{\cos\phi}. \qquad\qquad (2)
$$

He²⁺ produces half the dose of He⁺ for the same collected charge and solid angle. The forward solver sums contributions evaluated at individual slab energies when the constant-cross-section approximation is inadequate. For compounds, Bragg additivity weights elemental stopping cross sections by atomic fraction. Helium stopping is taken from NIST ASTAR,<sup>2</sup> with measured ⁴He series from the IAEA compilation used for selected Detection limit targets.<sup>3</sup> The [target validation notes](docs/detection_film_validation.md) record coverage and units. The calculation uses single scattering and tabulated electronic stopping. Forward simulation exposes the optional L’Ecuyer screening factor.<sup>4</sup> The standard inverse and detection calculations use Rutherford scattering without that switch.

For the oxygen sensitivity study, the solid oxygen estimate is obtained from Si and SiO₂. Equation (3) reconciles the normalization used in the forward artifact script and the inverse solver. Stopping cross sections for the constituent atoms and the *atom-averaged* compound have units of eV·cm²/atom. The *formula-unit* quantity has units of eV·cm² per SiO₂ unit and numerically equals three times the atom-averaged value.

$$
\varepsilon_{\mathrm{O,solid}}=
\frac{\varepsilon_{\mathrm{SiO_2,formula}}-\varepsilon_{\mathrm{Si}}}{2}
=\frac{3\varepsilon_{\mathrm{SiO_2,atom}}-\varepsilon_{\mathrm{Si}}}{2}. \qquad\qquad (3)
$$

### 2.2 Detector response and counting statistics

The Gaussian response has one full width at half maximum (FWHM) across the spectrum. On a uniform grid with channel spacing ΔE in keV, the Gaussian standard deviation in channels is $\sigma_{\mathrm{bin}}$. For an ideal spectrum with expected counts $s_i$ in channel $i$, the broadened mean $s_i^{\mathrm{broad}}$ is

$$
\sigma_{\mathrm{bin}}=\frac{\mathrm{FWHM}}{2\sqrt{2\ln 2}\,\Delta E},\qquad
s_i^{\mathrm{broad}}=\sum_{j=-r}^{r}w_j s_{i-j},\qquad
w_j=\frac{\exp[-j^2/(2\sigma_{\mathrm{bin}}^2)]}{\sum_{m=-r}^{r}\exp[-m^2/(2\sigma_{\mathrm{bin}}^2)]}. \qquad\qquad (4)
$$

Here $j$ and $m$ are integer offsets, $w_j$ is dimensionless, and the kernel radius $r$ is $\lfloor5\sigma_{\mathrm{bin}}\rfloor+1$. The solver skips convolution below 0.3 channel and drops the part of the response outside its energy grid. A synthetic spectrum can be drawn by sampling each channel independently from a Poisson distribution. With a known additive background $b_i$ in counts per output channel, the channel mean is $\mu_i=s_i^{\mathrm{broad}}+b_i$. Its Poisson variance is numerically equal to its mean when expressed in counts.

### 2.3 Inverse analysis and equivalent thickness

Equation (1) identifies a candidate element from its surface edge. A buried-layer edge also depends on energy loss above the scattering site. The width method converts energy loss across the layer to areal density. In the thin-layer approximation the width is $N_X$ times the sum of the incident stopping term scaled by $K$ and the exit stopping term, with each term divided by the cosine of its angle from the normal. The area method rearranges Eq. (2). For separated signals from a thin binary layer, the corrected yields $A_X/\overline{\sigma}_X$ give the elemental ratio and cancel the common dose.

The full-spectrum fit varies the selected parameters of the layer model and minimizes the Poisson deviance over the fit window. For observed channel counts $y_i$ and predicted means $\mu_i$, the deviance is

$$
\mathcal{D}=2\sum_i\left[\mu_i-y_i+y_i\ln(y_i/\mu_i)\right]. \qquad\qquad (5)
$$

The log term has its limiting value zero at $y_i=0$. Local information from the fit is used for counting uncertainties and to flag poorly determined parameters. For thin films with unknown dose, the product of dose and coverage may be constrained while both parameters individually are uncertain. Systematic effects such as density, stopping, and dose require external constraints or sensitivity analysis. An estimate of physical or equivalent thickness uses the same conversion throughout this document.

$$
t_{\mathrm{nm}}=10^7\frac{N}{n},\qquad n=\frac{\rho N_{\mathrm A}}{\overline M}. \qquad\qquad (6)
$$

Here $N$ is in atoms/cm², $n$ in atoms/cm³, $\rho$ is mass density in g/cm³, $N_{\mathrm A}$ is the Avogadro constant, and $\overline M$ is mean molar mass in g/mol. The factor converts cm to nm.

### 2.4 Fixed-window detection

Let $W$ contain output channels whose centers lie within the specified window, including its endpoints. Let $N$ be the target film areal density in atoms/cm². The total count $X$ in one measurement is modeled as Poisson with mean $\lambda(N)$. The target-free blank has mean $B$.

$$
\lambda(N)=\sum_{i\in W}\mu_i(N),\qquad B=\lambda(0). \qquad\qquad (7)
$$

In Eq. (7), the target-free spectrum includes scattering from the blank stack. The additive term $b_i$ can be flat or linearly interpolated between the window endpoints. In the Pt overlap example the blank stack is Pt/Si and the sample is Au/Pt/Si, with zero additional background. The film can change the energy and yield of substrate contributions through stopping. The calculation therefore evaluates the full sample spectrum at each $N$.

Following Currie’s distinction between a decision threshold and a detection limit,<sup>5</sup> the automatic threshold $k_{\mathrm{auto}}$ is the smallest positive integer satisfying the false-positive cap $\alpha$. A measurement is called detected when $X\geq k$, where $k$ is the automatic or the applied manual threshold.

$$
k_{\mathrm{auto}}=\min\{k\geq 1:\Pr[X\geq k\mid X\sim\mathrm{Poisson}(B)]\leq\alpha\},\qquad
P_{\mathrm{det}}(N)=\Pr[X\geq k\mid X\sim\mathrm{Poisson}(\lambda(N))]. \qquad\qquad (8)
$$

The solver finds the mean that gives detection probability $1-\beta$, where $\beta$ is the target false-negative probability. It scans increasing $N$ on a logarithmic grid and refines the first sampled crossing by Brent’s method. A fixed window can lose signal as the film thickens. The reported limit $N_{\mathrm{DL}}$ therefore refers to the first crossing found by the scan, with a default search ceiling of 10¹⁷ atoms/cm².

## 3. Methods and operating instructions

### 3.1 Installation and page inputs

With Python 3.10 or newer, run from the repository root:

```bash
python -m pip install -r requirements.txt
python -m streamlit run app/streamlit_app.py
```

- **Forward simulation.** Choose the film element, thickness, Si substrate thickness, and beam and detector conditions. The page shows the model component spectra, integrated counts, and a spectrum download. Enable detector resolution or L’Ecuyer screening under **Measurement** when needed for the intended comparison.
- **Thickness and composition.** Select a measured, uploaded, blind, or synthetic spectrum. Choose the dose mode, energy calibration, fit window, layer stack, and free parameters. Run **Fit the spectrum** and read the layer estimates, uncertainties, parameter status, and residuals. The synthetic spectrum can be regenerated with **Resample** or reproduced using the seed under **Advanced settings**.
- **Detection limit.** Choose a target element and specify the beam, dose, and FWHM in **Measurement**. Choose window boundaries, flat or linear additive background, and $\alpha$ and $\beta$ under **Detection rule**. For Au, the Pt overlap option adds a modeled Pt layer to both stacks. The inverse spectrum routine convolves once on the 0.5 keV fine grid and rebins to 2 keV output channels before background is added. IAEA selections require the incident energy and contributing window energies, including the response margin, to lie within the relevant table coverage. Read the blank mean, actual false-positive probability, and areal-density and equivalent-thickness limits. Apply an acceptable manual threshold with **Update**. The false-positive display follows the edited threshold immediately, and the curve follows the applied threshold. The CSV contains sampled curve points. The readout reports the refined crossing.
- **Case Studies.** Case A selects saved measured spectra and cap-sensitivity results. Case B filters saved La–Sr valley counts. Case C filters saved model and density results.

Geometry can be shared. Check the actual charge state, collected charge, and solid angle on each page before comparing yields, since dose settings are page-specific. Added bulk density values use elemental mass and reference solid density data.<sup>6,7</sup> The published bare Si trace in the Detection limit **Physical model** tab illustrates how the Si plateau can raise blank counts in a window. The trace in that tab is adapted from Kalas *et al.*, Fig. 13(a), CC BY 4.0.<sup>8</sup> The calculation uses the selected simulated blank.

### 3.2 Reproduction and detailed records

```bash
python src/check.py
python src/check_inverse.py
python src/check_page.py
python src/check_artifacts.py
python src/demo_detection_limit.py --output-dir /tmp/rbs-objective4
python src/analyze_resolution_dose.py --output-dir /tmp/rbs-instrument-analysis
python src/analyze_case_c.py --output-dir /tmp/rbs-case-c
```

The [forward artifact scripts](src/artifact_oxygen_phase.py), [inverse validation scripts](src/validate_real_data.py), and [detection-limit demo](src/demo_detection_limit.py) provide additional inputs and reproduction details.

## 4. Results and validation

### 4.1 Forward validation and physical artifacts

For a 50 nm Au film on Si at 2 MeV and 170°, the calculated surface edge is 1845.0 keV from Eq. (1). The Au width is 66.17 keV, compared with 65.77 keV from the surface-stopping approximation. The integrated Au yield is 3.8415 × 10⁵ counts, compared with 3.7771 × 10⁵ from a surface-energy cross section. The increase is consistent with the larger cross section at lower energy within the film. Changing the slab thickness from 1 to 0.5 nm gives a total-count ratio of 1.00000 to the reported precision. Figure 1 shows the forward response to sample and beam inputs.

![Ideal forward RBS spectra for Au on Si](docs/rbs_demo.png)

**FIG. 1.** Calculated Au/Si spectra from the forward model. The four panels show the ideal Au and Si components for a 50 nm film at 2 MeV and 170°, and separate sweeps of film thickness, beam energy, and scattering angle. The spectra use ASTAR stopping where available.

- **Oxygen phase.** In 100 nm SiO₂ on Si at 2 MeV and 170°, substituting solid oxygen from Eq. (3) narrows the oxygen signal from 45.59 to 41.07 keV and raises the buried Si edge by 3.4 keV while leaving the oxygen area essentially constant. Interpreting the solid spectrum with the gas table biases the width-based thickness by −9.9%. At 1 MeV the estimated error is −13.6%, or −6.8% in a half-amplitude sensitivity test. The ASTAR-derived effect and the differences measured by Bauer *et al.* constrain the interpretation of these simulations.<sup>9</sup> The measured-spectrum inverse consequence is given in Sec. 4.2.
- **Electronic screening.** For 20 nm Au/Si at 170°, screened-to-Rutherford Au yield ratios are 0.9830 at 2 MeV, 0.9658 at 1 MeV, and 0.9313 at 0.5 MeV. Ignoring screening thus inflates the estimated Au coverage by approximately 1.7%, 3.5%, and 7.4%, respectively. At fixed beam and geometry, the correction changes the yield while the surface energy still follows Eq. (1).
- **Benchmarks and scope.** Published intercomparisons provide context for the stopping, screening, and scattering approximations.<sup>10</sup> The team’s numerical checks compare the forward calculation with analytical limits. In published Au/Si comparisons, plural scattering produces a low-energy background, particularly at 0.5 MeV and grazing exit angles.<sup>11</sup>

### 4.2 Inverse validation

**Synthetic spectra and blind retrieval.** Figure 2 connects counting precision and resolution to the thickness estimate for 20 nm Au/Si, and stopping-power errors to the estimate for 50 nm Au/Si. Across the five blind spectra, all 17 valid estimates were within twice their reported uncertainty of the hidden truth. The width method rejected one unresolved signal. Pt, Au, and Ir can be difficult to distinguish by edge energy alone in this geometry. These outcomes illustrate why convergence and identifiability are reported separately.

![Inverse uncertainty studies for Au films on Si](docs/figures/fig_m2_thickness_uncertainty.png)

**FIG. 2.** Synthetic inverse-retrieval checks for Au on Si. The panels show thickness precision versus Au counts for a 20 nm film, resolution-induced bias for the same thickness, and bias from stopping-power offsets for a 50 nm film. The uncertainty and thickness estimates are from Member 2’s simulations.

**Inverse performance limits.** For the 2 MeV ⁴He⁺ Au/Si benchmark at 170°, 15 keV FWHM, 10 µC, and 5 msr, the Au signal width equals the detector FWHM near 11 nm. The width method requires a signal wider than twice the FWHM. One FWHM corresponds to about 20 u near Au and 6 u near Ag. With approximately 3,000 Au counts, the relative counting scatter is 1.7% for the fit and 2.7% for the area method. At approximately 900,000 counts it is about 0.08%. The absolute areal-density uncertainty budget includes roughly 4% from stopping power or 3% from a charge-derived dose, and the conversion to thickness includes an additional 3% density term under the stated assumptions.

For separated signals in 25 nm Au–Ag films, the area ratio and full-spectrum fit recover the Au fraction with mean deviation below 0.0003 and scatter of 0.0003–0.0015. For synthetic 20–80 nm TiO₁.₉ on Si, where the oxygen signal overlaps the substrate, the full-spectrum fit recovers O/Ti within 2%.

**Measured spectra and composition.** The team fitted 46 standard vacuum RBS spectra from the HZDR Fe/Au/Cr/SiO₂/Si dataset and compared the results with the authors’ SIMNRA fits to the same counts.<sup>12,13</sup> Signed mean differences ± sample standard deviations were +4.1 ± 2.3% for Au, −3.5 ± 2.9% for total Fe, and −4.8 ± 4.1% for metallic Fe. A substrate-fitted dose about 3% below the authors’ settings explains part of the normalization difference. In the buried thermal oxide, the inverse O/Si ratio is 2.019 ± 0.035 with the solid-phase estimate and 1.802 ± 0.030 with the gas table. The median fit statistics are nearly equal, so the known stoichiometry provides the discriminating evidence. [Measured-spectrum results](docs/results/real_data_results.csv) and [artifact sensitivity results](docs/results/artifacts_matrix.csv) give the individual comparisons.

**Artifact checks.** In the synthetic inverse stress tests, a +4% stopping-power perturbation biases fitted Au on Si by +3.8%, with little warning in the residuals when dose is fitted from the substrate. For the same Au/Si test suite, roughness of relative width 0.3 produces a +5.3% bias and increased residuals. An imposed resolution of 18.4 keV analyzed at 16 keV produces +2.9% bias. These are retrieval tests under specified synthetic perturbations. Section 4.4 separately tests errors in the analysis dose using a fixed spectrum.

### 4.3 Worked example for Au on Si

**Analytical checks.** For an isolated 1,000-count peak at the center of a 2 keV grid, 15 keV FWHM gives $\sigma_{\mathrm{bin}}=3.185$ and $r=16$. Equation (4) gives $w_0=0.12526$ and $w_{\pm1}=0.11923$ per adjacent channel. Adding 2 counts per channel gives means of 127.26 at the center and 121.23 at either neighbor. A separate fine-grid code check recovers 15.0005 keV FWHM and 1,000 integrated counts. For a Poisson blank of mean 1 count, the upper tails for thresholds 3 and 4 are 0.08030 and 0.01899, yielding $k_{\mathrm{auto}}=4$ at $\alpha=0.05$.

**From the Au spectrum to the limit.** Use 2.000 MeV He⁺, 170° scattering, normal incidence, 5 msr, 0.10 µC, 15 keV FWHM, and a window of 1810–1880 keV. Set $\alpha=\beta=0.05$. At a trial coverage of 1.000 × 10¹⁵ atoms/cm², the calculated Au contribution spans about 1844.76–1844.98 keV, within one 0.5 keV fine channel before broadening. The modeled Au signal contributes 25.609 counts to the window after broadening and rebinning. The 36 output channels contribute 72 background counts for the flat setting, with negligible Si yield in this window. Equation (7) then gives 97.609 counts and Eq. (8) gives 87.07% detection probability at this trial coverage.

The automatic threshold is 87 counts, with 4.70% actual false-positive probability. The total mean needed for 95% detection is 102.889 counts. The solver brackets this mean between 1.000 and 1.334 × 10¹⁵ atoms/cm² and refines the limit to 1.2062 × 10¹⁵ atoms/cm² (Fig. 3). At an Au bulk atomic density of 5.90 × 10²² atoms/cm³, Eq. (6) gives 0.2044 nm. In 100,000 synthetic repetitions at the limit, 94.978% of the trials were detected.

<img src="docs/figures/objective4_power.png" alt="Modeled Au detection probability and the 95% crossing" width="550">

**FIG. 3.** Calculated Au detection probability for the 1810–1880 keV window on simulated Si at 2.000 MeV He⁺, 170° scattering, normal incidence, 5 msr, 0.10 µC, and 15 keV FWHM. The blank contains 2 additive counts per channel. The dashed horizontal line marks 95% detection probability and the vertical guide marks the corresponding areal density.

Table I shows how changing the threshold or blank alters the limit at the same beam, window, and error settings.

**TABLE I.** Streamlit Au detection limits at 0.10 µC for the settings of Fig. 3, varying the decision threshold and blank. The Pt row uses Pt/Si as the blank and Au/Pt/Si as the sample. Equivalent thickness uses the bulk Au density.

| Background and rule | Blank mean (counts) | Actual false positives (%) | Limit (10¹⁵ atoms/cm²) | Equivalent thickness (nm) |
|---|---:|---:|---:|---:|
| Flat, 2 counts/channel, automatic threshold 87 | 72.000 | 4.70 | 1.2062 | 0.2044 |
| Flat, 2 counts/channel, manual threshold 88 applied | 72.000 | 3.71 | 1.2487 | 0.2116 |
| Linear, 2 to 4 counts/channel, automatic | 108.000 | 4.88 | 1.4453 | 0.2450 |
| 5 nm Pt overlap, automatic threshold 876 | 827.760 | 4.95 | 3.7922 | 0.6427 |

### 4.4 Instrument settings and dose calibration

Figure 4 connects simulated peak shape with fixed-window detection. For a 20 nm Au film at 10 µC, increasing FWHM from 8 to 40 keV lowers the peak from approximately 23,073 to 12,968 counts per 2 keV channel while the integral remains near 304,204 counts. In the dilute-film calculation at 0.10 µC, 15–40 keV FWHM increases the limit from 1.206 to 1.249 × 10¹⁵ atoms/cm². The [full resolution scan](docs/results/instrument_resolution.csv) retains the thickness retrieval statistics from the Member 2 grid alongside the added detection limits.

![Au peak shapes and fixed-window limits across detector resolutions](docs/figures/instrument_resolution.png)

**FIG. 4.** Simulated resolution dependence of Au on Si. Left, the Au contribution of a 20 nm film at 10 µC for 8, 15, and 40 keV FWHM. Right, the areal density required for 95% detection at 0.10 µC in the 1810–1880 keV window, with 2 background counts per channel and a 5% false-positive cap.

In the [actual-dose scan](docs/results/instrument_actual_dose.csv), raising the collected charge from 0.10 to 10 µC decreases the simulated limit from 1.206 × 10¹⁵ to 1.206 × 10¹³ atoms/cm² at 15 keV FWHM. In the dilute regime the modeled film signal scales approximately with areal density times actual dose. With a fixed blank, the required excess counts stay fixed, giving the approximate inverse-dose dependence.

Figure 5 uses a single deterministic 20 nm spectrum generated at 10 µC with 15 keV FWHM. Using 9 µC in analysis predicts +11.11% thickness bias from inverse-dose scaling. The area method gives +11.03% and the fit that varies only Au areal density gives +2.39%, with reduced χ² = 29.3. The Si substrate and energy calibration are fixed in that fit. The fit residuals retain the spectrum-wide normalization error. The [calibration table](docs/results/instrument_dose_calibration.csv) gives results for all five assumed charges.

<img src="docs/figures/instrument_dose.png" alt="Thickness bias versus assumed charge on a fixed synthetic spectrum" width="550">

**FIG. 5.** Effect of assumed charge on thickness recovered from the same expected spectrum of 20 nm Au/Si generated at 10 µC and 15 keV FWHM. The curves compare inverse-dose scaling, integration of the Au signal over 1200–2050 keV, and a fit over 900–2050 keV that varies only Au areal density.

### 4.5 Case A and the Fe oxide cap

From the exposed surface the modeled stack has an optional Fe oxide cap, electrodeposited Fe, buried Au and Cr, SiO₂, and Si. The assumed cap is Fe₀.₄O₀.₆ with nominal areal density 40 × 10¹⁵ atoms/cm². At each cap multiplier, total Fe is the fitted metallic Fe plus 0.40 times the fixed cap areal density. Varying the cap by ±25% changes the inferred metallic Fe by 6–22%. Total Fe changes by at most 1.1% in seven of eight cases and by 2.5% in the remaining case. Figure 6 shows the cap comparisons. A broad Au tail can also be accommodated by roughness in this fit, while an estimate of energy straggling gives comparable broadening. A second measurement is needed to distinguish those contributions. In the reported robustness analysis, relative and absolute total-Fe differences of about 7.7% and 12.6%, respectively, meet the adopted three-uncertainty criterion for these standard spectra. The original paper used angle-resolved x-ray photoelectron spectroscopy (ARXPS) to constrain the oxide/metal partition.<sup>13</sup>

![Fe cap sensitivity and residuals for the Case A HZDR spectra](docs/figures/fig_m2_caseA_cap_residuals.png)

**FIG. 6.** Case A influence of a fixed Fe₀.₄O₀.₆ cap on the Fe estimate from the HZDR dataset (Ref. 12, CC BY 4.0). Left, the 11_links spectrum under cap multipliers 0.75, 1.00, and 1.25 with normalized residuals. Right, relative deviance and changes in metallic Fe for eight capped spectra. Fits and residuals are project calculations.

### 4.6 Case B and the La–Sr valley

Chambers *et al.* studied LaAlO₃/SrTiO₃ with RBS and complementary measurements.<sup>14</sup> The project simulated a 25-unit-cell film at 2 MeV, 60° incidence, 150° scattering, and 15 keV FWHM. The roughness scenario averages flat-film spectra over a Gaussian thickness spread. The diffusion scenario transfers a prescribed La fraction into an exponential substrate profile. In the modeled 1696–1760 keV valley the abrupt film gives 1 count. For thickness standard deviations of 1, 2, 3, 5, and 10 unit cells, roughness gives 1, 1, 2, 4, and 35 counts. The diffusion settings of 5% at 10 nm, 10% at 20 nm, and 20% at 20 nm give 509, 2101, and 4192 counts, respectively. Figure 7 compares the shapes and valley yields. This result applies to the tested scenarios, with interpolated La and Sr stopping and independent flat-film patches. A polyline roughness study establishes why repeated crossings at grazing angles can change the shape beyond this approximation.<sup>15</sup>

![La–Sr valley counts and spectra for roughness and diffusion scenarios](docs/artifact_caseB.png)

**FIG. 7.** Case B simulations of a LaAlO₃/SrTiO₃ interface for 2 MeV He, 60° incidence, 150° scattering, and 15 keV FWHM. Panels compare roughness-only and diffusion spectra and counts integrated over the shaded 1696–1760 keV La–Sr valley. These are project simulations using the experimental geometry of Ref. 14.

### 4.7 Case C and the published 5 s Au spectra

Open **Case Studies → Case C · Ultrathin Au**. The comparison uses peak-normalized markers digitized from Malinský *et al.*’s Fig. 4 for Au deposited for 5 s on glass and Si.<sup>16</sup> Figure 8 shows these markers and the simulated Au peaks on their respective centered axes. Three-point parabolic interpolation locates the peak and linear interpolation locates each half-height crossing. The asymmetry index is the low-side half-width minus the high-side half-width, divided by their sum. The glass FWHM is 9.99 channels with an index of 0.121. The Si FWHM is 6.30 channels with an index of 0.001. The publication’s Table 2 reports moment widths σ of 4.6 and 2.9 keV, respectively, a separate measure from the digitized FWHM.<sup>16</sup>

At the published 1.75 MeV ⁴He energy, normal incidence, and 170° scattering, the nominal 15 keV Gaussian gives nearly equal modeled widths for the uniform Au films. A hypothetical 24 keV response for the uniform film on glass yields a width ratio of 1.59 relative to the 15 keV Si model, close to the digitized ratio of 1.58, with a nearly symmetric peak. In the two-thickness example, 95% of the area carries half the mean Au coverage and 5% carries the remainder. This preserves the mean coverage and produces a low-energy tail at 15 keV, with an asymmetry index of 0.090 and a width ratio of 1.25. The **Uniform glass model detector FWHM** selector filters the saved metric rows over 10–24 keV. The comparison figure shows fixed scenarios.

![Peak-normalized published Au data and modeled detector and thickness scenarios](docs/figures/case_c_spectrum.png)

**FIG. 8.** Au peak shapes for the 5 s glass and Si specimens. Left, markers digitized from Fig. 4 of Malinský *et al.* (Ref. 16, CC BY 2.0), shown in relative channels. Right, project simulations on a relative keV axis, comparing uniform films at nominal and hypothetical resolution and a two-thickness scenario on glass. Each curve is centered on its own peak and normalized to unit peak height.

Evaluating the published growth model at 5 s using Eq. (2) and Table 1 of Ref. 16 gives mean coverages of 6.10 × 10¹⁵ atoms/cm² on glass and 1.01 × 10¹⁶ atoms/cm² on Si. Convert those coverages by the same relationship as Eq. (6), substituting the film coverage and assumed density. The **Assumed fraction of bulk Au density** control filters the equivalent thickness predictions in Table II. The coverages come from the growth curve. The normalized spectra supply relative peak shapes.

**TABLE II.** Area-averaged equivalent thickness for 5 s Au deposition estimated from the published growth model. The density baseline is 5.90 × 10²² atoms/cm³.

| Assumed density (% of bulk) | Au on glass (nm) | Au on Si (nm) |
|---|---:|---:|
| 100 | 1.03 | 1.71 |
| 80 | 1.29 | 2.13 |
| 60 | 1.72 | 2.84 |

## 5. Discussion

**Model and measurement limits.** Independent Poisson channels and a known target-free blank underpin the detection probability. Matched repeated blanks would establish background drift, dose dependence, and uncertainty in the blank estimate. One Gaussian FWHM is a practical detector approximation. Energy straggling, energy-dependent or asymmetric response, pile-up, and multiple scattering can distort spectra and cause fitted roughness or resolution to absorb other effects. Modeling a calibrated response and straggling and comparing with independent measurements would help resolve those ambiguities. High-dose detection limits assume fixed background and may correspond to sub-monolayer coverage when reported as a bulk-equivalent thickness.

**Complementary techniques.** ARXPS can constrain the oxide/metal split in Case A. Signals in a depth-profile valley can be checked with complementary depth or interface probes such as time-of-flight secondary ion mass spectrometry or cross-sectional electron microscopy, subject to their own spatial resolution and artifacts. Atomic force microscopy (AFM) probes local morphology and step height in Case C, whereas RBS measures beam-area-averaged coverage. The published AFM examples show bare, 30 s, and 150 s specimens, with roughness trends over deposition time.<sup>16</sup> The normalized 5 s traces lack absolute counts and a channel-to-energy calibration for an absolute fit. A matched 5 s AFM measurement would directly test the island interpretation. For a sufficiently continuous film, x-ray reflectivity can constrain thickness, density, and roughness, reducing the density uncertainty in Eq. (6).

## Acknowledgments

The team used Claude (Anthropic) and OpenAI Codex to assist with coding, debugging, numerical exploration, figure preparation, literature searches, and drafting and editing the documentation. The quantitative results are traceable to the repository scripts, saved outputs, and cited literature. The team is responsible for verifying the physical assumptions, equations, units, numerical results, and references.

## References

1. W. K. Chu, J. W. Mayer, and M. A. Nicolet, *Backscattering Spectrometry* (Academic Press, New York, 1978).
2. M. J. Berger, J. S. Coursey, M. A. Zucker, and J. Chang, *Stopping-Power and Range Tables for Electrons, Protons, and Helium Ions (ESTAR, PSTAR, ASTAR)*, NIST Standard Reference Database 124, [doi:10.18434/T4NC7P](https://doi.org/10.18434/T4NC7P).
3. International Atomic Energy Agency, [Stopping Power Database](https://www-nds.iaea.org/stopping/), version 2026-09.
4. J. L’Ecuyer, J. A. Davies, and N. Matsunami, Nucl. Instrum. Methods **160**, 337 (1979), [doi:10.1016/0029-554X(79)90612-8](https://doi.org/10.1016/0029-554X(79)90612-8).
5. L. A. Currie, Anal. Chem. **40**, 586 (1968), [doi:10.1021/ac60259a007](https://doi.org/10.1021/ac60259a007).
6. National Center for Biotechnology Information, PubChem, [Periodic Table of Elements and elemental densities](https://pubchem.ncbi.nlm.nih.gov/ptable/density/).
7. Commission on Isotopic Abundances and Atomic Weights, [Abridged Standard Atomic Weights](https://ciaaw.org/abridged-atomic-weights.htm).
8. B. Kalas, Z. Zolnai, G. Sáfrán, M. Serényi, E. Agocs, T. Lohner, A. Németh, N. Q. Khánh, M. Fried, and P. Petrik, Sci. Rep. **10**, 19266 (2020), [doi:10.1038/s41598-020-74881-5](https://doi.org/10.1038/s41598-020-74881-5).
9. P. Bauer, R. Golser, D. Semrad, P. Maier-Komor, F. Aumayr, and A. Arnau, Nucl. Instrum. Methods Phys. Res., Sect. B **136–138**, 103 (1998).
10. N. P. Barradas *et al.*, Nucl. Instrum. Methods Phys. Res., Sect. B **262**, 281 (2007), [doi:10.1016/j.nimb.2007.05.018](https://doi.org/10.1016/j.nimb.2007.05.018).
11. W. Eckstein and M. Mayer, Nucl. Instrum. Methods Phys. Res., Sect. B **153**, 337 (1999), [doi:10.1016/S0168-583X(98)01011-8](https://doi.org/10.1016/S0168-583X(98)01011-8).
12. M. Nichterwitz, K. Duschek, J. Zehner, S. Oswald, R. Heller, and K. Leistner, *Stabilization of nanoscale iron films by self-terminated electrodeposition in sulfate electrolyte* (dataset), RODARE (2022), [doi:10.14278/rodare.1858](https://doi.org/10.14278/rodare.1858).
13. M. Nichterwitz, K. Duschek, J. Zehner, S. Oswald, R. Heller, and K. Leistner, Electrochim. Acta **415**, 140170 (2022), [doi:10.1016/j.electacta.2022.140170](https://doi.org/10.1016/j.electacta.2022.140170).
14. S. A. Chambers *et al.*, Surf. Sci. Rep. **65**, 317 (2010), [doi:10.1016/j.surfrep.2010.09.001](https://doi.org/10.1016/j.surfrep.2010.09.001).
15. P. Malinsky, V. Hnatowicz, and A. Mackova, Nucl. Instrum. Methods Phys. Res., Sect. B **371**, 101 (2016), [doi:10.1016/j.nimb.2015.10.001](https://doi.org/10.1016/j.nimb.2015.10.001).
16. P. Malinský, P. Slepička, V. Hnatowicz, and V. Švorčík, Nanoscale Res. Lett. **7**, 241 (2012), [doi:10.1186/1556-276X-7-241](https://doi.org/10.1186/1556-276X-7-241).
