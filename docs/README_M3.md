# Detector response, detection limits, and ultrathin Au in RBS (Member 3)

**USC MASC 534 · Fall 2026 · RBS Simulator · Member 3: Liting · Objective 4 and Case C**

## 1. Abstract

Detecting a dilute surface film by Rutherford backscattering spectrometry (RBS) requires enough scattered ions in an energy window to distinguish the film from a target-free blank. The integrated Streamlit tool applies a Gaussian detector response to simulated spectra and uses Poisson counting statistics to estimate the minimum detectable areal density for specified error probabilities. For simulated Au on Si at 0.10 µC with a 15 keV detector resolution and a known flat background, the 95% detection limit is 1.206 × 10¹⁵ atoms/cm². A 5 nm Pt layer contributes counts in the same window and raises the simulated limit to 3.792 × 10¹⁵ atoms/cm². A separate comparison of published 5 s Au spectra shows that the glass-supported film has a wider, more asymmetric peak than the Si-supported film. A larger Gaussian width reproduces the width ratio while a distribution of film thicknesses can produce the observed direction of asymmetry.

## 2. Introduction and physical model

The [forward model](README_M1.md#2-introduction-physical-background) supplies the elastic scattering yield and energy loss. The [inverse analysis](README_M2.md#2-introduction-physical-background) describes thickness and composition retrieval. Here the calculated spectrum supplies the channel means for a detection decision at a fixed energy window.

### 2.1 Detector response and counting statistics

The Gaussian response has one full width at half maximum (FWHM) across the spectrum. On a uniform grid with channel spacing ΔE in keV, the Gaussian standard deviation in channels is $\sigma_{\mathrm{bin}}$. For an ideal spectrum with expected counts $s_i$ in channel $i$, the broadened mean $s_i^{\mathrm{broad}}$ is

$$
\sigma_{\mathrm{bin}}=\frac{\mathrm{FWHM}}{2\sqrt{2\ln 2}\,\Delta E},\qquad
s_i^{\mathrm{broad}}=\sum_{j=-r}^{r}w_j s_{i-j},\qquad
w_j=\frac{\exp[-j^2/(2\sigma_{\mathrm{bin}}^2)]}{\sum_{m=-r}^{r}\exp[-m^2/(2\sigma_{\mathrm{bin}}^2)]}.
\tag{1}
$$

Here $j$ and $m$ are integer offsets, $w_j$ is dimensionless, and the kernel radius $r$ is $\lfloor5\sigma_{\mathrm{bin}}\rfloor+1$. The solver skips convolution below 0.3 channel and drops the part of the response outside its energy grid. A synthetic spectrum can be drawn by sampling each channel independently from a Poisson distribution. With a known additive background $b_i$ in counts per output channel, the channel mean is $\mu_i=s_i^{\mathrm{broad}}+b_i$. Its Poisson variance is numerically equal to its mean when expressed in counts.

### 2.2 Fixed-window decision

Let $W$ contain output channels whose centers lie within the specified window, including its endpoints. Let $N$ be the target film areal density in atoms/cm². The total count $X$ in one measurement is modeled as Poisson with mean $\lambda(N)$. The target-free blank has mean $B$.

$$
\lambda(N)=\sum_{i\in W}\mu_i(N),\qquad B=\lambda(0).
\tag{2}
$$

In Eq. (2), the target-free spectrum includes scattering from the blank stack. The additive term $b_i$ can be flat or linearly interpolated between the window endpoints. In the Pt overlap example the blank stack is Pt/Si and the sample is Au/Pt/Si, with zero additional background. The film can change the energy and yield of substrate contributions through stopping. The calculation therefore evaluates the full sample spectrum at each $N$.

Following Currie’s distinction between a decision threshold and a detection limit,<sup>1</sup> the automatic threshold $k_{\mathrm{auto}}$ is the smallest positive integer satisfying the false-positive cap $\alpha$. A measurement is called detected when $X\geq k$, where $k$ is the automatic or the applied manual threshold.

$$
k_{\mathrm{auto}}=\min\{k\geq 1:\Pr[X\geq k\mid X\sim\operatorname{Poisson}(B)]\leq\alpha\},\qquad
P_{\mathrm{det}}(N)=\Pr[X\geq k\mid X\sim\operatorname{Poisson}(\lambda(N))].
\tag{3}
$$

The solver finds the mean that gives power $1-\beta$, where $\beta$ is the target false-negative probability. It scans increasing $N$ on a logarithmic grid and refines the first sampled crossing by Brent’s method. A fixed window can lose signal as the film thickens. The reported limit $N_{\mathrm{DL}}$ therefore refers to the first crossing found by the scan, with a default search ceiling of 10¹⁷ atoms/cm². The bulk-density equivalent thickness is

$$
t_{\mathrm{eq}}=10^7\,\frac{N_{\mathrm{DL}}}{n_{\mathrm{bulk}}},
\tag{4}
$$

where $n_{\mathrm{bulk}}$ is the bulk atomic density in atoms/cm³, and $t_{\mathrm{eq}}$ is in nm.

## 3. Methods and operating instructions

### 3.1 Launch and inputs

From the repository root, install the dependencies and start the integrated app.

```bash
python -m pip install -r requirements-m2.txt
python -m streamlit run app/streamlit_app.py
```

Open **Detection limit → Calculation**. Set the incident energy, scattering and incidence angles, detector FWHM, collected charge, ion charge state, and solid angle under **Measurement**. Under **Detection rule**, select the target, energy-window endpoints, background model, and error probabilities $\alpha$ and $\beta$. The solver converts collected charge $Q$ in coulombs to incident ion number $Q/(ze)$, where $z$ is the charge state and $e$ is the elementary charge. The dose used for yield is this ion number times the detector solid angle in steradians. At equal collected charge and solid angle, He²⁺ gives half the dose of He⁺.

The calculation uses a pure surface film and a target-free stack. It broadens the 0.5 keV fine-grid spectrum once, rebins to 2 keV output channels, then adds the selected background. The L’Ecuyer option belongs to [Forward simulation](../app/pages/1_Forward.py). Electronic stopping data come from NIST ASTAR and, for selected Detection limit targets, measured ⁴He series from the IAEA compilation.<sup>2,3</sup> IAEA choices require beam energy and contributing window energies to fall within the table coverage, with a margin for the Gaussian response. Added bulk atomic densities use elemental mass and reference solid density data.<sup>4,5</sup> The [target validation notes](detection_film_validation.md) record the source selections, coverage, and excluded candidates.

### 3.2 Read and reproduce the outputs

The page reports the blank mean, integer threshold, actual false-positive probability, and areal-density limit with its bulk-density equivalent thickness. The curve marks the applied crossing at the chosen power. When a manual threshold meets the false-positive cap, click **Update** to apply it to the limit and curve. The threshold’s displayed false-positive probability changes immediately. **Reset to automatic threshold** restores the automatic value. The downloadable curve CSV contains sampled points. Use the limit readout for the refined crossing.

The **Physical model** tab uses Kalas *et al.*’s measured bare Si trace (plus markers, Fig. 13(a) of Ref. 6) to illustrate window selection.<sup>6</sup> The plotted Si plateau shows why a window overlapping the substrate can have a higher blank mean. The interactive examples below use simulated blanks.

Run the following commands from the repository root to regenerate the saved analyses in separate directories.

```bash
python src/demo_detection_limit.py --output-dir /tmp/rbs-objective4
python src/analyze_resolution_dose.py --output-dir /tmp/rbs-instrument-analysis
python src/analyze_case_c.py --output-dir /tmp/rbs-case-c
```

The first command checks the detector and decision rule and produces the [power curve](figures/objective4_power.png) and [sensitivity table](results/objective4_sensitivity.csv). The second regenerates the instrument figures and scans cited in Sec. 4.2. The third regenerates the Case C figure, [digitized markers](results/case_c_figure4_trace.csv), [shape metrics](results/case_c_shape_metrics.csv), and [density sweep](results/case_c_density.csv).

## 4. Results and validation

### 4.1 Worked example for Au on Si

**Analytical checks.** For an isolated 1,000-count peak at the center of a 2 keV grid, 15 keV FWHM gives $\sigma_{\mathrm{bin}}=3.185$ and $r=16$. Equation (1) gives $w_0=0.12526$ and $w_{\pm1}=0.11923$ per adjacent channel. Adding 2 counts per channel gives means of 127.26 at the center and 121.23 at either neighbor. A separate fine-grid code check recovers 15.0005 keV FWHM and 1,000 integrated counts. For a Poisson blank of mean 1 count, the upper tails for thresholds 3 and 4 are 0.08030 and 0.01899, yielding $k_{\mathrm{auto}}=4$ at $\alpha=0.05$.

**From the Au spectrum to the limit.** Use 2.000 MeV He⁺, 170° scattering, normal incidence, 5 msr, 0.10 µC, 15 keV FWHM, and a window of 1810–1880 keV. Set $\alpha=\beta=0.05$. At a trial coverage of 1.000 × 10¹⁵ atoms/cm², the calculated Au contribution spans about 1844.76–1844.98 keV, within one 0.5 keV fine channel before broadening. The modeled Au signal contributes 25.609 counts to the window after broadening and rebinning. The 36 output channels contribute 72 background counts for the flat setting, with negligible Si yield in this window. Equation (2) then gives 97.609 counts and Eq. (3) gives 87.07% detection probability at this trial coverage.

The automatic threshold is 87 counts, with 4.70% actual false-positive probability. The total mean needed for 95% detection is 102.889 counts. The solver brackets this mean between 1.000 and 1.334 × 10¹⁵ atoms/cm² and refines the limit to 1.2062 × 10¹⁵ atoms/cm² (Fig. 1). At an Au bulk atomic density of 5.90 × 10²² atoms/cm³, Eq. (4) gives 0.2044 nm. In 100,000 synthetic repetitions at the limit, 94.978% of the trials were detected.

![Modeled Au detection probability and the 95% crossing](figures/objective4_power.png)

**FIG. 1.** Calculated Au detection probability for the 1810–1880 keV window on simulated Si at 2.000 MeV He⁺, 170° scattering, normal incidence, 5 msr, 0.10 µC, and 15 keV FWHM. The blank contains 2 additive counts per channel. The dashed horizontal line marks 95% detection probability and the vertical guide marks the corresponding areal density.

Table I shows how changing the threshold or blank alters the limit at the same beam, window, and error settings.

**TABLE I.** Streamlit Au detection limits at 0.10 µC for the settings of Fig. 1, varying the decision threshold and blank. The Pt row uses Pt/Si as the blank and Au/Pt/Si as the sample. Equivalent thickness uses the bulk Au density.

| Background and rule | Blank mean (counts) | Actual false positives (%) | Limit (10¹⁵ atoms/cm²) | Equivalent thickness (nm) |
|---|---:|---:|---:|---:|
| Flat, 2 counts/channel, automatic threshold 87 | 72.000 | 4.70 | 1.2062 | 0.2044 |
| Flat, 2 counts/channel, manual threshold 88 applied | 72.000 | 3.71 | 1.2487 | 0.2116 |
| Linear, 2 to 4 counts/channel, automatic | 108.000 | 4.88 | 1.4453 | 0.2450 |
| 5 nm Pt overlap, automatic threshold 876 | 827.760 | 4.95 | 3.7922 | 0.6427 |

### 4.2 Instrument settings and dose calibration

Figure 2 connects simulated peak shape with fixed-window detection. For a 20 nm Au film at 10 µC, increasing FWHM from 8 to 40 keV lowers the peak from approximately 23,073 to 12,968 counts per 2 keV channel while the integral remains near 304,204 counts. In the dilute-film calculation at 0.10 µC, 15–40 keV FWHM increases the limit from 1.206 to 1.249 × 10¹⁵ atoms/cm². The [full resolution scan](results/instrument_resolution.csv) retains the thickness retrieval statistics from the Member 2 grid alongside the added detection limits.

![Au peak shapes and fixed-window limits across detector resolutions](figures/instrument_resolution.png)

**FIG. 2.** Simulated resolution dependence of Au on Si. Left, the Au contribution of a 20 nm film at 10 µC for 8, 15, and 40 keV FWHM. Right, the areal density required for 95% detection at 0.10 µC in the 1810–1880 keV window, with 2 background counts per channel and a 5% false-positive cap.

In the [actual-dose scan](results/instrument_actual_dose.csv), raising the collected charge from 0.10 to 10 µC decreases the simulated limit from 1.206 × 10¹⁵ to 1.206 × 10¹³ atoms/cm² at 15 keV FWHM. In the dilute regime the modeled film signal scales approximately with areal density times actual dose. With a fixed blank, the required excess counts stay fixed, giving the approximate inverse-dose dependence.

Figure 3 uses a single deterministic 20 nm spectrum generated at 10 µC with 15 keV FWHM. Using 9 µC in analysis predicts +11.11% thickness bias from inverse-dose scaling. The area method gives +11.03% and the fit that varies only Au areal density gives +2.39%, with reduced χ² = 29.3. The Si substrate and energy calibration are fixed in that fit. The fit residuals retain the spectrum-wide normalization error. The [calibration table](results/instrument_dose_calibration.csv) gives results for all five assumed charges.

![Thickness bias versus assumed charge on a fixed synthetic spectrum](figures/instrument_dose.png)

**FIG. 3.** Effect of assumed charge on thickness recovered from the same expected spectrum of 20 nm Au/Si generated at 10 µC and 15 keV FWHM. The curves compare inverse-dose scaling, integration of the Au signal over 1200–2050 keV, and a fit over 900–2050 keV that varies only Au areal density.

### 4.3 Case C and the published 5 s Au spectra

Open **Case Studies → Case C · Ultrathin Au**. The comparison uses peak-normalized markers digitized from Malinský *et al.*’s Fig. 4 for Au deposited for 5 s on glass and Si.<sup>7</sup> Figure 4 shows these markers and the simulated Au peaks on their respective centered axes. Three-point parabolic interpolation locates the peak and linear interpolation locates each half-height crossing. The asymmetry index is the low-side half-width minus the high-side half-width, divided by their sum. The glass FWHM is 9.99 channels with an index of 0.121. The Si FWHM is 6.30 channels with an index of 0.001. The publication’s Table 2 reports moment widths σ of 4.6 and 2.9 keV, respectively, a separate measure from the digitized FWHM.<sup>7</sup>

At the published 1.75 MeV ⁴He energy, normal incidence, and 170° scattering, the nominal 15 keV Gaussian gives nearly equal modeled widths for the uniform Au films. A hypothetical 24 keV response for the uniform film on glass yields a width ratio of 1.59 relative to the 15 keV Si model, close to the digitized ratio of 1.58, with a nearly symmetric peak. In the two-thickness example, 95% of the area carries half the mean Au coverage and 5% carries the remainder. This preserves the mean coverage and produces a low-energy tail at 15 keV, with an asymmetry index of 0.090 and a width ratio of 1.25. The **Uniform glass model detector FWHM** selector filters the saved metric rows over 10–24 keV. The comparison figure shows fixed scenarios.

![Peak-normalized published Au data and modeled detector and thickness scenarios](figures/case_c_spectrum.png)

**FIG. 4.** Au peak shapes for the 5 s glass and Si specimens. Left, markers digitized from Fig. 4 of Malinský *et al.* (Ref. 7, CC BY 2.0), shown in relative channels. Right, project simulations on a relative keV axis, comparing uniform films at nominal and hypothetical resolution and a two-thickness scenario on glass. Each curve is centered on its own peak and normalized to unit peak height.

Evaluating the published growth model at 5 s using Eq. (2) and Table 1 of Ref. 7 gives mean coverages of 6.10 × 10¹⁵ atoms/cm² on glass and 1.01 × 10¹⁶ atoms/cm² on Si. Convert those coverages by the same relationship as Eq. (4), substituting the film coverage and assumed density. The **Assumed fraction of bulk Au density** control filters the equivalent thickness predictions in Table II. The coverages come from the growth curve. The normalized spectra supply relative peak shapes.

**TABLE II.** Area-averaged equivalent thickness for 5 s Au deposition estimated from the published growth model. The density baseline is 5.90 × 10²² atoms/cm³.

| Assumed density (% of bulk) | Au on glass (nm) | Au on Si (nm) |
|---|---:|---:|
| 100 | 1.03 | 1.71 |
| 80 | 1.29 | 2.13 |
| 60 | 1.72 | 2.84 |

## 5. Discussion

**Detection and measurement uncertainty.** The Poisson decision assumes a preselected window, independent channels, and a known blank mean. Using repeated matched blanks would allow drift, dose dependence, and uncertainty in the estimated blank to enter the decision. One Gaussian FWHM omits energy-dependent response and non-Gaussian tails. Dead time and pile-up can also change the measured distribution. The high-dose result projects sensitivity under a fixed background and can imply a coverage below one monolayer when expressed as bulk-equivalent thickness. For a different target or beam setting, verify stopping-table coverage and validate the target window against substrate and overlapped features.

**Morphology and complementary techniques.** The Case C comparison supports variable thickness as a possible explanation for the low-energy asymmetry. The digitized peaks have limited sampling and lack the raw counts and channel-to-keV calibration needed for an absolute fit. A measured detector response would help distinguish instrumental and morphological broadening. Atomic force microscopy (AFM) probes local morphology and can measure step heights with a scratch. RBS averages elemental coverage over the beam footprint. The AFM images in Figs. 2 and 5 of Ref. 7 show bare substrates and 30 s and 150 s examples, and Fig. 6 summarizes roughness versus deposition time. A matched 5 s AFM map would directly test the proposed distribution of island heights. For a sufficiently continuous film, X-ray reflectivity can provide complementary average thickness, density, and roughness under a suitable layer model.

## References

1. L. A. Currie, Anal. Chem. **40**, 586 (1968), [doi:10.1021/ac60259a007](https://doi.org/10.1021/ac60259a007).
2. National Institute of Standards and Technology, [ASTAR stopping-power and range tables for helium ions](https://physics.nist.gov/PhysRefData/Star/Text/ASTAR-t.html), Standard Reference Database 124.
3. International Atomic Energy Agency, [Stopping Power Database](https://www-nds.iaea.org/stopping/), September 2026 data release.
4. National Center for Biotechnology Information, PubChem, [Periodic Table of Elements and elemental densities](https://pubchem.ncbi.nlm.nih.gov/ptable/density/).
5. Commission on Isotopic Abundances and Atomic Weights, [Abridged Standard Atomic Weights](https://ciaaw.org/abridged-atomic-weights.htm).
6. B. Kalas, Z. Zolnai, G. Sáfrán, M. Serényi, E. Agocs, T. Lohner, A. Németh, N. Q. Khánh, M. Fried, and P. Petrik, Sci. Rep. **10**, 19266 (2020), [doi:10.1038/s41598-020-74881-5](https://doi.org/10.1038/s41598-020-74881-5).
7. P. Malinský, P. Slepička, V. Hnatowicz, and V. Švorčík, Nanoscale Res. Lett. **7**, 241 (2012), [doi:10.1186/1556-276X-7-241](https://doi.org/10.1186/1556-276X-7-241).
