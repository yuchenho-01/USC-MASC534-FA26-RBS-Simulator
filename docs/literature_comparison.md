# Literature comparison table

*Each row gives the reference with its DOI where available. The last column says what the statement rests on:
full text, abstract, or bibliographic record.*

## 1. What the RBS literature itself says can go wrong (artifact references)

| Artifact / topic | Reference | What it shows (one line) | Used in our work | Source |
|---|---|---|---|---|
| Rough films and substrates | M. Mayer, *Ion beam analysis of rough thin films*, NIM B **194**, 177 (2002), doi:10.1016/S0168-583X(02)00689-4 | Rough film = distribution of thicknesses (Gamma distribution, mean d̄, σ); weighted sum of ~20 smooth spectra (~50 for σ ≥ d̄); high-energy edge starts to drop at σ/d̄ ≈ 0.6, the low-energy half-height is a robust thickness measure until then; plural scattering matters for high-Z films on rough substrates | our roughness model (`Setup.rough`), regression checks in `check_artifacts.py` | full text (author's PDF) |
| Roughness vs depth profile ambiguity | M. Mayer, W. Eckstein, H. Langhuth, F. Schiettekatte, U. von Toussaint, *Computer simulation of ion beam analysis: possibilities and limitations*, NIM B **269**, 3006 (2011), doi:10.1016/j.nimb.2011.04.066 | Rough samples generally give spectra that are ambiguous with depth profiles | motivation of the roughness vs intermixing test | abstract |
| Laterally inhomogeneous / 2D samples | M. Mayer, *Computer simulation of ion beam analysis of laterally inhomogeneous materials*, NIM B **371**, 90 (2016) | STRUCTNRA; ambiguities between spectra of 2D and 1D structures | discussion | abstract |
| Plural scattering | W. Eckstein, M. Mayer, NIM B **153**, 337 (1999), doi:10.1016/S0168-583X(98)01011-8 | TRIM.SP vs experiment for 0.5–1 MeV He on ~100 nm Au/Si: plural scattering gives the background below the Au peak | literature only | bibliographic record |
| Electron screening | J. L'Ecuyer, J. A. Davies, N. Matsunami, NIM **160**, 337 (1979), doi:10.1016/0029-554X(79)90612-8; H. H. Andersen, F. Besenbacher, P. Loftager, W. Möller, Phys. Rev. A **21**, 1891 (1980) | Screened cross sections below Rutherford by ~Z₂^{4/3}/E | optional `screening` switch in `rbs_sim` (L'Ecuyer); `screening()` in the inverse code (L'Ecuyer or Andersen) | formulas as given in the SIMNRA documentation |
| Common setting mistakes | M. Mayer, *An expert-assisted system for improving the quality of IBA simulations by SIMNRA*, J. Phys.: Conf. Ser. **2326**, 012007 (2022), doi:10.1088/1742-6596/2326/1/012007 | Checks a simulation's settings: unscreened Rutherford → warning; Bohr/Chu straggling → hint; plural scattering off for heavy targets → hint; pile-up/live-time metadata; the author notes that clumsy settings slip through even for experienced users | basis for a reporting checklist | full text |
| Improved simulation physics | M. Mayer, *Improved physics in SIMNRA 7*, NIM B **332**, 176 (2014) | Skewness of energy-spread distributions, structured cross sections, etc. | software comparison | bibliographic record |
| Solid–gas stopping difference | H. Paul, NIM B **267**, 9 (2009) | Stopping of a gas differs from that of the same atoms in a solid | O stopping (gas vs solid) | cited in `M2_methods_results.md` |
| Stopping-power uncertainty | M. V. Moro et al., NIM B (2021), doi:10.1016/j.nimb.2021.04.010 | Experimental He stopping in W with 2.2–5.5 % total uncertainty | 4 % stopping term in the budget | cited in `M2_methods_results.md` |
| Non-Rutherford cross sections | A. F. Gurbich, SigmaCalc (evaluated cross sections, distributed with SIMNRA; IBANDL at IAEA) | Evaluated cross sections for light elements where Rutherford fails | discussion only (our energies: Rutherford for O at 1.7 MeV He) | SIMNRA / SigmaCalc web pages |
| Accuracy and its budget | J. L. Colaux, C. Jeynes, Anal. Methods **6**, 120 (2014), doi:10.1039/C3AY41398E | 0.9 % combined uncertainty for an As implant; gain and scattering angle, usually regarded as trivial, dominate | dose / calibration terms | abstract |
| Pile-up test in practice | S. A. Chambers et al., Surf. Sci. Rep. **65**, 317 (2010), doi:10.1016/j.surfrep.2010.09.001 | Valley yield constant up to 15 nA, rises at 30 nA; counts remain after software correction | Case B; example of good practice | full text (arXiv) |

## 2. Where published results agree or disagree (four categories)

### 2.1 Technique-to-technique

| System | Techniques compared | Similarity / discrepancy | Explanation offered | Artifact that matters | Reference | Source |
|---|---|---|---|---|---|---|
| Sb implanted in Si (certified reference material IRMM/BAM) | RBS, INAA, ICP-IDMS | **Agree**: certified areal density 4.81×10¹⁶ cm⁻² ± 0.09×10¹⁶ (k = 2), mean of four data sets; RBS also used for homogeneity | all methods traceable with full uncertainty budgets | dose, stopping, gain (RBS side) | W. Pritzkow et al., Fresenius J. Anal. Chem. **371**, 867 (2001), doi:10.1007/s002160100987 | abstract |
| HfO₂ gate layers (0–6 nm) | SE, TEM, RBS, ARXPS, XRR, ERD | **Disagree** when the bulk density is assumed (wide spread of thicknesses); **agree** for thicker layers once the lower XRR density is used; XRR unreliable for the thinnest layers | most techniques need a density to give a thickness | density assumption (RBS gives at/cm², not nm) | H. Bender et al. (IMEC, CEA-LETI, …), *Physical characterization of thin HfO₂ layers by the combined analysis with complementary techniques*, ECS Meeting Abstracts (203rd ECS meeting, abstract 736, 2003) | abstract |
| Ultrathin sputtered Au on glass and Si | RBS (SIMNRA, areal density), AFM (scratch thickness, morphology) | RBS thickness in nm assumes bulk density; the authors note the film density "may differ significantly"; island interpretation from RBS width plus AFM | discontinuous films | density (thickness in nm) | P. Malinský et al., Nanoscale Res. Lett. **7**, 241 (2012), doi:10.1186/1556-276X-7-241 | full text |
| LaAlO₃/SrTiO₃ interface intermixing | STEM-EELS; SXRD; RBS (+ other methods) | **Agree** that cations intermix; **disagree** on how far: few unit cells (STEM-EELS, SXRD: La₁₋ₓSrₓTiO₃ region of ~3 u.c.) vs RBS fits needing La tails of hundreds of Å | different depth resolution and models | roughness / thickness non-uniformity vs diffusion (Case B) | N. Nakagawa, H. Y. Hwang, D. A. Muller, Nat. Mater. **5**, 204 (2006), doi:10.1038/nmat1569; P. R. Willmott et al., PRL **99**, 155502 (2007), doi:10.1103/PhysRevLett.99.155502; S. A. Chambers et al. (above); R. Yamamoto et al., PRL **107**, 036104 (2011) (SXRD: deeper intermixing at the n-type interface) | abstracts; Chambers et al.: full text |
| Electrodeposited Fe on Au (Case A) | EQCM (mass); in situ liquid-cell RBS; ARXPS; TEM, AFM | **Agree** for conventional deposition at −1.2 V (RBS and EQCM thickness nearly match while depositing); **disagree** for self-terminated films: RBS gives more Fe than EQCM and an 'overshoot' after switch-off (Fig. 4b) | Fe²⁺ near the electrode counted by RBS, He beam effects, surface charge-up or roughness (authors) | depth assignment (layer vs electrolyte); for the oxide/metal split, standard RBS cannot decide (our cap-residual check), so the paper uses ARXPS (smooth-layer assumption and air oxidation stated) | M. Nichterwitz et al., Electrochim. Acta **415**, 140170 (2022), doi:10.1016/j.electacta.2022.140170; corrigendum Electrochim. Acta **436**, 141398 (2022), doi:10.1016/j.electacta.2022.141398 (current-density model, Fig. S1; conclusions unaltered) | full text and corrigendum |

### 2.2 Software-to-software

| Reference | Why | Source |
|---|---|---|
| N. P. Barradas et al., *IAEA intercomparison of ion beam analysis software*, NIM B **262**, 281 (2007), doi:10.1016/j.nimb.2007.05.018; summary in NIM B **266**, 1338 (2008) | Seven codes (DEPTH, GISA, DataFurnace, RBX, RUMP, SIMNRA, MCERD) agree at the 0.1 % level for screening, resolution with straggling and pile-up | abstract |
| E. Rauhala et al., *Status of ion beam data analysis and simulation software*, NIM B **244**, 436 (2006) | Overview of the codes and their physics | bibliographic record |
| Our own forward model vs SIMNRA on the 46 HZDR projects | same layers: yields within 0.2–0.5 % except Au +2.1 % (screening) | our analysis (`M2_methods_results.md` C.1) |

### 2.3 Database-to-database

| Reference | Why | Source |
|---|---|---|
| ASTAR O₂ (gas) vs SiO₂ (compound) tables; H. Paul NIM B 267, 9 (2009) | Bragg + gas O overestimates SiO₂ stopping by 3–14 % (0.6–1.7 MeV He); O/Si 1.80 vs 2.02 on our data | our analysis |
| Moro et al. 2021 (W) | measured vs tabulated stopping | our analysis |
| Colaux & Jeynes 2014 | SRIM2003 He-in-Si stopping confirmed at 0.8 % | our analysis |
### 2.4 Laboratory-to-laboratory

| Reference | Why | Source |
|---|---|---|
| C. Jeynes, N. P. Barradas, E. Szilágyi, *Accurate determination of quantity of material in thin films by RBS*, Anal. Chem. **84**, 6061 (2012), doi:10.1021/ac300904c | Interlaboratory comparison on an implanted Si sample at about 1 % (as described by Colaux et al. 2015) | record; described in Colaux et al. 2015 |
| J. L. Colaux, C. Jeynes, K. C. Heasman, R. M. Gwilliam, *Certified ion implantation fluence by high accuracy RBS*, Analyst **140**, 3251 (2015), doi:10.1039/c4an02316a | RBS traceable to the Sb CRM, fluence verified at ~2 % | abstract |
| Pritzkow et al. 2001 (Sb CRM) | four data sets (RBS from several labs, INAA, ICP-IDMS) | our analysis |
## 3. Case A and Case B in one table

Case C (Malinský et al. 2012) is covered by Member 3.

| | Case A | Case B |
|---|---|---|
| Paper | Nichterwitz et al. 2022 (+ RODARE 1858 raw data) | Chambers et al. 2010 |
| RBS claim | in situ liquid-cell RBS follows deposition and stability (Fig. 4); oxide/metal ratio from ARXPS (Fig. 5); **our data: the standard-RBS spectra of the dataset, not shown in the main text** | valley counts = La diffusion into SrTiO₃ |
| Artifacts the authors addressed | Fig. 4: Fe²⁺ in the electrolyte, beam effects, charge-up/roughness discussed; ARXPS: smooth-layer assumption and air oxidation stated; SIMNRA includes screening and straggling | pile-up (current series), straggling (thickness series), plural scattering (1–3 MeV) |
| Artifacts not addressed | standard-RBS projects (dataset): cap fixed at 40×10¹⁵ at/cm² in every capped file, simulations under-predict the Au window by ~5 %; He⁺ (Sect. 2) vs He²⁺ (Sect. 3.2) | roughness / thickness non-uniformity; detector low-energy tail (check full text) |
| Our test | `case_a_audit.py` (variants, cap_residuals), `validate_real_data.py` | Member 1: `artifact_caseB.py` (valley counts, roughness vs La diffusion); Member 2: rough / intermixed models (`Setup.rough`, `Setup.mix`) |
| Robustness (R) | standard spectra: a sample-to-sample total-Fe difference needs ≳ 8 % for R = 3 (`robustness.csv`); not applicable to the in situ points of Fig. 4 | — |
| Constructive comment | in `M2_artifacts_results.md` § E | |
