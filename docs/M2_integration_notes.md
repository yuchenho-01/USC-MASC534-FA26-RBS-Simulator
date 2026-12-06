# Member 2 (inverse analysis) — notes for integration

## Files added

| Path | What it is |
|---|---|
| `src/rbs_inverse.py` | Inverse analysis: width / area / full-spectrum fit (Objective 2), element identification and atomic ratios (Objective 3), estimability check (`estimability`, `usable`), per-element overlap check for area ratios (`overlap_check`), uncertainty helpers |
| `src/spectrum_io.py` | `load_spectrum()` detects the upload format and always returns keV: HZDR raw (calibrated from its header), SIMNRA 5.x `.nra` (Windows or Unix line endings, any sample name), `energy_keV, counts`, or `channel, counts` with a given calibration; refuses anything else (XML such as `.xnra` with its own message) |
| `src/real_data.py`, `src/validate_real_data.py` | Analysis of the 46 measured spectra (RODARE 1858), comparison with the authors' SIMNRA fits, oxide-cap sensitivity, resolution fixed at the header value, SIMNRA window comparison; the CSV records `success` (optimiser converged) and `usable` / `not_determined` (estimability) separately, counts in the window and fit warnings |
| `src/validate_thickness.py`, `src/validate_composition.py` | Simulated validation studies (method comparison, counting statistics, resolution, stopping power; identification, alloys, oxides) |
| `src/make_blind_tests.py`, `src/analyze_blind.py` | Five blind test spectra with hidden truth, and their blind analysis |
| `src/plot_results.py` | Figures in `docs/figures/fig_m2_*.png` |
| `src/data/{Fe,O,Ti,Ag,Pt,Cu,SiO2}_ASTAR.txt` | More NIST ASTAR tables, same format as `Au_ASTAR.txt` (checked against the NIST page) |
| `data/test_spectra/` | Blind test spectra (`blind_A`–`blind_E.csv`) and `answers.json` |
| `data/real_hzdr/` | The 46 standard-RBS spectra used for validation (CC BY 4.0, see the README there) |
| `app/pages/2_Thickness_and_Composition.py` | Streamlit page for Objectives 2 and 3; default input is the bundled measured spectra |
| `src/check_inverse.py` | 36 self-checks of the analysis; exit code 1 if any fails |
| `src/check_page.py` | Scripted run of the Streamlit page with `streamlit.testing` (no browser): 23 checks, 34 with `--full`; exit code 1 if any fails |
| `docs/M2_methods_results.md` | README section: Methods and Results for Objectives 2 and 3 |
| `requirements-m2.txt` | Extra dependencies (merge into the team `requirements.txt`) |

Nothing in Member 1's or Member 3's files was edited.

## Shared state: what importing `rbs_inverse` does to `rbs_sim`

* **Adds, never replaces:** Fe, Cr, Pt and N in `rbs_sim.ELEMENTS` (Fe, Cr, Pt also in `ATOM_DENSITY`; N has no
  stopping table, so `rbs_sim`'s Bethe estimate is used for it), with `setdefault`, so values
  added later in `rbs_sim.py` win; ASTAR tables of `src/data/` via `rbs_sim.load_astar_folder()`; a Cr table
  interpolated between Ti and Fe.
* **Does not change permanently:** the oxygen table and the stopping scale. Member 2's choice of solid- or
  gas-phase oxygen and the temporary ×1.04 stopping scaling of the systematic refits are kept **per thread**
  (each Streamlit session runs in its own thread) and written into `rbs_sim.STOPPING_TABLES` only for the
  duration of each of Member 2's calls into `rbs_sim` (`rbs_inverse.m2_stopping`), under
  `rbs_inverse.STOPPING_LOCK`; `rbs_sim`'s own tables are restored right after. So the M1 page keeps M1's gas-phase
  oxygen even after the M2 page has been opened, and two sessions cannot pick up each other's settings
  (tested in `check_inverse.py`, check 12). The results are bit-for-bit the same as before this change.
* **Remaining overlap:** another page that calls `rbs_sim` *while* an M2 call is running in another session
  could, in that moment, see M2's temporary tables. If that matters for the team app, wrap such calls in
  `with rbs_inverse.STOPPING_LOCK:` (re-entrant lock; costs nothing when nobody else holds it).

## For Member 1 (forward simulator)

1. **Charge state.** `simulate()` converts charge to ions with `Q / (2e)`, i.e. a He²⁺ beam. Most
   1.5–2 MeV RBS beams are He⁺ (one charge per ion), which gives twice as many ions for the same
   charge. Consider a `charge_state` argument. The inverse code avoids the issue by working with
   *ions × solid angle* directly (`Setup.psr`, helper `psr_from_charge(Q, Ω, charge_state=1)`).
2. **Screening.** With the same layers, our Au yield is 2.1 % above SIMNRA's, Fe and Cr 0.5 %. These
   match the electron-screening correction SIMNRA applies by default (≈ 1 − 0.049·Z₁Z₂^{4/3}/E[keV],
   L'Ecuyer form). Optional: multiply the cross section by this factor.
3. **Elements.** Please move Fe (26, 55.845, 286 eV), Cr (24, 51.996, 257 eV), Pt (78, 195.084, 790 eV) and
   N (7, 14.007, 82 eV) into `ELEMENTS`, with atomic densities 8.49e22, 8.33e22 and 6.62e22 cm⁻³ for the metals.
4. **Oxygen.** ASTAR's oxygen table is for O₂ gas. In oxides it overestimates the stopping (Bragg's
   rule gives SiO₂ stopping 3–14 % above ASTAR's own SiO₂ table for 0.6–1.7 MeV He). Member 2 uses a
   solid-phase oxygen table derived from ASTAR SiO₂ and Si inside its own calculations only (see above);
   `rbs_sim` itself is unchanged.
5. **Validation already done.** For a real Fe/Au/Cr/SiO₂/Si sample, `simulate()` + Gaussian
   resolution reproduces SIMNRA's element-by-element yields within 0.2–0.5 % (Au 2.1 %, see
   item 2). Feel free to quote this in the Physical Background section.

## For Member 3 (detector, statistics, app)

1. **Install.** `pip install -r requirements-m2.txt`. The page needs **Streamlit ≥ 1.51** (tested: 1.50 fails
   on `st.altair_chart(width=…)`, 1.51 and 1.68 work); with an older version the page shows a message
   instead of crashing. Please use the same floor in the team `requirements.txt`. Streamlit 1.51 itself needs
   **Python ≥ 3.10**; tested on 3.10 and 3.13, on Linux and with Windows-like encoding defaults (macOS and
   Windows both work; file paths and text encodings are handled explicitly).
2. **App.** `app/pages/2_Thickness_and_Composition.py` runs alone (`streamlit run ...`) and becomes a
   page of a multipage app automatically when the main script is in `app/`. It only needs `src/` on
   the path (done at the top of the file). Its session-state keys all start with `m2_` or `stack_`.
3. **Detector interface.** `rbs_inverse.py` imports `gaussian_broaden(E_keV, counts, fwhm_keV)` and
   `poisson_sample(expected, seed=None)` from `src/detector.py` if that module exists, and otherwise uses
   a minimal Gaussian + Poisson fallback. If you name your functions differently, add these two thin
   wrappers to `detector.py` and the inverse code will use your model automatically. The caption at the top
   of the M2 page then reads "detector model: detector.py (Member 3)".
4. **Background.** Real spectra need a flat background term (pile-up, electronic noise): the fit
   parameter `bkg` (counts per channel). It is typically 7–11 counts/channel in the HZDR data. This may be
   useful input for the detection-limit page.
5. **Is a number determined?** `rbs_inverse.estimability(fit)` returns, for each fitted parameter,
   `ok` / `weak` / `none` with a reason (from the Fisher information of the counts in the window), and
   `rbs_inverse.usable(fit)` is True when the optimiser converged *and* every areal density and fraction is
   determined. The detection-limit page may find this useful (a layer below the detection limit comes out as
   "not determined" or "poorly determined" instead of a number with a misleading error).
6. **Uncertainty convention.** Counting errors come from the Fisher information of the Poisson
   likelihood (checked against Monte Carlo); systematic terms are 1σ percentages (defaults: stopping
   power 4 %, charge × solid angle 3 %, film density 3 %).

## Before the team version is final (joint check)

* **Dose units.** Compare M1 and M2 runs by *ions × solid angle* (`Setup.psr`), not by charge: M1 converts
  charge with 2e per ion (He²⁺), the M2 page with 1e per ion (He⁺) unless the user selects 2. A factor of 2
  here changes every area result by a factor of 2.
* **Detector interface.** After M3's `detector.py` exists, the caption at the top of the M2 page must read
  "detector model: detector.py (Member 3)"; if it still says "built-in fallback", the function names differ.
  Then rerun `python src/check_inverse.py` (the expected values do not depend on the detector model as long
  as it is a Gaussian resolution with Poisson noise).
* **Full run from the repository root.** Install the requirements, then
  `cd src && python check_inverse.py && python check_page.py --full` (both must end with exit code 0), and
  click through the M2 page once in the team app: a bundled measured spectrum (fit, composition tab,
  gas/solid refit), an uploaded HZDR raw file or `.nra` file, and a synthetic film.
* **Page vs batch numbers.** The page runs the same fit as `src/real_data.py` plus a coarse start search,
  so unrounded values can differ in the last digits; at the displayed precision they agree (KL_83_1: Au
  61.97, total Fe 59.14, O/Si 2.02, FWHM 17.5 keV).
