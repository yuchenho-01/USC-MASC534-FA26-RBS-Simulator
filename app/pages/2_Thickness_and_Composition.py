"""
Streamlit page -- Thickness and composition from a measured RBS spectrum
(MASC 534, Member 2: Objectives 2 and 3).

Default input: the 46 measured HZDR spectra bundled in data/real_hzdr (RODARE 1858, CC BY 4.0).
Uploads (HZDR raw files, SIMNRA 5.x .nra, energy/counts or channel/counts columns), the synthetic blind tests
and a synthetic-spectrum generator are also available.

Every fit result is tied to the inputs it was made with (spectrum, measurement conditions, layer table,
window, free parameters, oxygen stopping, systematic settings); when any of them changes, the old numbers
are hidden until the spectrum is fitted again. Convergence of the optimiser and whether each quantity can
be determined from the counts are reported separately; quantities that cannot be determined are not shown.

Runs on its own:   streamlit run app/pages/2_Thickness_and_Composition.py
or as a page of the team app (Member 3 integrates it; files in app/pages/ become pages).
"""
import os
import sys
from secrets import randbelow

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
import rbs_inverse as I                     # noqa: E402
import rbs_sim as R                         # noqa: E402
import real_data as RD                      # noqa: E402
import spectrum_io as SIO                   # noqa: E402
from validate_real_data import find_pairs   # noqa: E402

REAL_DIR = os.path.join(ROOT, "data", "real_hzdr")
TEST_DIR = os.path.join(ROOT, "data", "test_spectra")
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
# bulk mass densities (g/cm^3) used to turn areal density into nm; editable in the layer table
RHO = {"Au": 19.32, "Ag": 10.49, "Pt": 21.45, "Cu": 8.96, "Fe": 7.87, "Ti": 4.51, "Cr": 7.19, "Si": 2.33,
       "Si1O2": 2.20, "Ti1O2": 3.90, "Fe2O3": 5.24}

if tuple(int(v) for v in st.__version__.split(".")[:2]) < (1, 51):
    st.error(f"This page needs Streamlit 1.51 or newer (installed: {st.__version__}). "
             "Run: pip install -r requirements-m2.txt")
    st.stop()

integrated = st.session_state.get("rbs.integrated", False)
if integrated:
    from rbs_controls import areal_density, control, dose, geometry, scaled_areal_density
else:
    st.set_page_config(page_title="RBS: thickness & composition", layout="wide")
st.title("Thickness and composition from an RBS spectrum")
_detector = ("Objective 4 detector module" if I.DETECTOR_SOURCE.startswith("detector.py")
             else I.DETECTOR_SOURCE)
st.caption("Objectives 2 and 3 · inverse analysis built on the Objective 1 forward simulator · "
           f"detector model: {_detector} · stopping powers: NIST ASTAR")


# ============================================================ helpers
def formula_key(comp):
    """{'Si': 1/3, 'O': 2/3} -> 'Si1O2' (smallest integer ratio up to 10), used for density look-up."""
    fr = np.array(list(comp.values()))
    for n in range(1, 11):
        v = fr / fr.min() * n
        if np.allclose(v, np.round(v), atol=0.03):
            return "".join(f"{el}{int(round(x))}" for el, x in zip(comp, v))
    return ""


def density_for(comp):
    """(density g/cm^3, source) for a composition: bulk value of a pure element or listed compound, the
    nearest listed compound within 0.05 in atomic fraction, or for a mixture of metals an estimate from
    the average atomic volume (Vegard-like). (None, 'unknown') otherwise."""
    if len(comp) == 1:
        el = next(iter(comp))
        return (RHO[el], "bulk value") if el in RHO else (None, "unknown")
    key = formula_key(comp)
    if key in RHO:
        return RHO[key], f"bulk {key}"
    for k, rho in RHO.items():
        try:
            ref_c = I.parse_composition(k)
        except ValueError:
            continue
        if set(ref_c) == set(comp) and max(abs(ref_c[e] - comp[e]) for e in comp) < 0.05:
            return rho, f"nearest listed compound ({k})"
    if all(el in RHO for el in comp):
        n_el = {el: I.atomic_density({el: 1.0}, RHO[el]) for el in comp}
        n = 1.0 / sum(f / n_el[el] for el, f in comp.items())
        return round(n * sum(f * I.mass(el) for el, f in comp.items()) / 6.02214076e23, 2), "estimate from atomic volumes"
    return None, "unknown: enter a density"


def default_rho(comp):
    return density_for(comp)[0]


def stack_table(rows):
    return pd.DataFrame(rows, columns=["layer", "composition", "Nt start (1e15 at/cm2)", "fit Nt",
                                       "fit fraction of", "density (g/cm3)"])


def reference_stack(ref_layers):
    """Layer order from the authors' SIMNRA file, generic starting values (real_data.build_start_sample)."""
    sample, free, idx = RD.build_start_sample(ref_layers)
    names = {v: k for k, v in idx.items()}
    rows = []
    for i, (comp, Nt) in enumerate(sample):
        text = "".join(f"{el}{round(f, 3):g}" if len(comp) > 1 else el for el, f in comp.items())
        fit_frac = next((n.split(":")[2] for n in free if n.startswith(f"x:{i}:")), "")
        name = names.get(i, f"layer {i + 1}")
        rho = {"SiO2": RHO["Si1O2"], "FeOx": RHO["Fe2O3"]}.get(name) or default_rho(comp)
        rows.append([name, text, float(Nt), f"Nt:{i}" in free, fit_frac, float(rho) if rho else None])
    return rows


def film_stack(el, Nt, light=None):
    """Single film on Si; with a light element (e.g. O) found among the edges: a two-element film whose
    composition is fitted."""
    if light:
        return [["film", f"{el}0.4{light}0.6", float(Nt), True, light, None],
                ["substrate", "Si", 12000.0, False, "", RHO["Si"]]]
    return [["film", el, float(Nt), True, "", None], ["substrate", "Si", 12000.0, False, "", RHO["Si"]]]


HZDR_PRESET = [["FeOx", "Fe0.4O0.6", 40.0, False, "", RHO["Fe2O3"]], ["Fe", "Fe", 40.0, True, "", RHO["Fe"]],
               ["Au", "Au", 80.0, True, "", RHO["Au"]], ["Cr", "Cr", 20.0, True, "", RHO["Cr"]],
               ["SiO2", "Si0.4O0.6", 600.0, True, "O", RHO["Si1O2"]], ["Si", "Si", 8000.0, False, "", RHO["Si"]]]


Y_AXIS_PX = 56          # same y-axis width in the spectrum and residual charts, so their energy axes line up


def spectrum_chart(E, y, lines=None, edges=(), title="", log=False, x_domain=None):
    """Interactive spectrum: measured points, model lines, edge markers; hover shows the values."""
    df = pd.DataFrame({"E": E, "counts": np.maximum(y, 0.5 if log else 0), "series": "measured"})
    frames = [df] + [pd.DataFrame({"E": E, "counts": np.maximum(v, 0.5 if log else 0), "series": n})
                     for n, v in (lines or {}).items()]
    data = pd.concat(frames)
    names = ["measured"] + list(lines or {})
    scale = alt.Scale(domain=names, range=["#8c8c8c"] + COLORS[:len(names) - 1])
    ysc = alt.Scale(type="log") if log else alt.Scale()
    xsc = alt.Scale(domain=list(x_domain), nice=False) if x_domain else alt.Scale()
    base = alt.Chart(data).encode(x=alt.X("E:Q", title="Energy (keV)", scale=xsc),
                                  y=alt.Y("counts:Q", title="Counts per channel", scale=ysc,
                                          axis=alt.Axis(minExtent=Y_AXIS_PX, maxExtent=Y_AXIS_PX)),
                                  color=alt.Color("series:N", scale=scale, title=None,
                                                  legend=alt.Legend(orient="top", direction="horizontal")))
    pts = base.transform_filter(alt.datum.series == "measured").mark_circle(size=12, opacity=0.7)
    lns = base.transform_filter(alt.datum.series != "measured").mark_line(strokeWidth=2)
    hover = alt.selection_point(fields=["E"], nearest=True, on="pointerover", empty=False)
    rule = (alt.Chart(df).mark_rule(color="#666666")
            .encode(x="E:Q", opacity=alt.condition(hover, alt.value(0.6), alt.value(0)),
                    tooltip=[alt.Tooltip("E:Q", format=".1f", title="E (keV)"), alt.Tooltip("counts:Q", format=".0f")])
            .add_params(hover))
    layers = [pts, lns, rule]
    if edges:
        ed = pd.DataFrame({"E": [e[0] for e in edges], "label": [e[1] for e in edges]})
        layers.append(alt.Chart(ed).mark_rule(strokeDash=[4, 3], color="#191919").encode(x="E:Q"))
        layers.append(alt.Chart(ed).mark_text(align="left", dx=4, dy=-6, color="#191919")
                      .encode(x="E:Q", y=alt.value(12), text="label:N"))
    return alt.layer(*layers).properties(height=340, title=title).interactive(bind_y=False)


def residual_chart(E, r, x_domain=None):
    """Normalised residuals on the same (calibrated) energy axis as the spectrum chart."""
    df = pd.DataFrame({"E": E, "r": r})
    xsc = alt.Scale(domain=list(x_domain), nice=False) if x_domain else alt.Scale()
    zero = alt.Chart(pd.DataFrame({"r": [0.0]})).mark_rule(color="#bbbbbb").encode(y="r:Q")
    line = (alt.Chart(df).mark_line(color="#666666", strokeWidth=1)
            .encode(x=alt.X("E:Q", title="Energy after fitted calibration (keV)", scale=xsc),
                    y=alt.Y("r:Q", title="(data − fit)/√fit", axis=alt.Axis(minExtent=Y_AXIS_PX, maxExtent=Y_AXIS_PX)),
                    tooltip=[alt.Tooltip("E:Q", format=".1f", title="E (keV)"), alt.Tooltip("r:Q", format=".2f")]))
    return alt.layer(zero, line).properties(height=120)


def substrate_edge(E_keV, counts, edges, fwhm_keV):
    """Index (in `edges`, highest energy first) of the edge that looks like the substrate, or None: the lowest
    front edge whose counts fall to less than half above it (a plain step, not a signal sitting on another
    one), whose signal continues at least 200 keV towards low energy, and that has other signals above it.
    A substrate lies under the layers that give those signals, so their energy loss lowers its edge and the
    surface formula makes it look too light."""
    E, y = np.asarray(E_keV, float), np.asarray(counts, float)
    for k in range(len(edges) - 1, 0, -1):                  # lowest edge first; edge 0 has nothing above it
        e = edges[k]
        if e["above"] > 0.5 * e["below"]:
            continue
        low = (E >= e["E_edge"] - 200.0) & (E <= e["E_edge"] - 4.0 * fwhm_keV)
        if low.sum() >= 5 and np.median(y[low]) >= 0.5 * e["below"]:
            return k
    return None


def dash_table(df, digits=2):
    """st.dataframe in which a missing number reads '—' (Streamlit itself prints 'None'): numeric columns are
    shown as right-aligned text with a fixed number of decimals."""
    df, cfg = df.copy(), {}
    for c in df.columns:
        vals = [x for x in df[c] if x is not None and not (isinstance(x, float) and np.isnan(x))]
        if vals and all(isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, bool) for x in vals):
            df[c] = ["—" if (x is None or (isinstance(x, float) and np.isnan(x))) else f"{x:.{digits}f}" for x in df[c]]
            cfg[c] = st.column_config.TextColumn(c, alignment="right")
    st.dataframe(df, hide_index=True, width="stretch", column_config=cfg)


FIG_DIR = os.path.join(ROOT, "docs", "figures")


def physical_model():
    """Tab 5: the physics behind tabs 1-3, laid out like the Physical model tabs of the forward and
    detection-limit pages."""
    st.subheader("Physical model")
    st.write(
        "The inverse analysis runs the counting formula of the forward model (Objective 1) backwards. The "
        "counts in an element's signal grow with the number of ions, the detector solid angle, the scattering "
        "cross section and the areal density, so dividing by the first three gives the areal density. The "
        "full-spectrum fit then adjusts all layers at once until the predicted counts match the measured counts "
        "channel by channel. RBS counts atoms per unit area: a thickness in nm needs an assumed density."
    )

    st.subheader("Core formulas")
    st.markdown("**Thickness · area method**")
    st.latex(r"A_X=\frac{Q\Omega\,\langle\sigma_X\rangle\,(Nt)_X}{\cos\alpha}"
             r"\quad\Longrightarrow\quad"
             r"(Nt)_X=\frac{A_X\cos\alpha}{Q\Omega\,\langle\sigma_X\rangle}")
    st.write(
        r"$A_X$ is the number of counts in the signal of element $X$, $Q\Omega$ the number of incident ions "
        r"times the detector solid angle (ions × sr), $\langle\sigma_X\rangle$ the Rutherford cross section in "
        r"cm²/sr averaged over the ion energies inside the film, and $\alpha$ the angle of incidence from the "
        r"surface normal. $(Nt)_X$ is the areal density of $X$ in atoms/cm² (the $N$ of the forward page); "
        r"the tables give it in 10¹⁵ atoms/cm²."
    )

    st.markdown("**Composition · thin film**")
    st.latex(r"\frac{N_A}{N_B}=\frac{A_A/\sigma_A}{A_B/\sigma_B}")
    st.write(
        "Dose and stopping power cancel in the ratio; the two signals must not overlap. The page uses it only "
        "for two separated signals in the top layer (tab ③); otherwise the full fit gives the composition."
    )

    st.markdown("**Full-spectrum fit**")
    st.latex(r"D=2\sum_i\left[y_i\ln\frac{y_i}{\mu_i}-(y_i-\mu_i)\right]\;\longrightarrow\;\min,"
             r"\qquad \mu_i=S_i(\mathbf{p})+b")
    st.write(
        r"$y_i$ is the number of counts measured in channel $i$ of the fit window, $S_i$ the forward model "
        r"with the detector resolution and $b$ an optional flat background; $D$ is the Poisson deviance. The "
        r"parameters $\mathbf{p}$ are the areal densities of the layers, the compositions of two-element "
        r"layers, the dose, the energy calibration (offset and gain) and the FWHM."
    )
    st.latex(r"F_{ab}=\sum_i\frac{1}{\mu_i}\,\frac{\partial\mu_i}{\partial p_a}\,\frac{\partial\mu_i}{\partial p_b},"
             r"\qquad \sigma_a=\sqrt{\left(F^{-1}\right)_{aa}},"
             r"\qquad \chi^2_{\mathrm{red}}=\frac{1}{n-k}\sum_i\frac{(y_i-\mu_i)^2}{\mu_i}")
    st.write(
        r"$F$ is the Fisher information of the Poisson counts. It gives the counting errors $\sigma_a$ and "
        r"shows whether the counts in the window determine each parameter (*parameters determined* in tab ②). "
        r"$\chi^2_{\mathrm{red}}$ uses the $n$ channels of the window and the $k$ fitted parameters."
    )

    st.markdown("**Areal density → thickness**")
    st.latex(r"t_{\mathrm{nm}}=10^{7}\,\frac{Nt}{n},\qquad n=\frac{\rho\,N_{\mathrm{A}}}{\bar M}")
    st.write(
        r"$n$ is the atomic density in atoms/cm³, from the mass density $\rho$ in g/cm³ (density column of "
        r"the layer table) and the mean atomic mass $\bar M$ in g/mol; $N_{\mathrm{A}}$ is the Avogadro "
        r"constant. RBS does not measure $\rho$, so every thickness in nm carries this assumption (3 % by "
        r"default)."
    )

    st.subheader("Assumptions")
    st.markdown(
        "- Flat, laterally uniform layers and single scattering; Rutherford cross section without the "
        "electron-screening correction.\n"
        "- Stopping powers from NIST ASTAR with Bragg additivity; oxygen in solids from the SiO₂ table unless "
        "gas-phase stopping is chosen (tab ③ compares both).\n"
        "- Gaussian detector resolution, Poisson counting noise and an optional flat background; no pile-up, "
        "low-energy tail or roughness.\n"
        "- Systematic errors: stopping power (default 4 %) and dose (default 3 %), by refitting with changed inputs.\n"
        "- The full list, the fit checks and the accepted file formats are in tab ④."
    )


def measured_data_figures():
    """Tab 6: the two figures on measured spectra (Fig. A5 from src/case_a_audit.py, the 46-spectra comparison
    from src/plot_results.py); the numbers are those in docs/M2_artifacts_results.md (section E) and
    docs/M2_methods_results.md."""
    st.subheader("Case A: the Fe-oxide cap assumption")
    st.write("HZDR Fe / Au / Cr / SiO₂ / Si spectra of Nichterwitz et al., Electrochim. Acta 415, 140170 (2022). "
             "The authors' fits put the same thin Fe-oxide cap above the Fe layer in every spectrum.")
    st.image(os.path.join(FIG_DIR, "fig_m2_caseA_cap_residuals.png"), width="stretch")
    st.write(
        "Spectrum 11_links refitted with the cap scaled by ×0.75, ×1.0 and ×1.25: the Fe layer goes from 45.7 "
        "to 37.5 × 10¹⁵ atoms/cm², total Fe stays at 57.5–57.8, and the residuals are almost the same. Over the "
        "eight spectra the Fe layer changes by 6–22 %, total Fe by at most 1.1 % in seven of them (2.5 % in "
        "KL_83_24): these spectra do not decide how Fe splits between cap and layer. Fig. A5 of "
        "docs/M2_artifacts_results.md (section E)."
    )

    st.subheader("46 measured spectra compared with the authors' SIMNRA fits")
    st.image(os.path.join(FIG_DIR, "fig_m2_real_data.png"), width="stretch")
    st.write(
        "(b) Mean ± SD over the 46 spectra: Au +4.1 ± 2.3 %, total Fe −3.5 ± 2.9 % (full fit). (c) O/Si of the "
        "buried oxide: 1.80 ± 0.03 with gas-phase and 2.02 ± 0.03 with solid-phase oxygen stopping. SIMNRA is a "
        "second analysis of the same counts, so the comparison tests the analysis, not the true thickness "
        "(docs/M2_methods_results.md)."
    )


@st.cache_data(show_spinner=False)
def synthetic(film, Nt, E0, theta, alpha, psr, fwhm, seed):
    s = I.Setup(E0_keV=E0, theta_deg=theta, alpha_deg=alpha, psr=psr, fwhm_keV=fwhm)
    E = np.arange(0.15 * E0, E0 + 100, 2.0)
    return E, I.synthetic_spectrum([(dict(film), Nt), ({"Si": 1.0}, 12000.0)], s, E, seed=seed)


@st.cache_data(show_spinner=False)
def real_list():
    # "/" on every system (Windows paths use "\\"), so sample names and the default are the same everywhere
    return {os.path.relpath(raw, REAL_DIR).replace(os.sep, "/").replace("_random.txt", "").replace(".txt", ""): (raw, nra)
            for raw, nra in find_pairs(REAL_DIR)}


# ============================================================ sidebar: input
with st.sidebar:
    st.header("1 · Spectrum")
    sources = ["Measured spectrum (HZDR, bundled)", "Upload a spectrum file",
               "Blind test spectrum (synthetic)", "Make a synthetic spectrum"]
    source = (control(st.radio, "inverse", "Source", sources[0], options=sources)
              if integrated else st.radio("Source", sources))
    meta = {"E0_keV": 2000.0, "theta_deg": 170.0, "alpha_deg": 0.0, "fwhm_keV": 15.0}
    E = y = ref = None
    dose_known_default, stack_rows, window_default, label = False, None, None, ""
    if source.startswith("Measured"):
        lst = real_list()
        keys = sorted(lst)
        label = st.selectbox("Sample (measurement date / batch / sample)", keys,
                             index=keys.index("18_04_09/KL_83_1") if "18_04_09/KL_83_1" in keys else 0)
        raw_path, nra_path = lst[label]
        d = SIO.load_spectrum(raw_path)
        E, y, meta = d["E_keV"], d["counts"], {**meta, **d["meta"]}
        ref = SIO.read_simnra_nra(nra_path)
        stack_rows = reference_stack(ref["layers"])
        window_default = RD.WINDOW
        st.caption("1.7 MeV ⁴He⁺ on electrodeposited Fe / Au / Cr / SiO₂ / Si (HZDR Ion Beam Center). "
                   "Layer order from the authors' SIMNRA file; all numbers are fitted here.")
    elif source.startswith("Upload"):
        up = st.file_uploader("HZDR raw (.txt), SIMNRA (.nra), or two columns: energy_keV, counts",
                              type=None)
        with st.expander("Calibration for channel/counts files"):
            gain_in = st.number_input("keV per channel", 0.0, 20.0, 0.0, 0.01, help="0 = not given")
            off_in = st.number_input("Offset (keV)", -500.0, 500.0, 0.0, 1.0)
        if up is not None:
            label = f"{up.name}|{gain_in}|{off_in}"
            try:
                d = SIO.load_spectrum(up, keV_per_ch=gain_in or None, offset_keV=off_in)
                E, y, meta = d["E_keV"], d["counts"], {**meta, **d["meta"]}
                for n in d["notes"]:
                    st.caption(n)
                if d["kind"] == "simnra":
                    ref = d["simnra"]
                    try:
                        stack_rows = reference_stack(ref["layers"])
                    except (ValueError, KeyError) as ex:
                        stack_rows = None
                        st.caption(f"The layers in this SIMNRA file could not be used as a starting stack ({ex}); "
                                   "choose another preset in tab ②.")
            except ValueError as ex:
                st.error(str(ex))
    elif source.startswith("Blind"):
        files = sorted(f for f in os.listdir(TEST_DIR) if f.endswith(".csv")) if os.path.isdir(TEST_DIR) else []
        if files:
            name = st.selectbox("File", files)
            path = os.path.join(TEST_DIR, name)
            E, y = SIO.load_spectrum_csv(path)
            hdr = {}
            for line in open(path, encoding="utf-8"):
                if line.startswith("#") and "=" in line:
                    k, v = line[1:].split("=", 1)
                    hdr[k.strip()] = v.strip()
            meta.update({k: float(hdr[k]) for k in ("E0_keV", "theta_deg", "alpha_deg", "fwhm_keV") if k in hdr})
            meta["charge_uC"], meta["solid_angle_msr"] = float(hdr.get("charge_uC", 10)), float(hdr.get("solid_angle_msr", 5))
            dose_known_default = True
            with open(path, encoding="utf-8") as fh_:
                st.caption(fh_.readline().lstrip("# ").strip())
    else:
        films = ["Au", "Ag", "Pt", "Cu", "Fe", "Ti", "TiO₂", "Au₀.₃Ag₀.₇"]
        kind = (control(st.selectbox, "inverse.synthetic", "Film", films[0], options=films)
                if integrated else st.selectbox("Film", films))
        film = {"TiO₂": {"Ti": 1 / 3, "O": 2 / 3}, "Au₀.₃Ag₀.₇": {"Au": 0.3, "Ag": 0.7}}.get(kind, {kind: 1.0})
        if integrated:
            t_nm = control(st.slider, "inverse.synthetic", "Thickness (nm)", 30.0,
                           min_value=1.0, max_value=300.0)
            seed_state = "rbs.inverse.synthetic.seed"
            seed_widget = "rbs.inverse.synthetic.seed_input"
            seed = st.session_state.get(seed_state, 1)
            if st.button("Resample", help="Draw new Poisson counts with the same sample and beam settings."):
                # Choose a different seed and keep it across fitting reruns and navigation.
                st.session_state[seed_widget] = (seed + 1 + randbelow(10_000)) % 10_001
            st.session_state.setdefault(seed_widget, seed)
            with st.expander("Advanced settings"):
                seed = st.number_input("Noise seed", min_value=0, max_value=10_000,
                                       key=seed_widget, help="Use 1 to reproduce the handbook example.")
            st.session_state[seed_state] = seed
        else:
            t_nm = st.slider("Thickness (nm)", 1.0, 300.0, 30.0)
            seed = st.number_input("Noise seed", 0, 10_000, 1)
        dose_err = st.slider("Dose error built into the spectrum (%)", -10.0, 10.0, 0.0, 0.5,
                             help="The spectrum is made with the charge × solid angle entered below times (1 + this). "
                                  "0 = the analysis assumes the true dose; non-zero shows what a wrong dose does.") / 100
        meta["charge_uC"], meta["solid_angle_msr"] = 10.0, 5.0
        dose_known_default = True

    st.header("2 · Measurement")
    if integrated:
        use_shared = control(st.checkbox, "inverse." + source, "Use shared beam geometry",
                             source.startswith("Make"))
        E0, theta, alpha, fwhm = geometry("inverse", defaults=meta, use_shared=use_shared)
        modes = ["fit it from the substrate signal", "from charge × solid angle"]
        dose_key = f"inverse.{source}.{label if not source.startswith('Make') else ''}"
        dose_mode = control(st.radio, dose_key, "Dose (ions × solid angle)",
                            modes[int(dose_known_default)], options=modes)
        Q, omega, qstate = dose(dose_key, charge=meta.get("charge_uC", 10.0),
                                angle=meta.get("solid_angle_msr", 5.0),
                                disabled=dose_mode.startswith("fit") and not source.startswith("Make"))
        if dose_mode.startswith("fit") and source.startswith("Make"):
            st.caption("Charge controls generate the synthetic spectrum; the analysis fits its dose.")
    else:
        E0 = st.number_input("Beam energy E₀ (keV)", 300.0, 5000.0, float(meta["E0_keV"]), 50.0)
        theta = st.number_input("Scattering angle θ (deg)", 90.0, 179.0, float(meta["theta_deg"]), 1.0)
        alpha = st.number_input("Incidence angle α from the normal (deg)", 0.0, 80.0, float(meta["alpha_deg"]), 1.0)
        fwhm = st.number_input("Detector resolution FWHM (keV), starting value", 3.0, 60.0, float(meta["fwhm_keV"]), 0.5)
        dose_mode = st.radio("Dose (ions × solid angle)", ["fit it from the substrate signal", "from charge × solid angle"],
                             index=1 if dose_known_default else 0,
                             help="For measured spectra the absolute dose is rarely known to better than a few %; "
                                  "the Si substrate signal fixes it, at the price of depending on the Si stopping power.")
        Q = st.number_input("Collected charge (µC)", 0.01, 1000.0, float(meta.get("charge_uC", 10.0)))
        omega = st.number_input("Detector solid angle (msr)", 0.1, 50.0, float(meta.get("solid_angle_msr", 5.0)))
        qstate = st.selectbox("Beam charge state", [1, 2], index=0,
                              help="He⁺ is usual for 1.5–2 MeV RBS. Note: rbs_sim.simulate() converts charge with 2e (He²⁺); "
                                   "compare runs by ions × solid angle, not by charge.")
    psr_entry = I.psr_from_charge(Q, omega, qstate) if dose_mode.startswith("from") else meta.get("psr", 2.0e11)
    st.caption(f"ions × solid angle {'(entered)' if dose_mode.startswith('from') else '(starting value)'}: {psr_entry:.3e} sr")
    if source.startswith("Make"):
        n_film = {"TiO₂": 8.7e22, "Au₀.₃Ag₀.₇": 5.87e22}.get(kind) or I.atomic_density({kind: 1.0}, RHO[kind])
        psr_true = I.psr_from_charge(Q, omega, qstate) * (1 + dose_err)     # same dose entry as the analysis
        Nt = (scaled_areal_density(areal_density(t_nm, n_film))
              if integrated else n_film * t_nm * 1e-7 / 1e15)
        E, y = synthetic(tuple(film.items()), Nt, E0, theta, alpha, psr_true, fwhm, int(seed))
        label = f"{kind}|{t_nm}|{seed}|{psr_true:.6e}|{E0}|{theta}|{alpha}|{fwhm}"
        st.caption(f"Spectrum made with ions × solid angle {psr_true:.3e} sr"
                   + (f" ({100 * dose_err:+.1f} % vs the entry)" if dose_err else " (= the entry)") + ".")
    st.header("Uncertainty assumptions (1σ)")
    rel_stop = st.slider("Stopping power (%)", 0.0, 10.0, 4.0, 0.5) / 100
    rel_dose = st.slider("Charge × solid angle (%)", 0.0, 10.0, 3.0, 0.5) / 100
    rel_dens = st.slider("Film density, for nm (%)", 0.0, 10.0, 3.0, 0.5) / 100

if E is None:
    st.info("Choose or upload a spectrum in the sidebar.")
    st.stop()

setup = I.Setup(E0_keV=E0, theta_deg=theta, alpha_deg=alpha, psr=psr_entry, fwhm_keV=fwhm)
setup_t = (setup.E0_keV, setup.theta_deg, setup.alpha_deg, setup.psr, setup.fwhm_keV)
dose_fitted = dose_mode.startswith("fit")
key = f"{source}|{label}|{len(E)}|{float(np.sum(y)):.0f}|{float(np.sum(E * y)):.6e}"
if st.session_state.get("m2_key") != key:              # new spectrum: forget the old analysis
    st.session_state["m2_key"] = key
    st.session_state.pop("m2_result", None)
    st.session_state.pop("m2_alt", None)

tab1, tab2, tab3, tab4, tab5, tab6 = st.tabs(["① Elements", "② Thickness: fit the layers", "③ Composition",
                                              "④ Assumptions & formats", "⑤ Physical model",
                                              "⑥ Measured-data results"])

# ============================================================ tab 1: identification
with tab1:
    cand = st.multiselect("Candidate elements (restrict to what the sample history allows)",
                          sorted(I.MASSES, key=I.mass), default=I.COMMON_FILM_ELEMENTS + ["O", "N", "C", "Si"])
    sig_E = st.slider("1σ uncertainty of an edge position (keV): edge fit + energy calibration", 1.0, 10.0, 3.0, 0.5)
    prev = st.session_state.get("m2_result")
    # the fitted calibration is used only if it was fitted on this spectrum with the same beam energy and angles
    if prev and tuple(prev["inputs"]["setup"][:3]) == setup_t[:3]:
        E_id, fw_id = prev["res"]["Ec"], prev["res"]["fwhm"]
        st.caption("Energies corrected with the calibration and resolution fitted in tab ②.")
    else:
        E_id, fw_id = E, setup.fwhm_keV
        if prev:
            st.caption("Beam energy or angles changed since the fit in tab ②: the file calibration is used until "
                       "the spectrum is fitted again.")
        if source.startswith(("Measured", "Upload")):
            st.warning("Energies use the calibration written in the file. For the bundled HZDR spectra measured at "
                       "170° it puts the edges about 40 keV too high (39–44 keV; at 165°, about 5 keV too low), so the "
                       "masses below are wrong until you run the fit in tab ②, which fits the calibration; this tab "
                       "then switches to the corrected energies. Checking the calibration on a known edge comes "
                       "before identifying unknown elements.")
    edges = I.find_edges(E_id, y, fw_id)
    rows, marks, surf = [], [], []
    edges = [e for e in edges if e["E_edge"] < setup.E0_keV]        # above E0: pile-up or pulser, not an element
    for k, e in enumerate(edges):
        upper = edges[k - 1]["E_edge"] - 1.5 * fw_id if k > 0 else setup.E0_keV + 3 * fw_id
        win = (e["E_edge"] - 6 * fw_id, max(upper, e["E_edge"] + 2 * fw_id))
        try:
            E_s, how = I.surface_edge(E_id, y, win, fw_id)
            if abs(E_s - e["E_edge"]) > 2 * fw_id:              # refinement wandered off: keep the detected edge
                E_s, how = e["E_edge"], "half step"
        except (ValueError, IndexError):
            E_s, how = e["E_edge"], "half step"
        idn = I.identify_element(E_s, setup, cand or I.COMMON_FILM_ELEMENTS, sig_E)
        names = ", ".join(f"{m[0]} ({m[2]:.1f}σ)" for m in idn["matches"]) or f"none (nearest: {idn['nearest'][0]})"
        rows.append({"edge (keV)": round(E_s, 1), "method": how, "mass if at the surface (u)": round(idn["mass"], 1),
                     "±1σ (u)": round(idn["sigma_mass"], 2), "candidates within 2σ": names,
                     "note": ("highest edge: heaviest element; at the surface only if nothing covers it" if k == 0
                              else "if buried, the true mass is higher than shown")})
        marks.append((E_s, idn["matches"][0][0] if idn["matches"] else "?"))
        surf.append((E_s, idn["mass"], idn["matches"][0][0] if idn["matches"] else idn["nearest"][0]))
    # the substrate under the layers above: their energy loss lowers its edge, so the surface mass is too light
    k_sub = substrate_edge(E_id, y, edges, fw_id)
    sub_text = None
    if k_sub is not None:
        E_sub, M_sub, best_sub = surf[k_sub]
        rows[k_sub]["note"] = "substrate under the layers above (see below)"
        marks[k_sub] = (E_sub, "substrate")
        head = (f"**The edge at {E_sub:.1f} keV looks like the substrate.** Its signal continues to low "
                f"energy, and a substrate lies under the layers that give the signals above it. The ions lose energy "
                f"crossing those layers on the way in and out, so the edge sits lower than K·E₀ and, read as a "
                f"surface edge, gives too light a mass: {M_sub:.1f} u ({best_sub}). ")
        fitted = (prev and tuple(prev["inputs"]["setup"][:3]) == setup_t[:3]
                  and len(prev["res"]["sample"]) > 1)
        if fitted:                           # energy loss in the fitted layers above the fitted substrate
            above = prev["res"]["sample"][:-1]
            sub_comp = prev["res"]["sample"][-1][0]
            el = max(sub_comp, key=sub_comp.get)
            E_in = setup.E0_keV
            for comp, Nt in above:
                E_in = I._path(E_in, comp, Nt, setup.cos_a)
            E_out = I.K(el, setup) * E_in
            for comp, Nt in reversed(above):
                E_out = I._path(E_out, comp, Nt, setup.cos_b)
            E_surf_el = I.K(el, setup) * setup.E0_keV
            sub_text = head + (f"With the layers fitted in tab ②, the ions lose {E_surf_el - E_out:.1f} keV in them, "
                               f"which puts the edge of the {el} substrate at {E_out:.1f} keV instead of "
                               f"{E_surf_el:.1f} keV at the surface: {E_out - E_sub:+.1f} keV from the measured edge.")
        else:
            pool = sorted(set(cand or I.COMMON_FILM_ELEMENTS), key=I.mass)
            opts = [(el, I.K(el, setup) * setup.E0_keV) for el in pool]
            opts = [(el, E_k, E_k - E_sub) for el, E_k in opts if 0.0 < E_k - E_sub < 200.0][:2]
            if opts:
                need = " and ".join(f"{E_k:.1f} keV for {el}" for el, E_k, _ in opts)
                loss = " or ".join(f"{d:.1f} keV ({el})" for el, _, d in opts)
                sub_text = head + (f"At the surface, the edge would be at {need}, so the layers above would have to "
                                   f"take {loss} off it. The layer fit in tab ② computes this loss from the fitted "
                                   f"layers; after the fit, this note gives the result.")
            else:
                sub_text = head + "The layer fit in tab ② computes this loss from the fitted layers."
    st.altair_chart(spectrum_chart(E_id, y, edges=marks, title="Detected front edges"), width="stretch")
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch",
                 column_config={"edge (keV)": st.column_config.NumberColumn(format="%.1f"),
                                "mass if at the surface (u)": st.column_config.NumberColumn(format="%.1f"),
                                "±1σ (u)": st.column_config.NumberColumn(format="%.2f")})
    if sub_text:
        st.info(sub_text)
    st.markdown(
        "With the beam energy and scattering angle fixed, an atom at the surface backscatters at "
        "$E = K(M_2)E_0$, so a surface edge gives the target mass $M_2$. Heavy elements are hard to tell apart: "
        f"near Au one detector FWHM corresponds to about {I.mass_resolution('Au', setup):.0f} u (W, Pt, Au, Ir). "
        "An element *below* other layers loses energy on the way in and out, so its edge sits lower and it "
        "looks lighter: in the HZDR samples the Au under the Fe layer reads a few keV low, which near Au is "
        "already several mass units, until the energy lost in the Fe layer is taken into account (the layer fit "
        "in tab ② does that).")

# ============================================================ tab 2: layer fit
def make_presets(marks):
    guess = marks[0][1] if marks and marks[0][1] in R.STOPPING_TABLES else "Au"
    light_el = next((m[1] for m in marks[1:] if m[1] in ("O", "N", "C")), None)
    presets = {}
    if stack_rows is not None:
        presets["from the SIMNRA file (layer order only)"] = stack_rows
    presets[f"single film on Si: {guess}" + (f"–{light_el}" if light_el else "")] = film_stack(guess, 100.0, light_el)
    presets["single film on Si: " + guess + " (pure)"] = film_stack(guess, 100.0)
    second = marks[1][1] if len(marks) > 1 else None
    if second and second != guess and second in R.STOPPING_TABLES and second not in ("Si", "O", "N", "C"):
        presets[f"two-metal film on Si: {guess}–{second} (alloy)"] = [
            ["film", f"{guess}0.5{second}0.5", 100.0, True, guess, None],
            ["substrate", "Si", 12000.0, False, "", RHO["Si"]]]
    presets["HZDR structure: FeOx / Fe / Au / Cr / SiO2 / Si"] = HZDR_PRESET
    return presets


# The presets are made once per spectrum and measurement conditions (from the first edge search), so that
# a fit, which changes the calibration used in tab ①, does not change the layer table it was made with.
preset_key = f"m2_presets|{key}|{setup_t[:3]}"
if preset_key not in st.session_state:
    st.session_state[preset_key] = make_presets(marks)
presets = st.session_state[preset_key]



@st.cache_data(show_spinner=False)
def analyse(E, y, stack, setup_t, free_t, window, phase, refits, rel_stop, rel_dose, dose_fitted):
    """Fit the layer stack and propagate the systematic terms; returns plain data for display."""
    s = I.Setup(*setup_t)
    sample = [(I.parse_composition(c), Nt) for c, Nt, _, _ in stack]
    free = list(free_t)
    with I.oxygen_phase(phase):                      # fit, curves and chi-square: one stopping model
        off0 = I.align_energy(E, y, sample, s, window) if "offset" in free else 0.0
        sample = I.best_start(E, y, sample, s, free, window, offset=off0)   # robust to poor starting values
        off0 = I.align_energy(E, y, sample, s, window) if "offset" in free else 0.0
        fit = I.fit_spectrum(E, y, sample, s, free, window, offset=off0)
        est = I.estimability(fit)
        ok_fit = I.usable(fit)
        sysd = I.refit_systematics(E, y, fit, window, offset=fit.value("offset") if "offset" in free else off0,
                                   rel_stopping=rel_stop, rel_dose=rel_dose, dose_fitted=dose_fitted) \
            if (refits and ok_fit) else {}
        gain = fit.value("gain") if "gain" in free else 1.0
        off = fit.value("offset") if "offset" in free else off0
        Ec = gain * E + off
        total, parts = I.model_spectrum(fit.sample, fit.setup, Ec, by_element=True)
        bkg = fit.value("bkg") if "bkg" in free else 0.0
        areas = I.area_check(fit, E, y) if ok_fit else {}
        # width method: only for a single-element top layer whose signal is isolated and wide enough
        width = None
        top_comp = fit.sample[0][0]
        if ok_fit and len(top_comp) == 1 and "Nt:0" in free:
            el = next(iter(top_comp))
            own = parts[el]
            if own.max() > 0 and all(el not in c for c, _ in fit.sample[1:]):
                core = np.nonzero(own > 0.02 * own.max())[0]
                win_w = (Ec[core[0]] - 2 * fit.setup.fwhm_keV, Ec[core[-1]] + 2 * fit.setup.fwhm_keV)
                ed = I.signal_edges(Ec, y, win_w)
                if ed["width"] > 2 * fit.setup.fwhm_keV:
                    Nt_w = I.areal_density_from_width(ed["width"], top_comp, s)
                    mu = I.model_spectrum(fit.sample, fit.setup, Ec)
                    bias = I.areal_density_from_width(I.signal_edges(Ec, mu, win_w)["width"], top_comp, s) - fit.value("Nt:0")
                    width = {"element": el, "Nt": Nt_w, "measured width": ed["width"], "resolution bias": bias}
                else:
                    width = {"element": el, "Nt": None, "measured width": ed["width"]}
    return {"names": fit.names, "values": fit.values, "errors": np.array([e["error"] for e in est]),
            "estimability": est, "usable": ok_fit, "chi2_red": fit.chi2_red,
            "success": fit.success, "warnings": I.fit_diagnostics(fit), "sample": fit.sample, "psr": fit.setup.psr,
            "fwhm": fit.setup.fwhm_keV, "E_fit": fit.E_keV, "Ec_fit": gain * fit.E_keV + off, "y_fit": fit.counts,
            "mu_fit": fit.model, "Ec": Ec, "bkg": bkg, "total": total + bkg, "parts": parts, "sys": sysd,
            "areas": areas, "width": width, "phase": phase, "corr": fit.corr}


def collect_stack(edited):
    """Layer table -> (stack, free layer parameters, elements without ASTAR table). Raises ValueError."""
    stack, free, missing = [], [], []
    rows = edited.reset_index(drop=True)
    if len(rows) < 2:
        raise ValueError("the layer table needs at least one layer and the substrate")
    for i, r_ in rows.iterrows():
        comp = I.parse_composition(str(r_["composition"]))
        unknown = [el for el in comp if el not in R.ELEMENTS]
        if unknown:
            raise ValueError(f"row {i + 1}: {', '.join(unknown)} is not in the simulator's element list "
                             "(rbs_sim.ELEMENTS: atomic number, mass, mean excitation energy)")
        missing += [el for el in comp if el not in R.STOPPING_TABLES and el not in missing]
        try:
            Nt0 = float(r_["Nt start (1e15 at/cm2)"])
        except (TypeError, ValueError):
            raise ValueError(f"row {i + 1}: enter a starting areal density")
        if not np.isfinite(Nt0) or Nt0 <= 0:
            raise ValueError(f"row {i + 1}: the starting areal density must be positive")
        fr = str(r_["fit fraction of"] or "").strip()
        fr = "" if fr in ("None", "nan") else fr
        fit_nt = bool(r_["fit Nt"]) and not pd.isna(r_["fit Nt"])
        stack.append((str(r_["composition"]), Nt0, fit_nt, fr))
        if fit_nt:
            free.append(f"Nt:{i}")
        if fr:
            if len(comp) != 2 or fr not in comp:
                raise ValueError(f"row {i + 1}: 'fit fraction of' needs a two-element layer containing {fr}")
            free.append(f"x:{i}:{fr}")
    if not free:
        raise ValueError("tick at least one 'fit Nt' or give a 'fit fraction of'")
    return stack, free, missing


INPUT_NAMES = {"stack": "layer table", "free": "fitted parameters", "setup": "measurement conditions or dose entry",
               "window": "fit window", "phase": "oxygen stopping", "refits": "systematic refits",
               "rel": "systematic uncertainty settings", "dose_fitted": "dose mode"}


def status_text(e):
    return {"ok": "determined", "weak": "poorly determined", "none": "NOT determined"}[e["status"]] + \
        (f": {e['reason']}" if e["reason"] else "")


with tab2:
    st.markdown("**Layer stack** (surface first; the last row is the substrate). Compositions like `Au`, "
                "`SiO2`, `Fe0.4O0.6`. Tick *fit Nt* to fit an areal density; put an element in *fit fraction of* "
                "to fit the composition of a two-element layer. Starting values do not need to be good (a coarse "
                "search runs first). Leave the density empty to use the bulk value for the fitted composition.")
    preset = st.selectbox("Starting layer stack", list(presets))
    stack_rows = presets[preset]
    if window_default is None:
        light = any(el in ("O", "N", "C") for r_ in stack_rows for el in I.parse_composition(r_[1]))
        window_default = ((0.3 if light else 0.45) * setup.E0_keV, setup.E0_keV + 3 * setup.fwhm_keV)
    edited = st.data_editor(stack_table(stack_rows), num_rows="dynamic", hide_index=True, width="stretch",
                            key=f"stack_{key}_{preset}")
    c1, c2, c3, c4 = st.columns(4)
    w_lo = c1.number_input("Fit window from (keV)", 0.0, 10000.0, float(round(window_default[0])), 10.0)
    w_hi = c2.number_input("to (keV)", 0.0, 10000.0, float(round(window_default[1])), 10.0)
    phase = c3.radio("Oxygen stopping", ["solid", "gas"], horizontal=True,
                     help="ASTAR's O table is for O₂ gas; in oxides the stopping per O atom is lower (derived here from ASTAR SiO₂)")
    refits = c4.checkbox("Propagate stopping/dose errors by refitting", True, help="roughly doubles the run time")
    c5, c6, c7, c8 = st.columns(4)
    f_off = c5.checkbox("fit energy offset", True)
    f_gain = c6.checkbox("fit energy gain", source.startswith(("Measured", "Upload")))
    f_fwhm = c7.checkbox("fit resolution", True)
    f_bkg = c8.checkbox("fit flat background", source.startswith(("Measured", "Upload")))

    # the inputs a fit result depends on; a stored result is shown only while they are unchanged
    inputs, input_error, missing = None, None, []
    try:
        stack_now, free_now, missing = collect_stack(edited)
        free_now += (["psr"] if dose_fitted else []) + (["offset"] if f_off else []) + (["gain"] if f_gain else []) \
            + (["fwhm"] if f_fwhm else []) + (["bkg"] if f_bkg else [])
        if w_hi <= w_lo:
            raise ValueError("the fit window must end above where it starts")
        inputs = {"stack": tuple(stack_now), "free": tuple(free_now), "setup": setup_t, "window": (w_lo, w_hi),
                  "phase": phase, "refits": refits, "rel": (rel_stop, rel_dose) if refits else None,
                  "dose_fitted": dose_fitted}
    except ValueError as ex:
        input_error = str(ex)
    if missing:
        st.warning(f"No ASTAR table for {', '.join(missing)}: rbs_sim's Bethe estimate is used (less accurate).")
    run = st.button("Fit the spectrum", type="primary")

    if run:
        if input_error:
            st.error(input_error)
        else:
            with st.spinner("Fitting… (about 1–2 min for a measured spectrum, 10–30 s for a synthetic one)"):
                res = analyse(E, y, inputs["stack"], setup_t, inputs["free"], inputs["window"], phase, refits,
                              rel_stop, rel_dose, dose_fitted)
            st.session_state["m2_result"] = {"res": res, "inputs": inputs}
            st.session_state.pop("m2_alt", None)
            st.rerun()                                   # redraw tab ① with the fitted calibration

    out = st.session_state.get("m2_result")
    fresh = bool(out) and inputs is not None and out["inputs"] == inputs
    if out and not fresh:
        changed = [INPUT_NAMES[k] for k in INPUT_NAMES if inputs is None or out["inputs"].get(k) != inputs.get(k)]
        st.warning("The inputs changed since the last fit (" + (", ".join(changed) if inputs else input_error)
                   + "). Its results are hidden; press *Fit the spectrum* to update them.")
    if fresh:
        res = out["res"]
        stack = list(out["inputs"]["stack"])
        val = dict(zip(res["names"], res["values"]))
        err = dict(zip(res["names"], res["errors"]))
        est = {e["name"]: e for e in res["estimability"]}
        m1, m2, m3 = st.columns(3)
        m4, m5, m6 = st.columns(3)
        m1.metric("χ²_red", f"{res['chi2_red']:.2f}", help="1 for a perfect model; real spectra give ~10 here (no roughness, tails)")
        m2.metric("optimiser converged", "yes" if res["success"] else "NO",
                  help="The optimiser stopped at a minimum. This alone does not mean the numbers are meaningful.")
        n_bad = sum(e["status"] == "none" for e in res["estimability"])
        n_weak = sum(e["status"] == "weak" for e in res["estimability"])
        m3.metric("parameters determined", "all" if not (n_bad or n_weak) else
                  (f"{n_bad} not" if n_bad else "") + (", " if n_bad and n_weak else "") + (f"{n_weak} poorly" if n_weak else ""),
                  help="From the Fisher information of the counts in the window: can each parameter be fixed by the data?")
        m4.metric("resolution FWHM", f"{res['fwhm']:.1f} keV" if est.get("fwhm", {"status": "ok"})["status"] != "none" else "—")
        if out["inputs"]["dose_fitted"]:
            m5.metric("dose ions×sr (fitted)", f"{res['psr']:.3e}", f"{100 * (res['psr'] / setup.psr - 1):+.1f} % vs entry",
                      delta_color="off")
        else:
            m5.metric("dose ions×sr (fixed)", f"{res['psr']:.3e}")
        m6.metric("oxygen stopping", res["phase"])
        for w_ in res["warnings"]:
            st.warning(w_)
        if not res["usable"]:
            st.error("At least one areal density or fraction cannot be determined from the counts in this window "
                     "(details below). Those numbers are not shown, and the systematic refits, area check and width "
                     "check are skipped. Widen the window, fix that layer, or remove it.")
        bad_rows = [{"parameter": e["name"], "value": round(e["value"], 6) if e["status"] != "none" else None,
                     "status": status_text(e)} for e in res["estimability"] if e["status"] != "ok"]
        if bad_rows:
            with st.expander("Parameters that the data do not fully determine", expanded=not res["usable"]):
                st.dataframe(pd.DataFrame(bad_rows), hide_index=True, width="stretch")
        rows = []
        dens_now = edited.reset_index(drop=True)
        for i, (comp_text, _, fitted, frac) in enumerate(stack):
            comp, Nt = res["sample"][i]
            n = f"Nt:{i}"
            e_i = est.get(n)
            shown = (not fitted) or e_i["status"] != "none"
            s_stop, s_dose = res["sys"].get(n, (0.0, 0.0)) if fitted else (0.0, 0.0)
            stat = err.get(n, 0.0) if fitted else 0.0
            tot = float(np.sqrt(stat ** 2 + s_stop ** 2 + s_dose ** 2))
            rho = dens_now.iloc[i]["density (g/cm3)"] if i < len(dens_now) else None
            src = "entered"
            if rho is None or pd.isna(rho):
                rho, src = density_for(comp)           # follows the fitted composition
            t_nm = dt_nm = None
            if shown and rho is not None and i < len(stack) - 1:
                n_at = I.atomic_density(comp, float(rho))
                t_nm = I.thickness_nm(Nt, n_at)
                dt_nm = t_nm * np.hypot(tot / Nt, rel_dens) if Nt > 0 else None
            frac_bad = any(est[k]["status"] == "none" for k in est if k.startswith(f"x:{i}:"))
            rows.append({"layer": dens_now.iloc[i]["layer"] if i < len(dens_now) else f"layer {i + 1}",
                         "composition": ("—" if frac_bad else
                                         " ".join(f"{el}{f:.3f}" for el, f in comp.items()) if len(comp) > 1 else next(iter(comp))),
                         "Nt (1e15 at/cm²)": round(Nt, 2) if shown else None,
                         "status": status_text(e_i) if fitted else "fixed input",
                         "± counting": round(stat, 2) if shown else None,
                         "± stopping": round(s_stop, 2) if shown else None,
                         "± dose": round(s_dose, 2) if shown else None,
                         "± total": round(tot, 2) if shown else None,
                         "thickness (nm)": round(t_nm, 2) if t_nm else None,
                         "± (nm)": round(dt_nm, 2) if dt_nm else None,
                         "density (g/cm³)": (f"{float(rho):.2f} ({src})" if rho is not None else src)
                         if i < len(stack) - 1 else "substrate"})
        tab = pd.DataFrame(rows)
        if out["inputs"]["dose_fitted"]:
            tab = tab.drop(columns=["± dose"])         # the dose is a fit parameter: no separate dose term
        st.markdown("**Areal densities from the full-spectrum fit**")
        dash_table(tab)
        st.caption("Counting errors: inverse Fisher information of the Poisson likelihood. Stopping and dose: shift "
                   "of the result when the fit is repeated with stopping × (1 + s) or dose × (1 + d)"
                   + (" (dose fitted, so no separate dose term; the stopping term includes its effect through the substrate)."
                      if out["inputs"]["dose_fitted"] else ".")
                   + (" Systematic refits were switched off." if not out["inputs"]["refits"] else "")
                   + " Thickness uses the density column; RBS measures atoms per cm², not nm.")
        checks = []
        for el, Nt_a in res["areas"].items():
            Nt_f = sum(Nt * c.get(el, 0.0) for c, Nt in res["sample"])
            checks.append({"check": f"area of the {el} signal (all {el} atoms, any depth)", "Nt (1e15 at/cm²)": round(Nt_a, 2),
                           "fit value": round(Nt_f, 2), "difference": f"{100 * (Nt_a / Nt_f - 1):+.1f} %",
                           "relies on": "dose × σ (same as the fit)"})
        wdt = res["width"]
        if wdt:
            if wdt["Nt"] is None:
                checks.append({"check": f"width of the {wdt['element']} signal", "Nt (1e15 at/cm²)": None,
                               "fit value": round(val['Nt:0'], 2), "difference": "—",
                               "relies on": f"not used: width {wdt['measured width']:.1f} keV < 2 × FWHM"})
            else:
                checks.append({"check": f"width of the {wdt['element']} signal", "Nt (1e15 at/cm²)": round(wdt['Nt'], 2),
                               "fit value": round(val['Nt:0'], 2), "difference": f"{100 * (wdt['Nt'] / val['Nt:0'] - 1):+.1f} %",
                               "relies on": f"stopping power; resolution bias ≈ {wdt['resolution bias']:+.2f}"})
        if checks:
            st.markdown("**Independent checks of the same spectrum**")
            dash_table(pd.DataFrame(checks))
        lines = {"fit": res["total"], **{k: v for k, v in res["parts"].items() if v.max() > 0.01 * res["total"].max()}}
        t_log, t_all = st.columns(2)
        log_y = t_log.toggle("log scale", source.startswith(("Measured", "Upload")))
        whole = t_all.toggle("whole energy range", False, help="Off: the plot shows the fit window only.")
        if whole:
            x_dom = (float(res["Ec"].min()), float(res["Ec"].max()))
        else:
            x_dom = (float(res["Ec_fit"].min()) - 30.0, float(res["Ec_fit"].max()) + 30.0)
        sel = (res["Ec"] >= x_dom[0]) & (res["Ec"] <= x_dom[1])
        st.altair_chart(spectrum_chart(res["Ec"][sel], np.asarray(y)[sel], {k: v[sel] for k, v in lines.items()},
                                       title="Measured spectrum and fit (energy after fitted calibration)",
                                       log=log_y, x_domain=x_dom),
                        width="stretch")
        st.altair_chart(residual_chart(res["Ec_fit"], (res["y_fit"] - res["mu_fit"]) / np.sqrt(res["mu_fit"]), x_dom),
                        width="stretch")
        st.caption("Both panels use the energy after the fitted calibration; residuals are shown inside the fit window.")
        if ref is not None:
            with st.expander("Compare with the authors' SIMNRA analysis of the same spectrum"):
                fit_sets = [set(c) for c, _ in res["sample"]]
                ref_sets = [set(c) for _, c in ref["layers"]]
                if fit_sets == ref_sets:
                    cmp = []
                    for i, (Nt_ref, comp_ref) in enumerate(ref["layers"][:-1]):
                        Nt = res["sample"][i][1]
                        fitted = stack[i][2]
                        ok_i = (not fitted) or est[f"Nt:{i}"]["status"] != "none"
                        cmp.append({"layer": dens_now.iloc[i]["layer"] if i < len(dens_now) else f"layer {i + 1}",
                                    "this work": round(Nt, 2) if ok_i else None, "SIMNRA": round(Nt_ref, 2),
                                    "difference": (f"{100 * (Nt / Nt_ref - 1):+.1f} %" if ok_i else "not determined")
                                    if fitted else "fixed (same input)"})
                    st.markdown("Layer by layer (the layer structure matches the SIMNRA file):")
                    st.dataframe(pd.DataFrame(cmp), hide_index=True, width="stretch")
                else:
                    st.caption("The layer structure differs from the SIMNRA file's ("
                               + " / ".join("".join(sorted(c)) for c in ref_sets) + "), so a layer-by-layer "
                               "comparison would pair different layers; only element totals are compared.")
                substrate = set(res["sample"][-1][0])
                els = sorted({el for c, _ in res["sample"][:-1] for el in c} - substrate, key=I.mass, reverse=True)
                tot_rows = []
                for el in els:
                    ours = sum(Nt * c.get(el, 0.0) for c, Nt in res["sample"][:-1])
                    theirs = sum(N * c.get(el, 0.0) / sum(c.values()) for N, c in ref["layers"][:-1])
                    layers_el = [i for i, (c, _) in enumerate(res["sample"][:-1]) if el in c]
                    undetermined = any(stack[i][2] and est[f"Nt:{i}"]["status"] == "none" for i in layers_el)
                    fixed_part = any(not stack[i][2] for i in layers_el)
                    if theirs > 0:
                        tot_rows.append({"element (all layers above the substrate)": el,
                                         "this work": None if undetermined else round(ours, 2), "SIMNRA": round(theirs, 2),
                                         "difference": "not determined" if undetermined else f"{100 * (ours / theirs - 1):+.1f} %",
                                         "note": "includes a fixed layer" if fixed_part else ""})
                if tot_rows:
                    st.markdown("Total areal density of each element (independent of how the layers are split):")
                    st.dataframe(pd.DataFrame(tot_rows), hide_index=True, width="stretch")
                st.caption(f"SIMNRA dose {ref['psr']:.3e} sr, resolution {ref['fwhm_keV']:.0f} keV. SIMNRA is a reference "
                           "analysis of the same spectrum, not an independent measurement: agreement tests the analysis, "
                           "not the true thickness. Across all 46 spectra see docs/M2_methods_results.md.")

# ============================================================ tab 3: composition
with tab3:
    out = st.session_state.get("m2_result")
    if not out:
        st.info("Run the fit in tab ② first. To fit a composition, give the layer two elements (e.g. `Si0.4O0.6`) "
                "and put one of them in *fit fraction of*.")
    elif not fresh:
        st.info("The inputs changed since the last fit; fit the spectrum again in tab ② to see the composition.")
    else:
        res = out["res"]
        val = dict(zip(res["names"], res["values"]))
        err = dict(zip(res["names"], res["errors"]))
        est = {e["name"]: e for e in res["estimability"]}
        fr_params = [n for n in res["names"] if n.startswith("x:")]
        if not fr_params:
            st.info("No composition was fitted. In tab ②, put an element in *fit fraction of* for a two-element layer.")
        for n in fr_params:
            i, el = int(n.split(":")[1]), n.split(":")[2]
            comp = res["sample"][i][0]
            other = next(e for e in comp if e != el)
            layer_name = edited.reset_index(drop=True).iloc[i]["layer"] if i < len(edited) else f"layer {i + 1}"
            if est[n]["status"] == "none" or est.get(f"Nt:{i}", {"status": "ok"})["status"] == "none":
                st.markdown(f"#### Layer {i + 1} ({layer_name}): {el}/{other} not determined")
                st.error(f"The composition of this layer cannot be determined from the counts in the window: "
                         f"{est[n]['reason'] or est[f'Nt:{i}']['reason']}.")
                continue
            x = val[n]
            s_stop, s_dose = res["sys"].get(n, (0.0, 0.0))
            tot = float(np.sqrt(err[n] ** 2 + s_stop ** 2 + s_dose ** 2))
            ratio, d_ratio = x / (1 - x), tot / (1 - x) ** 2
            st.markdown(f"#### Layer {i + 1} ({layer_name}): {el}/{other} = {ratio:.3f} ± {d_ratio:.3f}")
            if est[n]["status"] == "weak":
                st.warning(f"Poorly determined: {est[n]['reason']}.")
            frac_tab = pd.DataFrame([{"quantity": f"atomic fraction of {el}", "value": round(x, 4),
                                      "± counting statistics": round(err[n], 4), "± stopping": round(s_stop, 4),
                                      "± dose": round(s_dose, 4), "± total": round(tot, 4),
                                      f"{el}/{other}": round(ratio, 3)}])
            if out["inputs"]["dose_fitted"]:
                frac_tab = frac_tab.drop(columns=["± dose"])
            st.dataframe(frac_tab, hide_index=True, width="stretch")
            heavy = [e for e in comp if e not in ("O", "N", "C")]
            if len(heavy) == 2:
                a, b = sorted(heavy, key=I.mass, reverse=True)
                st_fit = I.Setup(setup.E0_keV, setup.theta_deg, setup.alpha_deg, res["psr"], res["fwhm"])
                if i == 0:
                    with I.oxygen_phase(res["phase"]):
                        ov = I.overlap_check(res["sample"], st_fit, res["Ec"], i, a, b)
                else:
                    ov = None
                if ov and ov["ok"]:
                    m = res["Ec"]
                    in_a = (m >= ov["window_a"][0]) & (m <= ov["window_a"][1])
                    in_b = (m >= ov["window_b"][0]) & (m < ov["window_b"][1])
                    A_a = y[in_a].sum() - res["bkg"] * in_a.sum()          # flat background removed
                    A_b = y[in_b].sum() - res["bkg"] * in_b.sum()
                    r_, dr_ = I.atomic_ratio_from_areas(A_a, A_b, a, b, st_fit)
                    st.success(f"Peak areas (dose cancels): {b}/{a} = {1 / r_:.3f} ± {dr_ / r_ ** 2:.3f} (counting only). "
                               f"Windows {ov['window_a'][0]:.0f}–{ov['window_a'][1]:.0f} keV ({a}) and "
                               f"{ov['window_b'][0]:.0f}–{ov['window_b'][1]:.0f} keV ({b}); per element, at most "
                               f"{100 * ov['worst']:.2f} % of the counts are lost to or added from other signals.")
                elif ov:
                    st.info(f"Peak areas not used: per element, up to {100 * ov['worst']:.1f} % of the counts would be lost "
                            f"to or added from other signals ({a}: lost {100 * ov['loss_a']:.1f} %, others "
                            f"{100 * ov['cont_a']:.1f} %; {b}: lost {100 * ov['loss_b']:.1f} %, others {100 * ov['cont_b']:.1f} %; "
                            "limit 1 % each). Only the full-spectrum fit is used. Thinner films or a higher beam energy "
                            "separate the signals.")
                else:
                    st.info("The layer is buried, so its signals are shifted and broadened by the layers above; only the "
                            "full-spectrum fit is used.")
            else:
                st.caption(f"{', '.join(e for e in comp if e in ('O', 'N', 'C'))} sits on the substrate signal, so only the "
                           "full fit can separate it. Its result depends on the stopping power assigned to it:")
                if "O" in comp:
                    alt_phase = "gas" if res["phase"] == "solid" else "solid"
                    if st.button(f"Repeat the fit with {alt_phase}-phase oxygen stopping", key=f"alt_{n}"):
                        inp = out["inputs"]
                        with st.spinner("Refitting…"):
                            st.session_state["m2_alt"] = {"inputs": inp, "res": analyse(
                                E, y, inp["stack"], inp["setup"], inp["free"], inp["window"], alt_phase, False,
                                rel_stop, rel_dose, inp["dose_fitted"])}
                    alt_store = st.session_state.get("m2_alt")
                    alt_res = alt_store["res"] if alt_store and alt_store["inputs"] == out["inputs"] else None
                    if alt_res and alt_res["phase"] == alt_phase:
                        va = dict(zip(alt_res["names"], alt_res["values"]))
                        st.dataframe(pd.DataFrame([
                            {"oxygen stopping": res["phase"], f"{el}/{other}": round(x / (1 - x), 3),
                             "layer Nt": round(res["sample"][i][1], 1), "χ²_red": round(res["chi2_red"], 2)},
                            {"oxygen stopping": alt_phase, f"{el}/{other}": round(va[n] / (1 - va[n]), 3),
                             "layer Nt": round(alt_res["sample"][i][1], 1), "χ²_red": round(alt_res["chi2_red"], 2)}]),
                            hide_index=True, width="stretch")
                        c_a, c_b = res["chi2_red"], alt_res["chi2_red"]
                        if abs(c_a - c_b) / min(c_a, c_b) < 0.05:
                            st.caption("The two χ² values are nearly equal: the spectrum alone cannot tell which stopping "
                                       "power is right, so the choice is a systematic uncertainty. For the thermal SiO₂ in "
                                       "the HZDR samples (O/Si = 2) the solid-phase values give the right answer.")
                        else:
                            better = res["phase"] if c_a < c_b else alt_phase
                            st.caption(f"Here the spectrum prefers {better}-phase stopping (lower χ²). This happens for "
                                       "synthetic spectra made with the same model; on the measured HZDR spectra, where "
                                       "roughness and tails dominate the misfit, the two χ² values agree within 1 %, so "
                                       "keep the difference as a systematic uncertainty.")

# ============================================================ tab 4: assumptions
with tab4:
    st.markdown("""
**Physics.** Flat, laterally uniform layers; single scattering; Rutherford cross section without the
electron-screening correction (≈2 % for Au at 1.7 MeV); Bragg additivity for mixtures; oxygen stopping
in solids derived from ASTAR SiO₂ unless *gas* is chosen. Detector: Gaussian resolution, Poisson
counting noise, optional flat background; no pile-up shape, no low-energy tail, no roughness.

**What is fitted.** Areal densities (10¹⁵ atoms/cm²) of the ticked layers, the composition of
two-element layers, and optionally the dose, the energy calibration (offset, gain), the resolution and
a flat background. A spectrum alone cannot give nm: thickness uses the density column.

**Converged is not the same as determined.** The optimiser can stop "successfully" at a value the data
say nothing about (e.g. a window that holds no signal of a layer, or the dose and the areal density of a
thin film when the substrate is outside the window, of which only the product is fixed). After every fit
the Fisher information of the counts in the window is checked for each parameter: no information, only a
combination fixed, or a counting error above a limit (areal density 50 %, fraction 0.2, dose 30 %,
resolution 50 %, offset 20 keV, gain 0.01; "poorly determined" above 20 %, 0.05, 5 %, 15 %, 3 keV, 0.002),
or stuck at the limit of its allowed range. Quantities that cannot be determined are not shown, and the
systematic refits and checks are skipped.

**Results belong to their inputs.** A result is shown only while the spectrum, measurement conditions,
dose entry, layer table, window, free parameters, oxygen stopping and systematic settings are those it was
fitted with. The densities (for nm) can be changed without refitting.

**Uncertainties.** Counting statistics from the Fisher information; stopping power (default 4 %) and
dose (3 %) by repeating the fit with perturbed inputs; density (3 %) only for nm.

**Atomic ratio from peak areas.** Used only for two separated signals in the top layer: each element's
window must hold at least 99 % of its own counts, and other signals (the other element, deeper layers,
the substrate) must add less than 1 % of its counts to it; the fitted flat background is subtracted.

**Accepted files.** HZDR raw spectra (header with *Calib.-Factor D1*, then *Data:* and 8 columns;
detector D1 is used and calibrated from the header) · SIMNRA 5.x `.nra` (experimental spectrum, its
calibration, and the authors' layers for comparison; tested on the 46 bundled projects) · two columns
`energy_keV, counts` on a uniform grid · two columns `channel, counts` with the calibration entered in the
sidebar. Windows or Unix line endings. Other formats (e.g. SIMNRA 6/7 `.xnra`) are refused with a message.

**Substrate.** Synthetic spectra and the single-film starting stack assume a Si substrate; edit the
last row of the layer table for another substrate.

**Data.** Bundled measured spectra: M. Nichterwitz et al., RODARE (2022), doi:10.14278/rodare.1858,
CC BY 4.0 (HZDR Ion Beam Center).

**Run alone.** `streamlit run app/pages/2_Thickness_and_Composition.py`
""")

with tab5:
    physical_model()

with tab6:
    measured_data_figures()
