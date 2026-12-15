"""Detection-limit page for the team RBS app."""
from dataclasses import replace
from pathlib import Path

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st
from PIL import Image

import rbs_inverse as I
from detection_limit import FilmDetection, IAEA_FILMS, iaea_stopping_table
from rbs_controls import areal_density, control, dose, geometry, scaled_areal_density, show_dose

ORIGINAL_FILMS = ("Au", "Ag", "Cu", "Ti", "Fe", "Pt")
ASTAR_FILMS = ("Ge", "W", "Mo", "Sn", "Pb")
FILM_NAMES = {
    "Au": "Gold", "Ag": "Silver", "Cu": "Copper", "Ti": "Titanium", "Fe": "Iron", "Pt": "Platinum",
    "Ge": "Germanium", "W": "Tungsten", "Mo": "Molybdenum", "Sn": "Tin", "Pb": "Lead",
    "Cr": "Chromium", "Ni": "Nickel", "Ta": "Tantalum", "V": "Vanadium", "Zn": "Zinc",
    "Zr": "Zirconium", "Nb": "Niobium", "Pd": "Palladium", "Ru": "Ruthenium",
}
FILMS = (*ORIGINAL_FILMS, *ASTAR_FILMS, *IAEA_FILMS)


SI_AREAL_DENSITY = 1.2e19


def film_model(element, inputs, window, background, pt_thickness, alpha, beta, threshold=None):
    setup = I.Setup(*inputs)
    energy = np.arange(300.0, max(2100.0, setup.E0_keV + 100.0), 2.0)
    if isinstance(background, tuple) and window[0] < window[1]:
        # The fixed-window test uses only channels inside these endpoints.
        background = np.interp(energy, window, background)
    substrate = [({"Si": 1.0}, scaled_areal_density(SI_AREAL_DENSITY))]
    if pt_thickness > 0:
        pt_amount = areal_density(pt_thickness, I.atomic_density({"Pt": 1.0}))
        substrate.insert(0, ({"Pt": 1.0}, scaled_areal_density(pt_amount)))
    return FilmDetection(element, substrate,
                         setup, energy, window, background, alpha, beta,
                         manual_threshold=threshold)


@st.cache_data(show_spinner=False, max_entries=64)
def automatic_decision(*inputs):
    return film_model(*inputs).decision


@st.cache_data(show_spinner="Calculating detection limit…", max_entries=64)
def detect(inputs, threshold):
    model = film_model(*inputs, threshold=threshold)
    limit = model.limit()
    points = np.linspace(0, min(1e17, 2 * limit) if limit is not None else 1e17, 45)
    return limit, points, [model.probability(x) for x in points]


def sample_cross_section(element, thickness_nm, pt_thickness):
    target_label = ("No limit in search range" if thickness_nm is None
                    else f"≈{thickness_nm:.4g} nm at detection limit")
    si_um = SI_AREAL_DENSITY / I.atomic_density({"Si": 1.0}) * 1e4
    layers = [(f"{element} target film", target_label, "#f3cc68")]
    if pt_thickness > 0:
        layers.append(("Pt layer", f"{pt_thickness:g} nm", "#b7bdc7"))
    layers.append(("Si substrate", f"≈{si_um:.3g} µm in model", "#dbe6f0"))
    rows = "".join(
        f'<tr><th scope="row" style="padding:.4rem .7rem;text-align:center;'
        f'background:{color};color:#202936;border:1px solid #657183">{label}</th>'
        f'<td style="padding:.4rem .6rem">{thickness}</td></tr>'
        for label, thickness, color in layers
    )
    st.html(f'<table aria-label="Sample cross-section" style="border-collapse:collapse;'
            f'width:100%;font-size:.875rem">{rows}</table>')



def detection():
    pt_mode = "Overlapping element (Pt)"
    pt_thickness = 0.0
    with st.sidebar:
        with st.container(key="detection-measurement"):
            with st.expander("Measurement", expanded=False):
                E0, theta, incidence, fwhm = geometry("detection")
                q, omega, z = dose("detection", charge=0.1)
                psr = show_dose(q, omega, z)
        with st.container(key="detection-rule-heading"):
            with st.expander("Detection rule", expanded=True):
                element = control(st.selectbox, "detection", "Target element", "Au", options=FILMS)

                setup = I.Setup(E0, theta, incidence, psr, fwhm)
                edge = E0 * I.K(element, setup)
                start, end = 1810.0, 1880.0
                if (element, E0, theta) != ("Au", 2000.0, 170.0):
                    start = max(300.0, 2 * np.floor((edge - 2 * fwhm) / 2))
                    end = max(start + 2, 2 * np.ceil((edge + 1.5 * fwhm) / 2))
                window_element_key = "rbs.detection.window_element"
                if st.session_state.get(window_element_key) != element:
                    st.session_state[window_element_key] = element
                    for label, value in (("Window start (keV)", start), ("Window end (keV)", end)):
                        st.session_state[f"rbs.saved.detection.{label}"] = float(value)
                        st.session_state[f"rbs.widget.detection.{label}"] = float(value)
                lo = control(st.number_input, "detection", "Window start (keV)", float(start), min_value=300.0)
                hi = control(st.number_input, "detection", "Window end (keV)", float(end), min_value=300.0)

                modes = ("Flat background", "Linear background")
                if element == "Au":
                    modes = (*modes, pt_mode)
                for key in ("rbs.saved.detection.Background model", "rbs.widget.detection.Background model"):
                    if key in st.session_state and st.session_state[key] not in modes:
                        st.session_state[key] = modes[0]
                mode = control(st.selectbox, "detection", "Background model", modes[0], options=modes)
                pt_overlap = mode == pt_mode
                if pt_overlap:
                    pt_thickness = control(st.number_input, "detection.pt_overlap", "Pt layer thickness (nm)",
                                           5.0, min_value=0.1, max_value=100.0, step=0.5)
                    st.caption("Blank: Pt/Si. Sample: Au/Pt/Si.")
                if mode == "Linear background":
                    left = control(st.number_input, "detection.linear",
                                   "Background at window start (counts/channel)", 2.0, min_value=0.0)
                    right = control(st.number_input, "detection.linear",
                                    "Background at window end (counts/channel)", 4.0, min_value=0.0)
                    background = (left, right)
                elif pt_overlap:
                    background = 0.0
                else:
                    background = control(st.number_input, "detection", "Flat background (counts/channel)",
                                         2.0, min_value=0.0)
                alpha = control(st.number_input, "detection", "Maximum false-positive probability", 0.05,
                                min_value=0.001, max_value=0.49, step=0.01)
                beta = control(st.number_input, "detection", "False-negative probability (β)", 0.05,
                               min_value=0.001, max_value=0.49, step=0.01)
    stack_label = "Pt/Si" if pt_overlap else "Si"
    st.caption(f"Pure surface film on {stack_label}. "
               "Fixed-window Poisson decision with a known background.")
    inputs = (element, (E0, theta, incidence, psr, fwhm), (lo, hi), background, pt_thickness, alpha, beta)
    density = I.atomic_density({element: 1.0})
    target, bulk, surface = st.columns(3)
    target.metric("Target element", f"{FILM_NAMES[element]} ({element})")
    bulk.metric("Bulk atomic density", f"{density:.4g} atoms/cm³")
    surface.metric("Theoretical surface edge", f"{edge:.2f} keV")
    if element in IAEA_FILMS:
        energy, _ = iaea_stopping_table(element)
        st.caption(f"Electronic stopping: IAEA ⁴He measurements ({IAEA_FILMS[element]}), "
                   f"{energy[0] / 1e3:g}–{energy[-1] / 1e3:g} keV.")
    elif element in ASTAR_FILMS:
        st.caption("Electronic stopping: NIST ASTAR.")

    try:
        decision = automatic_decision(*inputs)
    except ValueError as exc:
        st.error(str(exc))
        return
    blank = decision.background_counts
    auto = decision.threshold_counts
    threshold_key = "rbs.detection.threshold"
    rule_key = "rbs.detection.threshold_rule"
    saved_key = "rbs.detection.saved_threshold"

    def save_threshold():
        st.session_state[saved_key] = st.session_state[threshold_key]

    def reset_threshold():
        st.session_state[saved_key] = auto
        st.session_state[threshold_key] = auto

    inputs_changed = st.session_state.get(rule_key) != inputs
    if inputs_changed:
        st.session_state[rule_key] = inputs
        reset_threshold()
    if threshold_key not in st.session_state:
        st.session_state[threshold_key] = st.session_state[saved_key]

    a, b, c = st.columns(3)
    a.metric("Blank window mean", f"{blank:.3f} counts")
    st.html("""
        <style>
        .st-key-detection-measurement details,
        .st-key-detection-rule-heading details {
            border: 0;
            box-shadow: none;
        }
        .st-key-detection-measurement summary,
        .st-key-detection-rule-heading summary {
            padding-inline: 0;
        }
        .st-key-detection-measurement summary p,
        .st-key-detection-rule-heading summary p {
            font-family: inherit;
            font-size: 1.25rem;
            font-weight: 600;
            line-height: 1.4;
        }
        .st-key-detection-threshold-editor [data-testid="stNumberInput"] input {
            font-size: 2rem;
            line-height: 1.2;
            min-height: 3rem;
        }
        .st-key-detection-notice-hidden [data-testid="stAlert"] {
            visibility: hidden;
        }
        .detection-threshold-status {
            box-sizing: border-box;
            min-height: 2.5rem;
            padding: 0.25rem 0.75rem;
            border: 1px solid transparent;
            border-radius: 0.5rem;
            display: flex;
            align-items: center;
            justify-content: center;
            line-height: 1.6;
        }
        .detection-threshold-status.satisfied {
            background: #eaf8f3;
            color: #085743;
        }
        .detection-threshold-status.unsatisfied {
            background: #fff4dd;
            color: #6a4100;
        }
        </style>
    """)
    with b.container(key="detection-threshold-editor"):
        threshold = st.number_input("Detection threshold (counts)", min_value=1, step=1,
                                    key=threshold_key, on_change=save_threshold)
    false_positive = replace(decision, manual_threshold=threshold).false_positive
    satisfied = false_positive <= alpha
    c.metric("Actual false-positive rate", f"{false_positive:.2%}")

    _, reset, status = st.columns(3)
    reset.button("Reset to automatic threshold", on_click=reset_threshold,
                 disabled=threshold == auto, width="stretch")
    status_text = "Satisfied" if satisfied else "Unsatisfied"
    status.html(f'<div class="detection-threshold-status {status_text.lower()}" '
                f'role="status">{status_text}</div>')

    notice = st.empty()
    readout, schematic = st.columns(2, gap="medium")
    row = readout.container(horizontal=True, vertical_alignment="center", gap="small")
    row.markdown("Detection limit")
    update = row.button("Update", disabled=not satisfied, type="primary")
    result_key = "rbs.detection.result"
    current = (inputs, threshold)
    if inputs_changed or update or result_key not in st.session_state:
        st.session_state[result_key] = (current, detect(*current))
    (applied_inputs, applied_threshold), (limit, amounts, powers) = st.session_state[result_key]
    applied_element = applied_inputs[0]
    applied_beta = applied_inputs[-1]
    notice_key = ("detection-notice-visible" if current != (applied_inputs, applied_threshold)
                  else "detection-notice-hidden")
    with notice.container(key=notice_key):
        st.info("Threshold changed. Results still use the last applied threshold.")
    nm = None
    if limit is None:
        readout.warning("No crossing was found within the search range up to 10¹⁷ atoms/cm².")
    else:
        readout.metric("Detection limit", f"{limit:.5g} atoms/cm²", label_visibility="collapsed")
        nm = FilmDetection.equivalent_nm(limit, I.atomic_density({applied_element: 1.0}))
        readout.caption(f"Target power {1-applied_beta:.1%}. Bulk-density equivalent thickness: {nm:.4g} nm.")
    readout.caption(f"Results shown for {applied_element}, threshold = {applied_threshold} counts.")
    with schematic:
        st.markdown("**Sample cross-section**")
        st.caption("Exposed surface at top")
        sample_cross_section(applied_element, nm, applied_inputs[4])
        st.caption("Layer thicknesses are not drawn to scale.")
    table = pd.DataFrame({"areal_density_atoms_cm2": amounts, "detection_probability": powers})
    x_field = "areal_density_atoms_cm2"
    y_field = "detection_probability"
    plot_data = table.assign(series="curve", label="")
    if limit is not None:
        power = 1 - applied_beta
        label = f"Detection limit ({limit:.5g} atoms/cm², {power:.1%})"
        annotations = pd.DataFrame([
            (limit, 0.0, "vertical", ""),
            (limit, power, "vertical", ""),
            (0.0, power, "horizontal", ""),
            (limit, power, "horizontal", ""),
            (limit, power, "crossing", label),
        ], columns=[x_field, y_field, "series", "label"])
        plot_data = pd.concat([plot_data, annotations], ignore_index=True)

    chart = alt.Chart(plot_data).encode(
        x=alt.X(f"{x_field}:Q", title="Areal density (atoms/cm²)", axis=alt.Axis(format=".1e")),
        y=alt.Y(f"{y_field}:Q", title="Detection probability", scale=alt.Scale(domain=[0, 1])),
    )
    curve = chart.transform_filter(alt.datum.series == "curve").mark_line().encode(
        tooltip=[
            alt.Tooltip(f"{x_field}:Q", title="Areal density (atoms/cm²)", format=".1e"),
            alt.Tooltip(f"{y_field}:Q", title="Detection probability", format=".2%"),
        ],
    )
    if limit is not None:
        guides = chart.transform_filter(
            alt.FieldOneOfPredicate(field="series", oneOf=["vertical", "horizontal"])
        ).mark_line(color="#b52f42", strokeDash=[5, 4]).encode(detail="series:N")
        crossing = chart.transform_filter(alt.datum.series == "crossing")
        point = crossing.mark_circle(color="#b52f42", opacity=1, size=95).encode(tooltip="label:N")
        caption = crossing.mark_text(
            align="right", baseline="top", dx=-10, dy=8, color="#b52f42", fontSize=13
        ).encode(text="label:N")
        curve = curve + guides + point + caption
    st.altair_chart(curve, width="stretch")
    st.download_button("Download power curve CSV", table.to_csv(index=False), "detection_power.csv", "text/csv")


def physical_model():
    st.subheader("Physical model")
    st.write(
        "The solver predicts spectra for blank Si and for Si with different amounts of a pure "
        "surface film. It applies Gaussian detector broadening, adds a known per-channel background "
        "and sums the expected counts in a fixed energy window. The blank spectrum sets the "
        "detection threshold. The film spectrum then determines the probability of crossing it."
    )

    st.subheader("Core formulas")
    st.markdown("**Expected counts in the energy window**")
    st.latex(r"\mu_i(N)=s_i^{\mathrm{broad}}(N)+b_i,\qquad "
             r"B=\sum_{i\in W}\mu_i(0),\qquad \lambda(N)=\sum_{i\in W}\mu_i(N)")
    st.write(
        "N is film areal density in atoms/cm². W is the energy window in keV, including channels "
        "whose centres lie on its endpoints. The additional background bᵢ is in counts per output "
        "channel. B is the blank mean and λ is the mean with film, both in counts."
    )

    st.markdown("**Poisson threshold and detection probability**")
    st.latex(r"k=\min\{n\geq 1:\Pr(X\geq n\mid X\sim\operatorname{Poisson}(B))\leq\alpha\}")
    st.latex(r"\mathrm{Power}(N)=\Pr(X\geq k\mid X\sim\operatorname{Poisson}(\lambda(N)))")
    st.write(
        "X is the total count in the window for one measurement. A result at or above k is "
        "called detected. The false-positive cap is α. The target detection probability is "
        "1 − β, where β is the target false-negative probability at the limit."
    )

    st.markdown("**Areal-density limit and equivalent thickness**")
    st.latex(r"\mathrm{Power}(N_{\mathrm{DL}})=1-\beta,\qquad "
             r"t_{\mathrm{eq}}=10^7\,\frac{N_{\mathrm{DL}}}{n_{\mathrm{bulk}}}")
    st.write(
        "The algorithm scans increasing film amounts and refines the first sampled crossing. "
        "It reports when the finite search range contains no crossing. Bulk atomic density "
        "is in atoms/cm³ and the equivalent thickness is in nm."
    )

    st.subheader("Measurement parameters and assumptions")
    st.markdown(
        "- The beam energy, angles, dose and detector FWHM determine the expected spectrum. "
        "FWHM affects the fraction of the signal inside the window.\n"
        "- The blank is target-free Si. The energy window is selected before making the "
        "decision, and channels are modelled as independent Poisson counts.\n"
        "- The background is known and flat. Background estimated from measurements "
        "requires accounting for estimation uncertainty and possible drift.\n"
        "- The forward page’s L’Ecuyer switch applies only to forward simulation. "
        "Thickness here is an equivalent value based on bulk atomic density."
    )

def show_blank_window_example():
    st.subheader("Worked example: measured bare Si reference")
    st.caption("Published RBS conditions: 1.6 MeV He⁺, 165° scattering angle, "
               "20 keV detector resolution.")
    figure = Path(__file__).resolve().parents[2] / "docs" / "figures" / "kalas2020_bare_si_reference.png"
    spectrum, explanation = st.columns(2, gap="medium")
    spectrum.image(str(figure), width="stretch")
    spectrum.caption("Kalas et al. (2020), Figure 13(a), cropped to the RBS panel. "
               "[Article](https://doi.org/10.1038/s41598-020-74881-5) · "
               "[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)")
    explanation.markdown(
        "- **Axes.** The horizontal axis is the detector channel number. Energy calibration "
        "maps each channel to keV. The vertical axis shows the yield in counts.\n"
        "- **Bare Si (+).** The measured reference has appreciable counts below the Si edge "
        "and drops near that edge. The other markers show measurements of SiGe films at "
        "different positions. The red lines are simulations.\n"
        "- **Detection limit.** The blank mean B sums the expected blank counts inside the "
        "chosen window. A window on the Si plateau includes more blank counts than a window "
        "near the Ge feature, where the bare Si reference is low. With the same target "
        "response and error criteria, a higher blank mean generally requires more target "
        "signal to reach the desired detection probability."
    )
    st.info("The published plot illustrates window selection. Quantitative analysis requires "
            "independent per-channel blank counts and matching acquisition conditions. "
            "Calculation uses the selected simulated background model.")


st.title("Detection limit")
model_input, model_notes = st.tabs(["Calculation", "Physical model"])
with model_input:
    detection()
with model_notes:
    notes, figures = st.columns([3, 2], gap="large")
    with notes:
        physical_model()
    with figures:
        st.subheader("Resolution and detection limit")
        st.caption("Saved Au/Si analysis at fixed settings.")
        path = Path(__file__).resolve().parents[2] / "docs" / "figures" / "instrument_resolution.png"
        with Image.open(path) as figure:
            # Split the saved two-panel figure at the gutter between the axes.
            gutter = round(figure.width * 0.507)
            spectrum = figure.crop((0, 0, gutter, figure.height))
            limit_curve = figure.crop((gutter, 0, figure.width, figure.height))
        st.image(spectrum, caption="Au spectrum: 20 nm film at 10 µC.", width="stretch")
        st.image(limit_curve, caption="Au detection limit: 0.10 µC, fixed window and background.",
                 width="stretch")
    show_blank_window_example()
