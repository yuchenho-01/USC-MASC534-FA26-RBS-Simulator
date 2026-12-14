"""Detection-limit page for the team RBS app."""
import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

import rbs_inverse as I
from detection_limit import FilmDetection
from rbs_controls import control, dose, geometry, scaled_areal_density, show_dose

FILMS = ("Au", "Ag", "Cu", "Ti", "Fe", "Pt")


@st.cache_data(show_spinner=False)
def detect(element, inputs, window, background, alpha, beta):
    setup = I.Setup(*inputs)
    energy = np.arange(300.0, max(2100.0, setup.E0_keV + 100.0), 2.0)
    model = FilmDetection(element, [({"Si": 1.0}, scaled_areal_density(1.2e19))],
                          setup, energy, window, background, alpha, beta)
    limit = model.limit()
    decision = model.decision
    points = np.linspace(0, min(1e17, 2 * limit) if limit is not None else 1e17, 45)
    return (limit, decision.threshold_counts, decision.background_counts, decision.false_positive,
            points, [model.probability(x) for x in points])


def detection():
    st.caption("Pure surface film on Si. Fixed-window Poisson decision with a known flat background.")
    with st.sidebar:
        st.header("Measurement")
        E0, theta, incidence, fwhm = geometry("detection")
        q, omega, z = dose("detection", charge=0.1)
        psr = show_dose(q, omega, z)
        st.header("Detection rule")
        element = control(st.selectbox, "detection", "Target element", "Au", options=FILMS)
        lo = control(st.number_input, "detection", "Window start (keV)", 1810.0, min_value=300.0)
        hi = control(st.number_input, "detection", "Window end (keV)", 1880.0, min_value=300.0)
        background = control(st.number_input, "detection", "Flat background (counts/channel)", 2.0,
                             min_value=0.0)
        alpha = control(st.number_input, "detection", "Maximum false-positive probability", 0.05,
                        min_value=0.001, max_value=0.49, step=0.01)
        beta = control(st.number_input, "detection", "False-negative probability (β)", 0.05,
                       min_value=0.001, max_value=0.49, step=0.01)
        run = st.button("Calculate detection limit", type="primary")
    args = (element, (E0, theta, incidence, psr, fwhm), (lo, hi), background, alpha, beta)
    if run:
        with st.spinner("Calculating…"):
            try:
                st.session_state["rbs.detection_result"] = (args, detect(*args))
            except ValueError as exc:
                st.session_state.pop("rbs.detection_result", None)
                st.error(str(exc))
                return
    result = st.session_state.get("rbs.detection_result")
    if result is None or result[0] != args:
        st.info("Select a target and energy window, then calculate the detection limit.")
        return
    limit, threshold, blank, false_positive, amounts, powers = result[1]
    a, b, c = st.columns(3)
    a.metric("Blank window mean", f"{blank:.3f} counts")
    b.metric("Detection threshold", f"{threshold} counts")
    c.metric("Actual false-positive rate", f"{false_positive:.2%}")
    if limit is None:
        st.warning("No crossing was found within the search range up to 10¹⁷ atoms/cm².")
    else:
        st.metric("Detection limit", f"{limit:.5g} atoms/cm²")
        nm = FilmDetection.equivalent_nm(limit, I.atomic_density({element: 1.0}))
        st.caption(f"Target power {1-beta:.1%}. Bulk-density equivalent thickness: {nm:.4g} nm.")
    table = pd.DataFrame({"areal_density_atoms_cm2": amounts, "detection_probability": powers})
    curve = alt.Chart(table).mark_line().encode(
        x=alt.X("areal_density_atoms_cm2:Q", title="Areal density (atoms/cm²)", axis=alt.Axis(format=".1e")),
        y=alt.Y("detection_probability:Q", title="Detection probability", scale=alt.Scale(domain=[0, 1])),
        tooltip=[alt.Tooltip("areal_density_atoms_cm2:Q", title="Areal density (atoms/cm²)", format=".1e"),
                 alt.Tooltip("detection_probability:Q", title="Detection probability", format=".2%")],
    )
    st.altair_chart(curve, width="stretch")
    st.download_button("Download power curve CSV", table.to_csv(index=False), "detection_power.csv", "text/csv")


def physical_model():
    st.subheader("Physical model")
    st.write(
        "The solver predicts spectra for blank Si and for Si with different amounts of a pure "
        "surface film. It applies Gaussian detector broadening, adds a known flat background "
        "and sums the expected counts in a fixed energy window. The blank spectrum sets the "
        "detection threshold. The film spectrum then determines the probability of crossing it."
    )

    st.subheader("Core formulas")
    st.markdown("**Expected counts in the energy window**")
    st.latex(r"\mu_i(N)=s_i^{\mathrm{broad}}(N)+b,\qquad "
             r"B=\sum_{i\in W}\mu_i(0),\qquad \lambda(N)=\sum_{i\in W}\mu_i(N)")
    st.write(
        "N is film areal density in atoms/cm². W is the energy window in keV, including channels "
        "whose centres lie on its endpoints. The flat background b is in counts per output "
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

st.title("Detection limit")
model_input, model_notes = st.tabs(["Calculation", "Physical model"])
with model_input:
    detection()
with model_notes:
    physical_model()
