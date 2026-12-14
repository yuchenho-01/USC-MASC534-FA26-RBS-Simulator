"""Forward page for the team RBS app."""
import altair as alt
import pandas as pd
import streamlit as st

import rbs_inverse as I
import rbs_sim as R
from detector import gaussian_broaden
from rbs_controls import areal_density, control, dose, geometry, show_dose

FILMS = ("Au", "Ag", "Cu", "Ti", "Fe", "Pt")


def chart(data, y_label):
    return alt.Chart(data).mark_line().encode(
        x=alt.X("x:Q", title="Energy (keV)"),
        y=alt.Y("y:Q", title=y_label),
        color=alt.Color("series:N", title=None),
        tooltip=["series:N", alt.Tooltip("x:Q", format=".1f"), alt.Tooltip("y:Q", format=".3g")],
    ).interactive()


def forward():
    with st.sidebar:
        st.header("Sample")
        element = control(st.selectbox, "forward", "Film element", "Au", options=FILMS)
        thickness = control(st.number_input, "forward", "Film thickness (nm)", 50.0,
                            min_value=0.1, max_value=300.0)
        substrate = control(st.number_input, "forward", "Si substrate thickness (nm)", 500.0,
                            min_value=10.0, max_value=2000.0)
        st.header("Measurement")
        broaden = control(st.checkbox, "forward", "Apply detector resolution", False)
        E0, theta, alpha, fwhm = geometry("forward", resolution=broaden)
        charge, angle, z = dose("forward", state=2)
        screening = control(st.checkbox, "forward", "L’Ecuyer screening", False)
        psr = show_dose(charge, angle, z)
        st.caption("The forward engine baseline is He²⁺; the page scales its yield to the selected dose.")
    density = I.atomic_density({element: 1.0})
    st.caption(f"Film areal density: {areal_density(thickness, density):.5g} atoms/cm². Si substrate.")
    with I.m2_stopping():
        result = R.simulate(E0, theta, [
            R.Layer({element: 1.0}, thickness, density),
            R.Layer({"Si": 1.0}, substrate, R.ATOM_DENSITY["Si"]),
        ], Q_uC=charge, solid_angle_msr=angle, alpha_deg=alpha,
            screening="lecuyer" if screening else None)
    energy = result["E_keV"]
    scale = psr / (result["ions"] * result["omega_sr"])
    spectra = {name: y * scale for name, y in {"Total": result["counts"], **result["by_element"]}.items()}
    if broaden:
        spectra = {name: gaussian_broaden(energy, y, fwhm) for name, y in spectra.items()}
    data = pd.DataFrame({"energy_keV": energy, **spectra})
    total_col, film_col, substrate_col = st.columns(3)
    total_col.metric("Total expected counts", f"{data['Total'].sum():,.0f}")
    film_col.metric(f"{element} film expected counts", f"{data[element].sum():,.0f}")
    substrate_col.metric("Si substrate expected counts", f"{data['Si'].sum():,.0f}")
    st.altair_chart(chart(data.melt("energy_keV", var_name="series", value_name="y")
                         .rename(columns={"energy_keV": "x"}), "Expected counts per channel"), width="stretch")
    upload = data[["energy_keV", "Total"]].rename(columns={"Total": "counts"})
    st.download_button("Download simulated spectrum CSV", upload.to_csv(index=False),
                       "forward_spectrum.csv", "text/csv")
    st.caption("CSV is an expected spectrum, without Poisson noise. Record beam settings separately.")


def physical_model():
    st.subheader("Physical model")
    st.write(
        "The model divides a uniform film and its Si substrate into thin slabs. Helium ions lose "
        "energy on the way in and out and transfer energy to a target atom during elastic scattering. "
        "The model assigns each slab’s yield to energy channels, then sums the contributions from "
        "the film and substrate. Optional Gaussian broadening models the detector response."
    )

    st.subheader("Core formulas")
    st.markdown("**Beam dose and film areal density**")
    st.latex(r"D=N_{\mathrm{ions}}\Omega="
             r"\frac{Q_{\mu\mathrm{C}}\,10^{-6}}{ze}\,\Omega_{\mathrm{msr}}\,10^{-3},\qquad "
             r"N=n\,t_{\mathrm{nm}}\,10^{-7}")
    st.write(
        "Q is collected charge in µC, z is the beam charge state (1 for He⁺, 2 for He²⁺), "
        "e is the elementary charge and Ω is entered in msr. D is in ions × sr. "
        "The volume atomic density n is in atoms/cm³, thickness t in nm and N in atoms/cm²."
    )

    st.markdown("**Scattering and energy loss**")
    st.latex(r"E_{\mathrm{det}}=K(E_0-\Delta E_{\mathrm{in}})-\Delta E_{\mathrm{out}},\qquad "
             r"\Delta E_{\mathrm{slab}}\simeq\varepsilon(E_{\mathrm{mid}})\frac{\Delta N}{\cos\phi}")
    st.latex(r"K=\left[\frac{\sqrt{M_2^2-(M_1\sin\theta)^2}+M_1\cos\theta}{M_1+M_2}\right]^2")
    st.write(
        "E₀ is the incident energy, K is the fraction of energy retained at the collision, "
        "M₁ and M₂ are the projectile and target masses, and θ is the laboratory scattering angle. "
        "The stopping cross section ε is in eV·cm²/atom. ΔN is the slab areal density and "
        "φ is the path angle from the surface normal. The code evaluates ε at the estimated "
        "midpoint energy of each slab."
    )

    st.markdown("**Scattering yield and optional screening**")
    st.latex(r"A_j\simeq D\,\frac{\Delta N_j}{\cos\alpha_{\mathrm{inc}}}"
             r"\left.\frac{\mathrm d\sigma}{\mathrm d\Omega}\right|_{E_j,\theta},\qquad "
             r"F_{\mathrm{scr}}=1-\frac{0.049\,Z_1Z_2^{4/3}}{E_{\mathrm{CM}}\,(\mathrm{keV})}")
    st.write(
        "For a pure slab, Aⱼ is its expected yield and dσ/dΩ is the Rutherford differential "
        "cross section in cm²/sr at slab energy Eⱼ. The incident angle α is measured from the "
        "surface normal. If L’Ecuyer screening is enabled, the solver multiplies the cross "
        "section by Fscr. Z₁ and Z₂ are nuclear atomic numbers, and ECM is the centre-of-mass "
        "energy entered numerically in keV."
    )

    st.markdown("**Detector broadening**")
    st.latex(r"\sigma_E=\frac{\mathrm{FWHM}}{2\sqrt{2\ln 2}},\qquad "
             r"s_i^{\mathrm{broad}}=\sum_j w_j s_{i-j}")
    st.write(
        "FWHM and the Gaussian standard deviation σE are in keV. The weights wⱼ are normalized "
        "on the model energy grid. The count metrics sum the displayed channels."
    )

    st.subheader("Assumptions")
    st.markdown(
        "- Flat layers, a uniform pure film on Si and single elastic scattering.\n"
        "- Energy losses use the stopping powers provided by the solver.\n"
        "- The L’Ecuyer correction is optional and off by default.\n"
        "- Broadening uses one FWHM for the spectrum. The plotted values are expected counts."
    )

st.title("Forward RBS spectrum")
model_input, model_notes = st.tabs(["Simulation", "Physical model"])
with model_input:
    forward()
with model_notes:
    physical_model()
