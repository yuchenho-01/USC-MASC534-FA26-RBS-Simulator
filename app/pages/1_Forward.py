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
    st.title("Forward RBS spectrum")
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
    st.metric("Total expected counts", f"{spectra['Total'].sum():,.0f}")
    st.altair_chart(chart(data.melt("energy_keV", var_name="series", value_name="y")
                         .rename(columns={"energy_keV": "x"}), "Expected counts per channel"), width="stretch")
    upload = data[["energy_keV", "Total"]].rename(columns={"Total": "counts"})
    st.download_button("Download simulated spectrum CSV", upload.to_csv(index=False),
                       "forward_spectrum.csv", "text/csv")
    st.caption("CSV is an expected spectrum, without Poisson noise. Record beam settings separately.")


forward()
