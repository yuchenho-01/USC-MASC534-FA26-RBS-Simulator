"""Interactive walkthroughs of the team's saved Case A–C results."""

from pathlib import Path

import altair as alt
import pandas as pd
import streamlit as st

from spectrum_io import load_spectrum
from validate_real_data import find_pairs

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"


@st.cache_data(show_spinner=False)
def case_a_spectra():
    """Use the same HZDR spectrum inventory as the inverse page."""
    spectra = {}
    for raw, _ in find_pairs(str(ROOT / "data" / "real_hzdr")):
        name = Path(raw).name.removesuffix(".txt").removesuffix("_random")
        spectra.setdefault(name, []).append(raw)
    return spectra


def case_a():
    st.header("Case A · Fe layer and oxide cap")
    st.write("How does the assumed oxide cap affect the fitted Fe layer and total Fe?")
    st.write("HZDR sample stack, surface to substrate: Fe oxide cap (where present), "
             "electrodeposited Fe, Au, Cr, SiO₂, Si(100). Au is a buried layer in the sample.")
    caps = pd.read_csv(DOCS / "results/real_data_cap_sensitivity.csv")
    name = st.selectbox("Cap-sensitivity sample", sorted(caps["sample"].unique()), key="case_a_sample")
    rows = caps.loc[caps["sample"] == name].sort_values("cap_factor")
    fe = rows[["cap_factor", "Fe", "Fe_total"]].rename(
        columns={"Fe": "Fe layer", "Fe_total": "Total Fe (layer + cap)"})
    fe = fe.melt("cap_factor", var_name="quantity", value_name="areal_density")
    st.altair_chart(alt.Chart(fe).mark_line(point=True).encode(
        x=alt.X("cap_factor:Q", title="Fixed cap areal density / nominal value",
                scale=alt.Scale(zero=False)),
        y=alt.Y("areal_density:Q", title="Fe areal density (10¹⁵ atoms/cm²)",
                scale=alt.Scale(zero=False)),
        color=alt.Color("quantity:N", title=None),
        tooltip=["quantity:N", "cap_factor:Q", alt.Tooltip("areal_density:Q", format=".3f")],
    ), width="stretch")
    st.dataframe(rows.rename(columns={"cap_factor": "Cap multiplier", "Fe": "Fe layer",
                                    "Fe_total": "Total Fe"}),
                 hide_index=True, width="stretch")
    st.caption("Fe and Au columns use 10¹⁵ atoms/cm². The Fe₀.₄O₀.₆ cap composition is held fixed. "
               "Each multiplier scales its nominal 40 × 10¹⁵ atoms/cm² before the Fe layer is refitted. "
               "Total Fe = fitted Fe layer + 0.40 × fixed cap areal density. "
               "Source: docs/results/real_data_cap_sensitivity.csv.")
    spectra = case_a_spectra().get(name, [])
    if len(spectra) == 1:
        spectrum = load_spectrum(spectra[0])
        data = pd.DataFrame({"energy": spectrum["E_keV"], "counts": spectrum["counts"]})
        with st.expander(f"Measured spectrum for {name}"):
            st.altair_chart(alt.Chart(data).mark_line().encode(
                x=alt.X("energy:Q", title="Energy from file calibration (keV)"),
                y=alt.Y("counts:Q", title="Counts per channel"),
            ).interactive(), width="stretch")
            raw_path = Path(spectra[0]).relative_to(ROOT).as_posix()
            st.caption(f"Sample {name}. Source: {raw_path}. This trace uses the acquisition file calibration.")
    with st.expander("Fixed reference: KL_83_1 fit and residuals"):
        st.image(DOCS / "figures/fig_m2_real_example.png", width="stretch")
        st.caption("Yukai’s saved fit and residuals (docs/figures/fig_m2_real_example.png). "
                   "Inputs in data/real_hzdr/18_04_09: KL_83_1 and KL_83_1_RBS.nra. "
                   "The figure uses the energy calibration from the fit. "
                   "The sample selector updates the cap study and measured trace only.")
    st.page_link("pages/2_Thickness_and_Composition.py", label="Open the full inverse analysis")


@st.cache_data(show_spinner=False)
def case_b_table():
    """Read the valley-count rows from Member 1's archived results table."""
    source = (DOCS / "README_M1.md").read_text(encoding="utf-8")
    _, _, after = source.partition("**Table 10.**")
    table, _, _ = after.partition("1. **Effect on the spectrum.**")
    rows = []
    for line in table.splitlines():
        if not line.startswith(("| abrupt ", "| roughness ", "| diffusion ")):
            continue
        _, model, counts, _ = line.split("|")
        label = model.strip()
        rows.append((label.split()[0], label.replace("$", "").replace("\\sigma", "σ"), counts.strip()))
    return pd.DataFrame(rows, columns=["scenario", "Model", "Valley counts"])


def case_b():
    st.header("Case B · Roughness versus La diffusion")
    st.write("Compare the La–Sr valley in the saved LaAlO₃/SrTiO₃ model scenarios.")
    st.caption("Saved run: 2 MeV, incidence 60°, scattering 150°, 15 keV FWHM. "
               "Valley window: 1696–1760 keV.")
    st.image(DOCS / "artifact_caseB.png", width="stretch")
    st.caption("Member 1 simulation (docs/artifact_caseB.png). Experimental background: "
               "[Chambers et al. (2010)](https://doi.org/10.1016/j.surfrep.2010.09.001).")
    scenario = st.radio("Select the valley-count scenario", ["Abrupt", "Roughness", "Diffusion"],
                        horizontal=True, key="case_b_scenario")
    counts = case_b_table()
    st.dataframe(counts.loc[counts["scenario"] == scenario.lower(), ["Model", "Valley counts"]],
                 hide_index=True, width="stretch")
    st.caption("Source: Table 10, docs/README_M1.md. Roughness counts follow the order "
               "of the listed thickness spreads. Diffusion parameters describe assumed scenarios.")


def case_c():
    st.header("Case C · Ultrathin Au on glass and Si")
    st.write("Compare the normalized 5 s Figure 4 traces with simulated Au peak shapes.")
    st.image(DOCS / "figures/case_c_spectrum.png", width="stretch")
    st.caption("Left: digitized Figure 4 markers, relative channel number. Right: modeled "
               "response in relative keV. Both panels are peak-normalized.")
    shape = pd.read_csv(DOCS / "results/case_c_shape_metrics.csv")
    glass = shape.loc[(shape["source"] == "Uniform model") & (shape["scenario"] == "glass")]
    widths = sorted(glass["detector_fwhm_keV"].unique())
    fwhm = st.selectbox("Uniform glass model detector FWHM (keV)", widths,
                        index=widths.index(15), format_func=lambda value: f"{value:g}", key="case_c_fwhm")
    shown = shape.loc[
        (shape["source"] == "Figure 4 marker digitization")
        | (shape["source"] == "Two-thickness model")
        | ((shape["source"] == "Uniform model") & (shape["scenario"] == "Si"))
        | ((shape["source"] == "Uniform model") & (shape["scenario"] == "glass")
           & (shape["detector_fwhm_keV"] == fwhm)),
        ["source", "scenario", "energy_axis_unit", "detector_fwhm_keV",
         "peak_fwhm", "low_high_asymmetry"],
    ]
    st.dataframe(shown, hide_index=True, width="stretch")
    st.caption("The FWHM selector filters the saved metrics. The comparison figure shows fixed "
               "scenarios. Positive asymmetry means a wider low-energy half of the peak.")
    density = pd.read_csv(DOCS / "results/case_c_density.csv")
    fractions = sorted(density["fraction_of_bulk_density"].unique(), reverse=True)
    fraction = st.radio("Assumed fraction of bulk Au density", fractions,
                        format_func=lambda value: f"{value:.0%}", horizontal=True, key="case_c_density")
    st.dataframe(density.loc[density["fraction_of_bulk_density"] == fraction].rename(columns={
        "eq2_atoms_cm2": "Eq. (2) Au areal density (atoms/cm²)",
        "fraction_of_bulk_density": "Fraction of bulk density",
        "equivalent_nm": "Equivalent thickness (nm)",
    }), hide_index=True, width="stretch")
    st.caption("The equivalent thickness uses the areal density from the published growth model. "
               "The normalized trace supports shape comparison. Source: docs/liting_analysis.md.")


st.title("Case Studies")
st.write("Explore saved literature cases and model comparisons. Each case uses its own recorded settings.")
a, b, c = st.tabs(["Case A · Fe oxide cap", "Case B · Roughness and diffusion", "Case C · Ultrathin Au"])
with a:
    case_a()
with b:
    case_b()
with c:
    case_c()
