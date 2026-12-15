"""Shared Streamlit sidebar controls and explicit sample-unit conversions."""
import streamlit as st

from rbs_inverse import psr_from_charge

GEOMETRY = (
    ("E0_keV", "Beam energy E₀ (keV)", 300.0, 5000.0, 2000.0, 50.0),
    ("theta_deg", "Scattering angle θ (deg)", 90.0, 179.0, 170.0, 1.0),
    ("alpha_deg", "Incidence angle α from the normal (deg)", 0.0, 80.0, 0.0, 1.0),
    ("fwhm_keV", "Detector resolution FWHM (keV)", 3.0, 60.0, 15.0, 0.5),
)


def control(widget, scope, label, default, **options):
    """Keep values even when navigation removes their widget instances."""
    saved = f"rbs.saved.{scope}.{label}"
    key = f"rbs.widget.{scope}.{label}"
    choices = options.get("options")
    value = st.session_state.get(key, st.session_state.get(saved, default))
    if choices is not None and value not in choices:
        st.session_state[key] = default
    elif key not in st.session_state:
        st.session_state[key] = value

    def store():
        st.session_state[saved] = st.session_state[key]

    return widget(label, key=key, on_change=store, **options)


def geometry(page, *, defaults=None, use_shared=True, resolution=True):
    values = []
    defaults = defaults or {}
    for name, label, lo, hi, default, step in GEOMETRY:
        if use_shared:
            # Use page-specific widget identities backed by the same shared values.
            shared = f"rbs.geometry.{name}"
            key = f"rbs.geometry.widget.{page}.{name}"
            st.session_state[key] = st.session_state.get(shared, default)

            def store(widget_key=key, shared_key=shared):
                st.session_state[shared_key] = st.session_state[widget_key]

            value = st.number_input(label, min_value=lo, max_value=hi, step=step, key=key,
                                    on_change=store, disabled=name == "fwhm_keV" and not resolution)
        else:
            value = st.number_input(label, lo, hi, float(defaults.get(name, default)), step)
        values.append(value)
    return tuple(values)


def dose(page, *, charge=10.0, angle=5.0, state=1, disabled=False):
    q = control(st.number_input, page, "Collected charge (µC)", float(charge),
                min_value=0.01, max_value=1000.0, disabled=disabled)
    omega = control(st.number_input, page, "Detector solid angle (msr)", float(angle),
                    min_value=0.1, max_value=50.0, disabled=disabled)
    z = control(st.selectbox, page, "Beam charge state", state,
                options=[1, 2], format_func=lambda x: "He⁺" if x == 1 else "He²⁺",
                disabled=disabled)
    return q, omega, z


def show_dose(q, omega, z):
    psr = psr_from_charge(q, omega, z)
    st.caption(f"Dose used: {psr:.6g} ions × sr ({'He⁺' if z == 1 else 'He²⁺'})")
    return psr


def scaled_areal_density(atoms_cm2):
    """Convert atoms/cm² to the 10¹⁵ atoms/cm² layer units of rbs_inverse."""
    return atoms_cm2 / 1e15


def areal_density(thickness_nm, density_cm3):
    """Convert thickness and volume atomic density to atoms/cm²."""
    return thickness_nm * 1e-7 * density_cm3
