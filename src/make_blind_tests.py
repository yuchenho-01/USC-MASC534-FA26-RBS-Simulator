"""
make_blind_tests.py -- generate the blind test spectra for Objectives 2 and 3 (Member 2).

Each spectrum is made with the forward model + detector resolution + Poisson noise, but with hidden
"true" experimental conditions that differ slightly from what the analyst is told (dose, detector
resolution, energy calibration, stopping power). This avoids the inverse crime of fitting a
spectrum with exactly the model that generated it. The analyst's information goes into the CSV
header; the hidden truth goes into answers.json, which analyze_blind.py reads only at the end.

usage: python make_blind_tests.py      -> ../data/test_spectra/blind_*.csv and answers.json
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rbs_inverse as I
import rbs_sim as R
from spectrum_io import save_spectrum_csv

OUT = os.path.join(HERE, "..", "data", "test_spectra")
E_AXIS = np.arange(300.0, 2100.0, 2.0)               # nominal channel energies told to the analyst
NOMINAL = dict(E0_keV=2000.0, theta_deg=170.0, alpha_deg=0.0, fwhm_keV=15.0)
SUB = ({"Si": 1.0}, 12000.0)


def nt(t_nm, n_cm3):
    return n_cm3 * t_nm * 1e-7 / 1e15


TESTS = {
    # name: (layers, charge uC, hidden conditions, description given to the analyst)
    "blind_A": ([({"Au": 1.0}, nt(37.0, R.ATOM_DENSITY["Au"])), SUB], 10.0,
                dict(psr_factor=1.025, fwhm_keV=16.5, offset_keV=2.4, stopping_factor=1.03),
                "unknown single-element film on a Si substrate"),
    "blind_B": ([({"Ag": 1.0}, nt(85.0, R.ATOM_DENSITY["Ag"])), SUB], 10.0,
                dict(psr_factor=0.980, fwhm_keV=14.0, offset_keV=-1.8, stopping_factor=0.97),
                "unknown single-element film on a Si substrate"),
    "blind_C": ([({"Pt": 1.0}, nt(6.0, R.ATOM_DENSITY["Pt"])), SUB], 3.0,
                dict(psr_factor=1.010, fwhm_keV=15.5, offset_keV=1.0, stopping_factor=1.02),
                "unknown single-element film on a Si substrate (low dose)"),
    "blind_D": ([({"Au": 0.30, "Ag": 0.70}, nt(25.0, 5.87e22)), SUB], 10.0,
                dict(psr_factor=0.990, fwhm_keV=15.0, offset_keV=-2.0, stopping_factor=1.02),
                "unknown binary alloy film on a Si substrate"),
    "blind_E": ([({"Ti": 1.0 / 2.9, "O": 1.9 / 2.9}, nt(40.0, 8.7e22)), SUB], 10.0,
                dict(psr_factor=1.015, fwhm_keV=15.5, offset_keV=1.5, stopping_factor=0.98),
                "unknown oxide film on a Si substrate"),
}


def main():
    os.makedirs(OUT, exist_ok=True)
    answers = {}
    for k, (name, (layers, Q, hid, desc)) in enumerate(TESTS.items()):
        psr_nominal = I.psr_from_charge(Q, 5.0)
        true_setup = I.Setup(E0_keV=NOMINAL["E0_keV"], theta_deg=NOMINAL["theta_deg"], alpha_deg=0.0,
                             psr=psr_nominal * hid["psr_factor"], fwhm_keV=hid["fwhm_keV"])
        # the detector reports energy E_axis while the true energy is E_axis + offset
        with I.scaled_stopping(hid["stopping_factor"]):
            y = I.synthetic_spectrum(layers, true_setup, E_AXIS + hid["offset_keV"], seed=20261204 + k)
        header = (f"MASC 534 RBS blind test {name}: {desc}\n"
                  f"E0_keV = {NOMINAL['E0_keV']}\ntheta_deg = {NOMINAL['theta_deg']}\nalpha_deg = 0.0\n"
                  f"charge_uC = {Q}\nsolid_angle_msr = 5.0\ncharge_state = 1\npsr = {psr_nominal:.6e}\n"
                  f"fwhm_keV = {NOMINAL['fwhm_keV']}\nsubstrate = Si\n"
                  "energy axis from the nominal calibration (2 keV per channel)")
        save_spectrum_csv(os.path.join(OUT, f"{name}.csv"), E_AXIS, y, header)
        (film_comp, film_Nt), _ = layers
        tot = sum(film_comp.values())
        answers[name] = {"film": {s: f / tot for s, f in film_comp.items()}, "Nt_1e15": film_Nt,
                         "description": desc, "hidden": hid, "psr_true": true_setup.psr}
        print(name, {s: round(f / tot, 3) for s, f in film_comp.items()}, round(film_Nt, 2), "counts", int(y.sum()))
    answers["_note"] = ("Truth for the blind tests. Thickness [nm] = Nt*1e15/n*1e7 with n used to make them: "
                        "Au 5.90e22, Ag 5.86e22, Pt 6.62e22, AuAg 5.87e22, TiOx 8.7e22 atoms/cm^3.")
    with open(os.path.join(OUT, "answers.json"), "w", encoding="utf-8") as f:
        json.dump(answers, f, indent=2)


if __name__ == "__main__":
    main()
