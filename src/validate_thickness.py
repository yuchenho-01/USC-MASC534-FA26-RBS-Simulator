"""
validate_thickness.py -- Objective 2 validation on simulated spectra (Member 2).

Spectra come from Member 1's forward model + detector resolution + Poisson noise. Four studies:
  A  method comparison vs film thickness (width / area / full-spectrum fit)
  B  counting statistics: precision vs dose
  C  detector resolution: width method vs fit, and a mis-specified resolution
  D  stopping power: data generated with stopping x0.95 / x1.05, analysed with the tabulated values
Film density (study E) is a pure conversion t = Nt/n and is handled analytically in the README.

usage: python validate_thickness.py [A B C D]     -> docs/results/thickness_*.csv
"""
import csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rbs_inverse as I
import rbs_sim as R

OUT = os.path.join(HERE, "..", "docs", "results")
SETUP = I.Setup(E0_keV=2000.0, theta_deg=170.0, alpha_deg=0.0, psr=I.psr_from_charge(10, 5), fwhm_keV=15.0)
E = np.arange(300.0, 2100.0, 2.0)                 # 2 keV channels
SUB = ({"Si": 1.0}, 12000.0)
N_AU = R.ATOM_DENSITY["Au"]
FILM_WINDOW = (1200.0, 2050.0)                    # Au signal, above the Si edge (1131 keV)
FIT_WINDOW = (900.0, 2050.0)


def au(t_nm):
    return [({"Au": 1.0}, N_AU * t_nm * 1e-7 / 1e15), SUB]


scaled_stopping = I.scaled_stopping      # kept here for the scripts that import it


def analyse(y, setup, Nt_guess, free=("Nt:0", "offset")):
    """Width, area and fit estimates of the Au areal density from one spectrum."""
    ed = I.signal_edges(E, y, FILM_WINDOW)
    try:
        Nt_w = I.areal_density_from_width(ed["width"], {"Au": 1.0}, setup)
    except ValueError:
        Nt_w = np.nan
    Nt_a = I.areal_density_from_area(ed["area"], "Au", {"Au": 1.0}, setup)
    sample = [({"Au": 1.0}, Nt_guess), SUB]
    f = I.fit_spectrum(E, y, sample, setup, list(free), FIT_WINDOW)
    return {"width": Nt_w, "area": Nt_a, "fit": f.value("Nt:0"), "fit_err": f.error("Nt:0"),
            "measured_width": ed["width"]}


def write(name, rows):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", name, len(rows), "rows")


def study_A(n_rep=12):
    rows = []
    for t in (2, 5, 10, 20, 50, 100, 200):
        truth = au(t)
        Nt = truth[0][1]
        mu = I.model_spectrum(truth, SETUP, E)
        true_width = I.width_of_film(Nt, {"Au": 1.0}, SETUP)
        for k in range(n_rep):
            y = I.poisson_sample(mu, seed=1000 * t + k)
            r = analyse(y, SETUP, Nt * 0.8)
            rows.append({"t_nm": t, "Nt_true": Nt, "rep": k, "true_width_keV": true_width, **r})
        print("A", t, "nm done", flush=True)
    write("thickness_A_methods.csv", rows)


def study_B(n_rep=12):
    rows, t = [], 20
    truth = au(t)
    Nt = truth[0][1]
    for dose in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0):
        st = I.Setup(**{**SETUP.__dict__, "psr": SETUP.psr * dose})
        mu = I.model_spectrum(truth, st, E)
        peak = float(mu[(E > FILM_WINDOW[0])].sum())
        for k in range(n_rep):
            y = I.poisson_sample(mu, seed=int(7000 + 100 * dose * 100) + k)
            r = analyse(y, st, Nt * 0.8)
            rows.append({"dose_factor": dose, "peak_counts": peak, "Nt_true": Nt, "rep": k, **r})
        print("B", dose, "done", flush=True)
    write("thickness_B_dose.csv", rows)


def study_C(n_rep=8):
    rows, t = [], 20
    truth = au(t)
    Nt = truth[0][1]
    for fwhm in (8.0, 12.0, 15.0, 20.0, 30.0, 40.0):
        st_true = I.Setup(**{**SETUP.__dict__, "fwhm_keV": fwhm})
        mu = I.model_spectrum(truth, st_true, E)
        for k in range(n_rep):
            y = I.poisson_sample(mu, seed=int(9000 + 10 * fwhm) + k)
            r = analyse(y, st_true, Nt * 0.8)                         # resolution known
            f_wrong = I.fit_spectrum(E, y, [({"Au": 1.0}, Nt * 0.8), SUB], SETUP, ["Nt:0", "offset"],
                                     FIT_WINDOW)                     # analyst assumes 15 keV
            f_free = I.fit_spectrum(E, y, [({"Au": 1.0}, Nt * 0.8), SUB], SETUP, ["Nt:0", "offset", "fwhm"],
                                    FIT_WINDOW)                      # resolution fitted
            rows.append({"fwhm_true": fwhm, "Nt_true": Nt, "rep": k, **r,
                         "fit_assumed15": f_wrong.value("Nt:0"), "fit_fwhm_free": f_free.value("Nt:0"),
                         "fwhm_fitted": f_free.value("fwhm")})
        print("C", fwhm, "done", flush=True)
    write("thickness_C_resolution.csv", rows)


def study_D(n_rep=6):
    rows, t = [], 50
    truth = au(t)
    Nt = truth[0][1]
    for s in (0.95, 1.0, 1.05):
        with scaled_stopping(s):
            mu = I.model_spectrum(truth, SETUP, E)
        for k in range(n_rep):
            y = I.poisson_sample(mu, seed=int(11000 + 100 * s) + k)
            r = analyse(y, SETUP, Nt * 0.8)                           # dose known
            f_psr = I.fit_spectrum(E, y, [({"Au": 1.0}, Nt * 0.8), SUB], I.Setup(**{**SETUP.__dict__, "psr": SETUP.psr * 1.2}),
                                   ["Nt:0", "psr", "offset"], FIT_WINDOW)   # dose from the Si substrate
            rows.append({"stopping_factor": s, "Nt_true": Nt, "rep": k, **r,
                         "fit_psr_free": f_psr.value("Nt:0"), "psr_ratio": f_psr.value("psr") / SETUP.psr})
        print("D", s, "done", flush=True)
    write("thickness_D_stopping.csv", rows)


if __name__ == "__main__":
    todo = sys.argv[1:] or ["A", "B", "C", "D"]
    for name in todo:
        globals()["study_" + name]()
