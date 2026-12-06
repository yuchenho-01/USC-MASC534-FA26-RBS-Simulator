"""
validate_composition.py -- Objective 3 validation on simulated spectra (Member 2).

  ID   element identification from surface-edge energies for 10 nm films of 7 metals,
       and the mass resolution dM (one detector FWHM) versus target mass
  AL   Au_xAg_(1-x) alloy films (separated peaks): area ratio vs full-spectrum fit, x = 0.1 ... 0.9
  OX   TiO_1.9 films on Si (O signal on top of the Si substrate signal): area ratio with a straight
       background vs full-spectrum fit, film thickness 10 ... 80 nm; effect of gas- vs solid-phase
       O stopping

usage: python validate_composition.py [ID AL OX]    -> docs/results/composition_*.csv
"""
import csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rbs_inverse as I
import rbs_sim as R

OUT = os.path.join(HERE, "..", "docs", "results")
SETUP = I.Setup(E0_keV=2000.0, theta_deg=170.0, alpha_deg=0.0, psr=I.psr_from_charge(10, 5), fwhm_keV=15.0)
E = np.arange(300.0, 2100.0, 2.0)
SUB = ({"Si": 1.0}, 12000.0)
W = SETUP.fwhm_keV


def write(name, rows):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", name, len(rows), "rows")


def study_ID():
    rows = []
    for k, el in enumerate(["Ti", "Cr", "Fe", "Cu", "Ag", "Pt", "Au"]):
        Nt = R.ATOM_DENSITY[el] * 10e-7 / 1e15                     # 10 nm film
        y = I.synthetic_spectrum([({el: 1.0}, Nt), SUB], SETUP, E, seed=300 + k)
        top = I.find_edges(E, y, W)[0]
        E_s, how = I.surface_edge(E, y, (top["E_edge"] - 8 * W, SETUP.E0_keV + 3 * W), W)
        ident = I.identify_element(E_s, SETUP, I.COMMON_FILM_ELEMENTS, sigma_E_keV=3.0)
        rows.append({"element": el, "mass_true": I.mass(el), "E_true": I.K(el, SETUP) * SETUP.E0_keV,
                     "E_edge": E_s, "edge_method": how, "mass_est": ident["mass"], "sigma_mass": ident["sigma_mass"],
                     "candidates": " ".join(m[0] for m in ident["matches"]),
                     "dM_one_fwhm": I.mass_resolution(el, SETUP)})
    write("composition_ID.csv", rows)
    curve = [{"mass": m, "dM_one_fwhm": dm} for m, dm in
             ((m, _dM(m)) for m in np.linspace(10, 210, 101))]
    write("composition_ID_curve.csv", curve)


def _dM(M2, h=0.01):
    dKdM = (float(R.kinematic_factor(R.M_HE, M2 + h, SETUP.theta_deg))
            - float(R.kinematic_factor(R.M_HE, M2 - h, SETUP.theta_deg))) / (2 * h)
    return SETUP.fwhm_keV / (SETUP.E0_keV * dKdM)


def study_AL(n_rep=6):
    rows = []
    Nt = 5.87e22 * 25e-7 / 1e15
    for x in (0.1, 0.3, 0.5, 0.7, 0.9):
        truth = [({"Au": x, "Ag": 1 - x}, Nt), SUB]
        mu = I.model_spectrum(truth, SETUP, E)
        for k in range(n_rep):
            y = I.poisson_sample(mu, seed=int(4000 + 100 * x) + k)
            e_au, e_ag = I.K("Au", SETUP) * SETUP.E0_keV, I.K("Ag", SETUP) * SETUP.E0_keV
            m = (E > e_ag) & (E < e_au)
            split = float(E[m][np.argmin(np.convolve(y, np.ones(5) / 5, "same")[m])])
            A_au = y[(E >= split) & (E <= SETUP.E0_keV + 3 * W)].sum()
            A_ag = y[(E >= 1200) & (E < split)].sum()
            r, dr = I.atomic_ratio_from_areas(A_au, A_ag, "Au", "Ag", SETUP)
            f = I.fit_spectrum(E, y, [({"Au": 0.5, "Ag": 0.5}, Nt * 0.9), SUB], SETUP,
                               ["Nt:0", "x:0:Au", "offset"], (900, SETUP.E0_keV + 3 * W))
            rows.append({"x_true": x, "rep": k, "x_area": r / (1 + r), "dx_area": dr / (1 + r) ** 2,
                         "x_fit": f.value("x:0:Au"), "dx_fit": f.error("x:0:Au")})
        print("AL", x, flush=True)
    write("composition_AL.csv", rows)


def oxide_area_ratio(y, st):
    """O/Ti from the areas: Ti peak above the (shifted) Si edge, O peak above a straight background."""
    e_O = I.K("O", st) * st.E0_keV
    lo_bg = (E > e_O - 6 * W) & (E < e_O - 4.5 * W)
    hi_bg = (E > e_O + 1.5 * W) & (E < e_O + 3 * W)
    pk = (E >= e_O - 4.5 * W) & (E <= e_O + 1.5 * W)
    p = np.polyfit(np.r_[E[lo_bg], E[hi_bg]], np.r_[y[lo_bg], y[hi_bg]], 1)
    A_O = float((y[pk] - np.polyval(p, E[pk])).sum())
    A_Ti = float(y[(E >= 1200) & (E <= st.E0_keV + 3 * W)].sum())
    return (A_O / I.sigma("O", st.E0_keV, st)) / (A_Ti / I.sigma("Ti", st.E0_keV, st))


def study_OX(n_rep=5):
    rows = []
    comp = {"Ti": 1 / 2.9, "O": 1.9 / 2.9}
    for t in (10, 20, 40, 80):
        Nt = 8.7e22 * t * 1e-7 / 1e15
        truth = [(comp, Nt), SUB]
        mu = I.model_spectrum(truth, SETUP, E)
        for k in range(n_rep):
            y = I.poisson_sample(mu, seed=6000 + 10 * t + k)
            start = [({"Ti": 0.4, "O": 0.6}, Nt * 0.9), SUB]
            free = ["Nt:0", "x:0:O", "offset"]
            f = I.fit_spectrum(E, y, start, SETUP, free, (500, SETUP.E0_keV + 3 * W))
            with I.oxygen_phase("gas"):
                g = I.fit_spectrum(E, y, start, SETUP, free, (500, SETUP.E0_keV + 3 * W))
            q = lambda v: v / (1 - v)
            rows.append({"t_nm": t, "rep": k, "ratio_true": 1.9, "ratio_area": oxide_area_ratio(y, SETUP),
                         "ratio_fit": q(f.value("x:0:O")), "dratio_fit": f.error("x:0:O") / (1 - f.value("x:0:O")) ** 2,
                         "ratio_fit_gasO": q(g.value("x:0:O")), "Nt_true": Nt, "Nt_fit": f.value("Nt:0"),
                         "Nt_fit_gasO": g.value("Nt:0")})
        print("OX", t, flush=True)
    write("composition_OX.csv", rows)


if __name__ == "__main__":
    for name in sys.argv[1:] or ["ID", "AL", "OX"]:
        globals()["study_" + name]()
