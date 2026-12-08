"""
artifact_screening.py -- Artifact: electron screening of the Rutherford cross section  (Yuchen / Member 1)

rbs_sim's default cross section is pure Rutherford (point nuclei). Electron clouds screen the nuclear charge and
REDUCE the cross section at low energy / high Z2. Simplified model used here (L'Ecuyer et al., 1979):

    sigma / sigma_Rutherford = 1 - 0.049 * Z1 * Z2^(4/3) / E_cm[keV]          (valid for 90-180 deg)

Run from the folder that contains rbs_sim.py (the updated version with the `screening` option):
    python3 artifact_screening.py
    python3 artifact_screening.py --thickness 50
Answers: (1) how the spectrum changes, (2) the wrong interpretation it can cause, (3) how large the change is.
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import rbs_sim as R

HERE = os.path.dirname(os.path.abspath(__file__))


def F(E_keV, sym):
    Z2, M2, _ = R.ELEMENTS[sym]
    return R.screening_factor_lecuyer(np.asarray(E_keV, float) * 1e3, R.Z_HE, R.M_HE, Z2, M2)


def film(sym, t_nm, E0, theta, screening):
    layers = [R.Layer({sym: 1.0}, t_nm, R.ATOM_DENSITY[sym]), R.Layer({"Si": 1.0}, 500, R.ATOM_DENSITY["Si"])]
    return R.simulate(E0, theta, layers, bin_keV=1.0, screening=screening)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--thickness", type=float, default=20.0, help="Au film thickness, nm")
    a = ap.parse_args()

    loaded = R.load_astar_folder()
    print("Stopping power:", ("ASTAR for " + ", ".join(loaded)) if loaded else "Bethe placeholder (yield ratios are barely affected)")

    print("\nScreening factor F = sigma/sigma_Rutherford for He (L'Ecuyer), theta = 90-180 deg")
    els = ["O", "Si", "Cu", "Ag", "Au"]
    print("%10s" % "E (MeV)" + "".join("%9s" % e for e in els))
    for e in (0.5, 1.0, 1.7, 2.0, 3.0):
        print("%10.1f" % e + "".join("%9.4f" % float(F(e * 1e3, s)) for s in els))

    print("\n%.0f nm Au on Si: effect of ignoring screening (yield from a film is proportional to cross section x areal density)" % a.thickness)
    print("%8s %7s %16s %24s" % ("E0 (keV)", "theta", "Au yield ratio", "areal density overestimated by"))
    scan_E = np.arange(500.0, 3001.0, 250.0)
    ratios = []
    for e0 in scan_E:
        y0 = film("Au", a.thickness, e0, 170.0, None)["by_element"]["Au"].sum()
        ys = film("Au", a.thickness, e0, 170.0, "lecuyer")["by_element"]["Au"].sum()
        ratios.append(ys / y0)
    for e0, th in ((500.0, 170.0), (1000.0, 170.0), (1700.0, 165.0), (2000.0, 170.0)):
        y0 = film("Au", a.thickness, e0, th, None)["by_element"]["Au"].sum()
        ys = film("Au", a.thickness, e0, th, "lecuyer")["by_element"]["Au"].sum()
        print("%8.0f %7.0f %16.4f %23.1f %%" % (e0, th, ys / y0, 100 * (y0 / ys - 1)))
    print("Spectrum SHAPE and edge positions are unchanged: screening is an energy-dependent scale factor on the yield only.")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    e = np.linspace(0.3, 3.0, 200)
    for s in els:
        ax[0].plot(e, F(e * 1e3, s), label=s)
    ax[0].set_xlabel("He energy (MeV)")
    ax[0].set_ylabel(r"$\sigma/\sigma_R$ (L'Ecuyer)")
    ax[0].set_title("(a) screening factor")
    ax[0].legend()
    ax[1].plot(scan_E / 1e3, ratios, "o-")
    ax[1].set_xlabel("Beam energy E0 (MeV)")
    ax[1].set_ylabel("Au yield, screened / unscreened")
    ax[1].set_title("(b) %.0f nm Au on Si, 170 deg" % a.thickness)
    for sc, lab in ((None, "pure Rutherford"), ("lecuyer", "with screening (L'Ecuyer)")):
        r = film("Au", a.thickness, 1000.0, 170.0, sc)
        ax[2].plot(r["E_keV"], r["counts"], label=lab, lw=1.3)
    ax[2].set_xlim(500, 1000)
    ax[2].set_xlabel("Detected energy (keV)")
    ax[2].set_ylabel("Counts / keV channel")
    ax[2].set_title("(c) E0 = 1 MeV, Au signal")
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    out = os.path.join(HERE, "artifact_screening.png")
    fig.savefig(out, dpi=150)
    print("saved", out)


if __name__ == "__main__":
    main()
