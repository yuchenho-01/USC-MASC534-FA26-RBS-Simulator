"""
artifact_oxygen_phase.py -- Artifact: oxygen stopping power, gas vs. solid  (Yuchen / Member 1)

rbs_sim uses the ASTAR table for oxygen GAS (data/O_ASTAR.txt). Oxygen bound in an oxide is a SOLID, and its
stopping cross section is lower. Here the "solid" oxygen value is derived from the ASTAR SiO2 table with
Bragg additivity:   eps_O(solid) = ( eps_SiO2 - eps_Si ) / 2     (SiO2 = 1 Si + 2 O)

Needs in data/ :  O_ASTAR.txt, Si_ASTAR.txt, SiO2_ASTAR.txt   (NIST ASTAR, first two columns = E [MeV], electronic S/rho [MeV cm2/g])
Run from the folder that contains rbs_sim.py:
    python3 artifact_oxygen_phase.py                 # 100 nm SiO2 on Si, 2 MeV He, 170 deg
    python3 artifact_oxygen_phase.py --thickness 50 --E0 1700 --theta 165
Answers the three questions: (1) how the spectrum changes, (2) the wrong interpretation it can cause,
(3) how large the parameter change is.
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import rbs_sim as R

HERE = os.path.dirname(os.path.abspath(__file__))
NA = 6.02214076e23
M_SIO2 = R.ELEMENTS["Si"][1] + 2 * R.ELEMENTS["O"][1]
N_SIO2 = 6.62e22          # atoms/cm^3, amorphous SiO2 (2.2 g/cm^3, 3 atoms per formula unit)


def read_astar(path):
    E, S = [], []
    for line in open(path, encoding="utf-8", errors="ignore"):
        tok = line.replace(",", " ").split()
        try:
            E.append(float(tok[0]))
            S.append(float(tok[1]))
        except (ValueError, IndexError):
            continue
    if len(E) < 5:
        raise ValueError(f"{path}: fewer than 5 numeric rows")
    o = np.argsort(E)
    return np.array(E)[o], np.array(S)[o]


def solid_oxygen(scale=1.0):
    """E [MeV] and eps_O(solid) [eV cm^2 / atom] from ASTAR SiO2 minus Si, Bragg additivity.
    scale = 1: use the ASTAR-derived gas-solid difference as it is.  scale < 1 shrinks the difference towards the gas value
    (sensitivity test, e.g. 0.5 if measurements show a smaller chemical effect than the ASTAR tables imply)."""
    E, S = read_astar(os.path.join(HERE, "data", "SiO2_ASTAR.txt"))
    keep = (E >= 0.2) & (E <= 5.0)
    E, S = E[keep], S[keep]
    eps_sio2 = S * M_SIO2 / NA * 1e6                     # eV cm^2 per SiO2 formula unit
    eps_si = R.stopping_cross_section(E * 1e6, "Si")     # Si ASTAR table (already loaded)
    eps_solid = (eps_sio2 - eps_si) / 2.0
    eps_gas = R.stopping_cross_section(E * 1e6, "O")
    return E, eps_gas - scale * (eps_gas - eps_solid)


def run(use_solid, tab, t_nm, E0, theta, si_nm=500.0):
    saved = R.STOPPING_TABLES.get("O")
    try:
        if use_solid:
            R.set_stopping_table("O", tab[0] * 1e3, tab[1] / 1e-15)
        layers = [R.Layer({"Si": 1 / 3, "O": 2 / 3}, t_nm, N_SIO2),
                  R.Layer({"Si": 1.0}, si_nm, R.ATOM_DENSITY["Si"])]
        return R.simulate(E0, theta, layers, bin_keV=1.0)
    finally:
        if saved is not None:
            R.STOPPING_TABLES["O"] = saved


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--thickness", type=float, default=100.0, help="SiO2 thickness, nm")
    ap.add_argument("--E0", type=float, default=2000.0, help="He energy, keV")
    ap.add_argument("--theta", type=float, default=170.0, help="scattering angle, deg")
    ap.add_argument("--effect-scale", type=float, default=1.0,
                    help="multiply the ASTAR-derived gas-solid difference by this factor (default 1; sensitivity test, e.g. 0.5)")
    a = ap.parse_args()

    loaded = R.load_astar_folder()
    if not {"O", "Si"} <= set(loaded) or not os.path.exists(os.path.join(HERE, "data", "SiO2_ASTAR.txt")):
        raise SystemExit("Need data/O_ASTAR.txt, data/Si_ASTAR.txt and data/SiO2_ASTAR.txt next to this script.")

    Es, eps_s = solid_oxygen(a.effect_scale)
    if a.effect_scale != 1.0:
        print("NOTE: gas-solid difference scaled by %g (sensitivity test)" % a.effect_scale)
    tab = (Es, eps_s)

    print("Oxygen stopping cross section, eV/(1e15 atoms/cm2)")
    print("%8s %10s %10s %14s" % ("E (MeV)", "gas", "solid", "solid/gas"))
    for e in (0.5, 1.0, 1.5, 2.0, 2.5):
        g = float(R.stopping_cross_section(e * 1e6, "O")) / 1e-15
        s = float(np.interp(e, Es, eps_s)) / 1e-15
        print("%8.1f %10.2f %10.2f %14.3f" % (e, g, s, s / g))

    rg = run(False, tab, a.thickness, a.E0, a.theta)
    rs = run(True, tab, a.thickness, a.E0, a.theta)
    n_film = int(round(a.thickness / 1.0))
    wg = (rg["E_out_boundaries_eV"]["O"][0] - rg["E_out_boundaries_eV"]["O"][n_film]) / 1e3
    ws = (rs["E_out_boundaries_eV"]["O"][0] - rs["E_out_boundaries_eV"]["O"][n_film]) / 1e3
    si_g = rg["E_out_boundaries_eV"]["Si"][n_film] / 1e3
    si_s = rs["E_out_boundaries_eV"]["Si"][n_film] / 1e3
    yg, ys = rg["by_element"]["O"].sum(), rs["by_element"]["O"].sum()

    print("\n%.0f nm SiO2 on Si, E0 = %.0f keV, theta = %.0f deg" % (a.thickness, a.E0, a.theta))
    print("O-signal width:            gas %.2f keV   solid %.2f keV   (solid/gas = %.3f)" % (wg, ws, ws / wg))
    print("Si edge at SiO2/Si interface: gas %.1f keV  solid %.1f keV  (shift %+.1f keV)" % (si_g, si_s, si_s - si_g))
    print("O total counts:            solid/gas = %.4f" % (ys / yg))
    print("Interpreting the 'solid' spectrum with GAS data gives a thickness off by %+.1f %%" % (100 * (ws / wg - 1)))

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    e = np.linspace(0.3, 3.0, 200)
    ax[0].plot(e, R.stopping_cross_section(e * 1e6, "O") / 1e-15, label="O gas (ASTAR O)")
    ax[0].plot(e, np.interp(e, Es, eps_s) / 1e-15, label="O solid (SiO2 - Si, Bragg)")
    ax[0].set_xlabel("He energy (MeV)")
    ax[0].set_ylabel("eV / (1e15 atoms/cm$^2$)")
    ax[0].set_title("(a) oxygen stopping cross section")
    ax[0].legend()
    for r, lab in ((rg, "gas O data (rbs_sim default)"), (rs, "solid O data")):
        ax[1].plot(r["E_keV"], r["counts"], label=lab, lw=1.2)
    ax[1].set_xlim(400, 1250)
    ax[1].set_xlabel("Detected energy (keV)")
    ax[1].set_ylabel("Counts / keV channel")
    ax[1].set_title("(b) %.0f nm SiO$_2$ on Si" % a.thickness)
    ax[1].legend(fontsize=8)
    ax[2].plot(rs["E_keV"], rs["counts"] - rg["counts"], "k", lw=1)
    ax[2].axhline(0, color="gray", lw=0.5)
    ax[2].set_xlim(400, 1250)
    ax[2].set_xlabel("Detected energy (keV)")
    ax[2].set_ylabel("solid - gas (counts / keV)")
    ax[2].set_title("(c) difference")
    fig.tight_layout()
    out = os.path.join(HERE, "artifact_oxygen_phase.png" if a.effect_scale == 1.0 else "artifact_oxygen_phase_scale%g.png" % a.effect_scale)
    fig.savefig(out, dpi=150)
    print("saved", out)


if __name__ == "__main__":
    main()
