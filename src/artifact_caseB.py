"""
artifact_caseB.py -- Case B: LaAlO3/SrTiO3 (LAO/STO).  Can ROUGHNESS fake a "La diffusion" signal?   (Yuchen / Member 1)

Background (Chambers et al., Surf. Sci. Rep. 65, 317 (2010), arXiv:1006.1378, Sec. 3.1):
  RBS of 25 u.c. LAO on STO (2 MeV He+, e.g. 60 deg incidence / 150 deg scattering) shows counts in the valley between
  the La and Sr signals. They interpret it as a La tail diffusing ~50-100 nm into STO. Question here: could a rough
  film produce the same valley counts?

Models (all single scattering, laterally uniform patches, Bragg additivity -- the same engine as rbs_sim.py):
  abrupt   : 25 u.c. LAO (flat) on STO
  rough    : same mean thickness, thickness spread sigma (in u.c.); spectrum = weighted sum of flat-film spectra
  diffusion: a fraction f of the La swaps with Sr, forming an exponential La tail (decay length L) in STO
All spectra are convolved with a Gaussian detector resolution (FWHM, default 15 keV).

Run from the folder that contains rbs_sim.py (and data/ with the ASTAR files):
    python3 artifact_caseB.py
    python3 artifact_caseB.py --E0 3000          # 3 MeV
    python3 artifact_caseB.py --geometry 7       # 7 deg incidence / 96 deg scattering
    python3 artifact_caseB.py --fwhm 12 --Q 20
Writes artifact_caseB.png next to this script.
Answers: (1) how the spectrum changes, (2) the wrong interpretation, (3) how large the effect is.

Approximations to state in the report:
  * ASTAR has no La or Sr table. Their He stopping is interpolated in Z (log-linear) from neighbouring ASTAR elements
    (Sr from Cu/Ag, La from Ag/Au); Al, if no table is present, uses the Bethe placeholder. The script also reports how
    much the conclusion changes if the La and Sr stopping is changed by +-10 %.
  * Plural scattering, straggling beyond the Gaussian resolution, and pile-up are not modelled.
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import rbs_sim as R

HERE = os.path.dirname(os.path.abspath(__file__))

# ---- material constants (verify against the literature) ----
A_LAO, A_STO = 0.379, 0.3905                 # lattice parameters [nm]
N_LAO = 5 / (A_LAO * 1e-7) ** 3              # atoms/cm^3 (5 atoms per pseudocubic cell)
N_STO = 5 / (A_STO * 1e-7) ** 3
N_UC = 25                                    # film thickness in unit cells (Chambers Sec. 3.1)
# La, Sr are not in rbs_sim.ELEMENTS: (Z, mass [u], I [eV], ICRU 37 values -- verify)
EXTRA = {"La": (57, 138.905, 575.0), "Sr": (38, 87.62, 366.0)}


def setup_stopping(scale_La=1.0, scale_Sr=1.0):
    """Register La/Sr, load ASTAR, build La/Sr stopping by interpolation in Z. Returns a text note."""
    R.ELEMENTS.update(EXTRA)
    loaded = R.load_astar_folder()
    note = []
    for sym, scale, (lo, hi) in (("Sr", scale_Sr, ("Cu", "Ag")), ("La", scale_La, ("Ag", "Au"))):
        if lo in R.STOPPING_TABLES and hi in R.STOPPING_TABLES:
            (E1, e1), (E2, e2) = R.STOPPING_TABLES[lo], R.STOPPING_TABLES[hi]
            Emin, Emax = max(E1[0], E2[0]), min(E1[-1], E2[-1])
            E = np.geomspace(Emin, Emax, 120)
            l1 = np.interp(np.log(E), np.log(E1), np.log(e1))
            l2 = np.interp(np.log(E), np.log(E2), np.log(e2))
            w = (R.ELEMENTS[sym][0] - R.ELEMENTS[lo][0]) / (R.ELEMENTS[hi][0] - R.ELEMENTS[lo][0])
            R.set_stopping_table(sym, E / 1e3, np.exp((1 - w) * l1 + w * l2) * scale / 1e-15)
            note.append(f"{sym}: Z-interpolated between ASTAR {lo} and {hi}" + (f" (x{scale:g})" if scale != 1 else ""))
        else:   # no ASTAR neighbours found: tabulate the Bethe placeholder so the +-10 % test still works
            R.STOPPING_TABLES.pop(sym, None)
            E = np.geomspace(2e5, 4e6, 120)
            R.set_stopping_table(sym, E / 1e3, R.stopping_cross_section(E, sym) * scale / 1e-15)
            note.append(f"{sym}: Bethe placeholder (need data/{lo}_ASTAR.txt and data/{hi}_ASTAR.txt)")
    note.append("ASTAR loaded for: " + (", ".join(loaded) if loaded else "none"))
    return "; ".join(note)


# ---- structure builders ----
def substrate_layers(t_film, f=0.0, L=20.0, depth=150.0, step=1.0):
    """STO below the film. f = fraction of film La that swapped into STO (exponential tail, decay length L nm)."""
    if f <= 0:
        return [R.Layer({"Sr": .2, "Ti": .2, "O": .6}, depth, N_STO)]
    la_total = N_LAO * 0.2 * t_film * 1e-7                              # La atoms/cm^2 in the film
    norm = (1 - np.exp(-depth / L)) * L * 1e-7
    A = f * la_total / (N_STO * 0.2 * norm)                            # x(z) = A exp(-z/L)
    out = []
    for k in range(int(depth / step)):
        x = min(A * np.exp(-(k + 0.5) * step / L), 1.0)
        out.append(R.Layer({"La": .2 * x, "Sr": .2 * (1 - x), "Ti": .2, "O": .6}, step, N_STO))
    return out


def structure(n_uc, f=0.0, L=20.0, depth=150.0):
    t = n_uc * A_LAO
    film = R.Layer({"La": .2 * (1 - f), "Sr": .2 * f, "Al": .2, "O": .6}, t, N_LAO)
    return [film] + substrate_layers(N_UC * A_LAO, f, L, depth)


def run(layers, a, dz=0.5):
    return R.simulate(a.E0, a.theta, layers, Q_uC=a.Q, solid_angle_msr=a.msr, alpha_deg=a.alpha, dz_nm=dz, bin_keV=1.0)


def broaden(E, y, fwhm):
    s = fwhm / 2.3548
    k = np.exp(-0.5 * (np.arange(-4 * s, 4 * s + 1) / s) ** 2)
    return np.convolve(y, k / k.sum(), mode="same")


def spectrum(model, a=None, **kw):
    """Return (E_keV, counts by element dict, total) after resolution broadening."""
    if model == "rough":
        sig = kw["sigma_uc"]
        ns = np.arange(max(1, int(N_UC - 4 * sig - 1)), int(N_UC + 4 * sig + 2))
        w = np.exp(-0.5 * ((ns - N_UC) / sig) ** 2)
        w /= w.sum()
        res = [run(structure(int(n), depth=a.depth), a) for n in ns]
        by = {s: sum(wi * r["by_element"].get(s, 0) for wi, r in zip(w, res)) for s in ("La", "Sr", "Al", "Ti", "O")}
        E = res[0]["E_keV"]
    else:
        f = kw.get("f", 0.0)
        r = run(structure(N_UC, f, kw.get("L", 20.0), a.depth), a)
        by = {s: r["by_element"].get(s, 0) for s in ("La", "Sr", "Al", "Ti", "O")}
        E = r["E_keV"]
    by = {s: broaden(E, v, a.fwhm) for s, v in by.items()}
    return E, by, sum(by.values())


def valley_window(a):
    r = run(structure(N_UC, depth=a.depth), a)
    nf = max(1, int(round(N_UC * A_LAO / 0.5)))
    E_La_back = r["E_out_boundaries_eV"]["La"][nf] / 1e3
    E_Sr_front = r["E_out_boundaries_eV"]["Sr"][nf] / 1e3
    return E_Sr_front + 1.5 * a.fwhm, E_La_back - 1.5 * a.fwhm, E_La_back, E_Sr_front


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--E0", type=float, default=2000.0, help="He energy, keV")
    ap.add_argument("--geometry", type=float, default=60.0, help="incidence angle from the normal: 60 (theta 150) or 7 (theta 96)")
    ap.add_argument("--fwhm", type=float, default=15.0, help="detector resolution FWHM, keV")
    ap.add_argument("--Q", type=float, default=20.0, help="charge, uC (assumption)")
    ap.add_argument("--msr", type=float, default=5.0, help="solid angle, msr (assumption)")
    ap.add_argument("--depth", type=float, default=150.0, help="STO substrate depth simulated, nm")
    a = ap.parse_args()
    a.alpha = a.geometry
    a.theta = 150.0 if a.geometry >= 30 else 96.0

    print("Stopping power:", setup_stopping())
    lo, hi, E_La_back, E_Sr_front = valley_window(a)
    print(f"\nGeometry: E0 = {a.E0:.0f} keV, incidence {a.alpha:.0f} deg, scattering {a.theta:.0f} deg, FWHM {a.fwhm:.0f} keV")
    print(f"Flat 25 u.c. film: La back edge {E_La_back:.0f} keV, Sr front edge {E_Sr_front:.0f} keV")
    print(f"Valley window (edges +-1.5 FWHM): {lo:.0f}-{hi:.0f} keV" + ("" if hi > lo else "   <-- no valley at this resolution"))

    models = [("abrupt", dict(model="abrupt"))]
    for s in (1, 2, 3, 5, 10):
        models.append((f"rough sigma={s} u.c.", dict(model="rough", sigma_uc=s)))
    for f, L in ((0.05, 10), (0.10, 20), (0.20, 20)):
        models.append((f"diffusion f={f:.0%}, L={L} nm", dict(model="diffusion", f=f, L=L)))

    S = {}
    for name, kw in models:
        S[name] = spectrum(a=a, **kw)
    Ewin = S["abrupt"][0]
    win = (Ewin >= lo) & (Ewin <= hi) if hi > lo else np.zeros_like(Ewin, bool)
    La_peak = S["abrupt"][1]["La"].max()
    la_tot = S["abrupt"][1]["La"].sum()

    print("\n%-28s %14s %22s %18s" % ("model", "valley counts", "mean valley / La peak", "excess / sqrt(abrupt)"))
    base = S["abrupt"][2][win].sum()
    rows = []
    for name, _ in models:
        v = S[name][2][win].sum()
        rows.append((name, v))
        print("%-28s %14.0f %22.4f %18.1f" % (name, v, (v / win.sum()) / La_peak, (v - base) / np.sqrt(base + 1)))

    # ---- sensitivity to the interpolated La/Sr stopping power ----
    print("\nSensitivity of valley counts to La & Sr stopping power (diffusion f=10%, L=20 nm):")
    for sc in (0.9, 1.0, 1.1):
        setup_stopping(sc, sc)
        s_ab = spectrum("abrupt", a)[2][win].sum()
        s_df = spectrum("diffusion", a, f=0.10, L=20.0)[2][win].sum()
        s_ro = spectrum("rough", a, sigma_uc=3)[2][win].sum()
        print("  stopping x%.1f: abrupt %.0f | rough sigma=3 u.c. %.0f | diffusion %.0f" % (sc, s_ab, s_ro, s_df))
    setup_stopping()

    # ---- figure (Okabe-Ito colours) ----
    c = {"abrupt": "#000000", "rough": "#0072B2", "diff": "#D55E00"}
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)
    xl = (E_Sr_front - 60, E_La_back + 60)
    for name, kw in models:
        E, by, tot = S[name]
        if name == "abrupt":
            for k in (0, 1):
                ax[k].plot(E, tot, color=c["abrupt"], lw=1.8, label="abrupt (flat)")
        elif name.startswith("rough"):
            ax[0].plot(E, tot, color=c["rough"], lw=1.2, alpha=0.35 + 0.6 * kw["sigma_uc"] / 10, label=name)
        else:
            ax[1].plot(E, tot, color=c["diff"], lw=1.2, alpha=0.5 + 0.25 * (name.endswith("20 nm") and "20%" in name), label=name)
    for k, ttl in ((0, "(a) roughness only"), (1, "(b) La diffusion into STO")):
        ax[k].set_xlim(*xl)
        ax[k].set_ylim(0, 1.15 * S["abrupt"][2][(Ewin > xl[0]) & (Ewin < xl[1])].max())
        ax[k].set_title(ttl, loc="left", fontsize=11)
        ax[k].set_xlabel("Detected energy (keV)")
        ax[k].set_ylabel("Counts / keV")
        if hi > lo:
            ax[k].axvspan(lo, hi, color="0.85", zorder=0)
        ax[k].legend(frameon=False, fontsize=8)
    names = [r[0] for r in rows]
    vals = [r[1] for r in rows]
    cols = [c["abrupt"]] + [c["rough"]] * 5 + [c["diff"]] * 3
    ax[2].barh(range(len(rows)), vals, color=cols)
    ax[2].set_yticks(range(len(rows)))
    ax[2].set_yticklabels(names, fontsize=8)
    ax[2].invert_yaxis()
    ax[2].set_xlabel("Counts in the La-Sr valley (grey band)")
    ax[2].set_title("(c) valley counts", loc="left", fontsize=11)
    for s in ("top", "right"):
        for x_ in ax:
            x_.spines[s].set_visible(False)
    out = os.path.join(HERE, "artifact_caseB.png")
    fig.savefig(out, dpi=200)
    print("\nFigure saved:", out)


if __name__ == "__main__":
    main()
