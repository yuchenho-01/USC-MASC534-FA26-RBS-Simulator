"""
plot_results.py -- figures for the Member 2 part of the README (Objectives 2 and 3).

usage: python plot_results.py        -> ../docs/figures/*.png  (reads ../docs/results/*.csv)
"""
import csv, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
RES = os.path.join(HERE, "..", "docs", "results")
FIG = os.path.join(HERE, "..", "docs", "figures")

# categorical slots (validated palette), text inks, recessive grid
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK2, GRID, DATA = "#191919", "#666666", "#e6e6e6", "#8c8c8c"
plt.rcParams.update({
    "font.size": 9.5, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.5, "lines.markersize": 6, "legend.frameon": False, "savefig.dpi": 160,
    "savefig.bbox": "tight", "text.color": INK,
})


def read(name):
    with open(os.path.join(RES, name), encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        for k, v in r.items():
            try:
                r[k] = float(v)
            except (TypeError, ValueError):
                pass
    return rows


def col(rows, key, where=None):
    return np.array([r[key] for r in rows if where is None or where(r)], float)


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name))
    plt.close(fig)
    print("saved", name)


# ------------------------------------------------------------------------------------ Objective 2
def thickness_methods():
    import rbs_inverse as I
    import validate_thickness as V
    A = read("thickness_A_methods.csv")
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
    a = ax[0]
    for t, c in ((5, C1), (20, C2), (100, C3)):
        mu = I.model_spectrum(V.au(t), V.SETUP, V.E)
        a.plot(V.E, mu / 1e3, color=c, label=f"Au {t} nm")
        w = I.width_of_film(V.au(t)[0][1], {"Au": 1.0}, V.SETUP)
        a.annotate("", xy=(1845 - w, 2 + 0.8 * (t == 20) + 1.6 * (t == 100)),
                   xytext=(1845, 2 + 0.8 * (t == 20) + 1.6 * (t == 100)),
                   arrowprops=dict(arrowstyle="<->", color=c, lw=1.0))
    a.axvline(1845, color=INK2, lw=0.8, ls=":")
    a.text(1849, 21.5, "K·E₀ (Au)", color=INK2, fontsize=8)
    a.set_xlim(1550, 1900)
    a.set_xlabel("Detected energy (keV)")
    a.set_ylabel("Counts per 2 keV channel (×10³)")
    a.set_title("(a) Au on Si, 2 MeV He, 170°, FWHM 15 keV")
    a.legend(loc="upper left")
    a.text(1555, 12, "arrows: true signal width\nΔE = [ε]·Nt", color=INK2, fontsize=8)

    a = ax[1]
    ts = sorted(set(col(A, "t_nm")))
    for key, c, m, lab in (("width", C1, "o", "width method"), ("area", C2, "s", "area method"),
                           ("fit", C3, "D", "full-spectrum fit")):
        mean, sd = [], []
        for t in ts:
            rel = 100 * (col(A, key, lambda r: r["t_nm"] == t) / col(A, "Nt_true", lambda r: r["t_nm"] == t) - 1)
            mean.append(np.nanmean(rel))
            sd.append(np.nanstd(rel, ddof=1))
        a.errorbar(ts, mean, yerr=sd, color=c, marker=m, capsize=3, label=lab)
    a.axhline(0, color=INK2, lw=0.8)
    t_res = 15.0 / (I.stopping_factor_surface({"Au": 1.0}, V.SETUP) * 5.90e22 * 1e-7 / 1e15 / 1e3)
    a.axvspan(1, t_res, color=GRID, alpha=0.6, lw=0)
    a.text(1.65, -1.4, f"ΔE < FWHM (t < {t_res:.0f} nm)", color=INK2, fontsize=8, va="center")
    a.set_xscale("log")
    a.set_yscale("symlog", linthresh=2)
    ticks = [-1, 0, 1, 2, 10, 100, 500]
    a.set_yticks(ticks)
    a.set_yticklabels([f"{t:g}" for t in ticks])
    a.set_ylim(-2, 800)
    a.set_xticks([2, 5, 10, 20, 50, 100, 200])
    a.set_xticklabels(["2", "5", "10", "20", "50", "100", "200"])
    a.set_xlim(1.5, 260)
    a.set_xlabel("True Au thickness (nm)")
    a.set_ylabel("Estimated / true − 1 (%)")
    a.set_title("(b) Accuracy of the three methods (mean ± SD, 12 noisy spectra)")
    a.legend(loc="upper right")
    a.text(250, -1.4, "symmetric log scale: linear between −2 % and 2 %", color=INK2, fontsize=7.5, ha="right", va="center")
    fig.tight_layout()
    save(fig, "fig_m2_thickness_methods.png")


def thickness_uncertainty():
    B, Cr, D = read("thickness_B_dose.csv"), read("thickness_C_resolution.csv"), read("thickness_D_stopping.csv")
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    a = ax[0]
    doses = sorted(set(col(B, "dose_factor")))
    counts = [col(B, "peak_counts", lambda r: r["dose_factor"] == d)[0] for d in doses]
    for key, c, m, lab in (("area", C2, "s", "area method (SD)"), ("fit", C3, "D", "fit (SD)")):
        sd = [100 * np.std(col(B, key, lambda r: r["dose_factor"] == d) / col(B, "Nt_true", lambda r: r["dose_factor"] == d), ddof=1)
              for d in doses]
        a.plot(counts, sd, color=c, marker=m, label=lab)
    fis = [100 * np.mean(col(B, "fit_err", lambda r: r["dose_factor"] == d) / col(B, "Nt_true", lambda r: r["dose_factor"] == d))
           for d in doses]
    a.plot(counts, fis, color=C3, ls="--", lw=1.2, label="fit: predicted 1σ")
    cc = np.array(counts)
    a.plot(cc, 100 / np.sqrt(cc), color=INK2, lw=0.9, ls=":", label="1/√N")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("Counts in the Au signal")
    a.set_ylabel("Relative precision of Nt (%)")
    a.set_title("(a) Counting statistics (20 nm Au)")
    a.legend(loc="lower left", fontsize=8)

    a = ax[1]
    fw = sorted(set(col(Cr, "fwhm_true")))
    for key, c, m, lab in (("width", C1, "o", "width method"), ("fit_assumed15", C2, "s", "fit, FWHM fixed at 15 keV"),
                           ("fit_fwhm_free", C3, "D", "fit, FWHM fitted")):
        mean = [100 * np.nanmean(col(Cr, key, lambda r: r["fwhm_true"] == f) / col(Cr, "Nt_true", lambda r: r["fwhm_true"] == f) - 1) * 1
                for f in fw]
        a.plot(fw, mean, color=c, marker=m, label=lab)
    a.axhline(0, color=INK2, lw=0.8)
    a.axvline(15, color=INK2, lw=0.8, ls=":")
    a.set_xlabel("True detector resolution FWHM (keV)")
    a.set_ylabel("Mean bias of Nt (%)")
    a.set_title("(b) Detector resolution (20 nm Au, ΔE = 26 keV)")
    a.legend(loc="upper left", fontsize=8)

    a = ax[2]
    sf = sorted(set(col(D, "stopping_factor")))
    for key, c, m, lab in (("width", C1, "o", "width method"), ("area", C2, "s", "area method"),
                           ("fit", C3, "D", "fit, dose known"), ("fit_psr_free", C4, "^", "fit, dose from Si substrate")):
        mean = [100 * np.mean(col(D, key, lambda r: r["stopping_factor"] == s) / col(D, "Nt_true", lambda r: r["stopping_factor"] == s) - 1)
                for s in sf]
        a.plot([100 * (s - 1) for s in sf], mean, color=c, marker=m, label=lab)
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xlabel("True stopping − tabulated stopping (%)")
    a.set_ylabel("Mean bias of Nt (%)")
    a.set_title("(c) Stopping-power error (50 nm Au)")
    a.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    save(fig, "fig_m2_thickness_uncertainty.png")


# ------------------------------------------------------------------------------------ Objective 3
def composition():
    ID, curve, AL, OX = (read("composition_ID.csv"), read("composition_ID_curve.csv"),
                         read("composition_AL.csv"), read("composition_OX.csv"))
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    a = ax[0]
    a.plot(col(curve, "mass"), col(curve, "dM_one_fwhm"), color=C1, label="ΔM resolved by one FWHM (15 keV)")
    offsets = {"Ti": (-18, 6), "Cr": (-10, 14), "Fe": (2, 20), "Cu": (8, 4), "Ag": (-10, 10),
               "Pt": (-8, -14), "Au": (-8, 8)}
    for r in ID:
        a.plot(r["mass_true"], r["dM_one_fwhm"], "o", color=C1, mec="white", mew=1)
        cand = r["candidates"].split()
        lab = r["element"] + ("" if len(cand) <= 1 else " → " + "/".join(cand))
        dx, dy = offsets.get(r["element"], (6, 6))
        a.annotate(lab, (r["mass_true"], r["dM_one_fwhm"]), textcoords="offset points", xytext=(dx, dy),
                   fontsize=7.5, color=INK, ha="right" if r["mass_true"] > 150 else "left")
    a.set_xlabel("Target mass M₂ (u)")
    a.set_ylabel("ΔM (u)")
    a.set_title("(a) Mass resolution and identification")
    a.legend(loc="upper left", fontsize=8)
    a.text(205, 1.2, "labels: candidates within\n±2σ of the measured edge", color=INK2, fontsize=7.5, ha="right")

    a = ax[1]
    xs = sorted(set(col(AL, "x_true")))
    for key, c, m, lab, dx in (("x_area", C2, "s", "area ratio", -0.008), ("x_fit", C3, "D", "full-spectrum fit", 0.008)):
        mean = [np.mean(col(AL, key, lambda r: r["x_true"] == x)) - x for x in xs]
        sd = [np.std(col(AL, key, lambda r: r["x_true"] == x), ddof=1) for x in xs]
        a.errorbar(np.array(xs) + dx, 100 * np.array(mean), yerr=100 * np.array(sd), color=c, marker=m, capsize=3, label=lab)
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xlabel("True Au fraction x in AuₓAg₁₋ₓ")
    a.set_ylabel("Estimated − true x (at.%)")
    a.set_title("(b) Separated peaks: AuₓAg₁₋ₓ, 25 nm")
    a.legend(loc="upper left", fontsize=8)

    a = ax[2]
    ts = sorted(set(col(OX, "t_nm")))
    for key, c, m, lab in (("ratio_area", C2, "s", "area ratio, straight background"),
                           ("ratio_fit", C3, "D", "fit (solid-phase O stopping)"),
                           ("ratio_fit_gasO", C1, "o", "fit (gas-phase O stopping)")):
        mean = [100 * (np.mean(col(OX, key, lambda r: r["t_nm"] == t)) / 1.9 - 1) for t in ts]
        sd = [100 * np.std(col(OX, key, lambda r: r["t_nm"] == t), ddof=1) / 1.9 for t in ts]
        a.errorbar(ts, mean, yerr=sd, color=c, marker=m, capsize=3, label=lab)
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xscale("log")
    a.set_xticks(ts)
    a.set_xticklabels([f"{t:g}" for t in ts])
    a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.set_xlabel("TiO₁.₉ film thickness (nm)")
    a.set_ylabel("O/Ti estimated / true − 1 (%)")
    a.set_title("(c) Overlapping signals: TiO₁.₉ on Si")
    a.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    save(fig, "fig_m2_composition.png")


# ------------------------------------------------------------------------------------ real data
def real_data(path=os.path.join(RES, "real_data_results.csv")):
    rows = [r for r in read(os.path.basename(path)) if not r.get("error")]
    # fixed order (the batch writes rows as fits finish), so the jitter of each point is reproducible
    rows.sort(key=lambda r: (str(r["folder"]), str(r["sample"]), str(r["oxygen"])))
    solid = [r for r in rows if r["oxygen"] == "solid"]
    gas = {(r["folder"], r["sample"]): r for r in rows if r["oxygen"] == "gas"}
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2), gridspec_kw={"width_ratios": [1, 1.25, 1]})
    a = ax[0]
    for key, ref, c, m, lab in (("Au", "ref_Au", C2, "s", "Au layer"), ("Fe_total", "ref_Fe_total", C1, "o", "total Fe (layer + oxide cap)")):
        a.plot(col(solid, ref), col(solid, key), color=c, marker=m, ls="none", ms=5, mec="white", mew=0.6, label=lab)
    lim = [0, 120]
    a.plot(lim, lim, color=INK2, lw=0.8)
    a.set_xlim(lim)
    a.set_ylim(lim)
    a.set_xlabel("HZDR authors' SIMNRA fit of the same spectrum (10¹⁵ at/cm²)")
    a.set_ylabel("This work, full fit (10¹⁵ at/cm²)")
    a.set_title(f"(a) Areal densities, {len(solid)} real spectra")
    a.legend(loc="upper left")
    a.text(118, 4, "line: equal values; statistical\nerrors are smaller than the markers", color=INK2,
           fontsize=7.5, ha="right")

    a = ax[1]
    groups = (("Au", "ref_Au", C2, "s", "Au\nfit"), ("Au_area", "ref_Au", C2, "s", "Au\narea check"),
              ("Fe_total", "ref_Fe_total", C1, "o", "total Fe\nfit"), ("Fe_total_area", "ref_Fe_total", C1, "o", "total Fe\narea check"))
    for i, (key, ref, c, m, lab) in enumerate(groups):
        rel = 100 * (col(solid, key) / col(solid, ref) - 1)
        jitter = np.random.default_rng(i).uniform(-0.17, 0.17, rel.size)
        filled = "area" not in key
        a.plot(i + jitter, rel, m, color=c, ms=4.5, mfc=c if filled else "white", mew=1.0, alpha=0.9)
        a.errorbar(i, np.mean(rel), yerr=np.std(rel, ddof=1), color=INK, marker="_", ms=16, capsize=4, lw=1.2)
        a.text(i, 17.5, f"{np.mean(rel):+.1f} ± {np.std(rel, ddof=1):.1f} %\n{int(np.sum(np.abs(rel) > 5))}/{rel.size} outside ±5 %",
               ha="center", fontsize=7, va="top")
    a.axhline(0, color=INK2, lw=0.8)
    a.axhspan(-5, 5, color=GRID, alpha=0.5, lw=0)
    a.set_xticks(range(len(groups)))
    a.set_xticklabels([g[4] for g in groups])
    a.set_ylim(-15, 18)
    a.set_ylabel("This work / SIMNRA − 1 (%)")
    a.set_title("(b) Signed difference per spectrum (mean ± SD)")
    a.text(3.45, -14.2, "band: ±5 %, the assumed input uncertainty\n(stopping 4 % ⊕ dose 3 %), not a fit result", color=INK2,
           fontsize=7.5, ha="right", va="bottom")

    a = ax[2]
    keys = [k for k in ((r["folder"], r["sample"]) for r in solid) if k in gas]
    s_ratio = np.array([next(r["O_Si"] for r in solid if (r["folder"], r["sample"]) == k) for k in keys])
    g_ratio = np.array([gas[k]["O_Si"] for k in keys])
    bins = np.linspace(1.65, 2.2, 23)
    a.hist(g_ratio, bins=bins, color=C1, alpha=0.9, edgecolor="white", linewidth=1,
           label=f"gas-phase O: {g_ratio.mean():.2f} ± {g_ratio.std(ddof=1):.2f}")
    a.hist(s_ratio, bins=bins, color=C3, alpha=0.9, edgecolor="white", linewidth=1,
           label=f"solid-phase O: {s_ratio.mean():.2f} ± {s_ratio.std(ddof=1):.2f}")
    a.set_ylim(0, a.get_ylim()[1] * 1.35)
    a.axvline(2.0, color=INK2, lw=1, ls=":")
    a.text(2.005, a.get_ylim()[1] * 0.97, "SiO₂", color=INK2, fontsize=8, va="top")
    a.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    a.set_xlabel("O/Si of the buried oxide layer")
    a.set_ylabel("Number of spectra")
    a.set_title(f"(c) Thermal-oxide stoichiometry, {len(keys)} spectra")
    a.legend(loc="upper left", fontsize=8, bbox_to_anchor=(0.0, 1.0))
    fig.tight_layout()
    save(fig, "fig_m2_real_data.png")


def real_example(raw_root):
    import real_data as RD
    import rbs_inverse as I
    r = RD.analyse(os.path.join(raw_root, "18_04_09", "KL_83_1"), os.path.join(raw_root, "18_04_09", "KL_83_1_RBS.nra"))
    f = r["fit"]
    Ecorr = f.value("gain") * f.E_keV + f.value("offset")
    _, parts = I.model_spectrum(f.sample, f.setup, Ecorr, by_element=True)
    fig, ax = plt.subplots(2, 1, figsize=(10.5, 5.6), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    a = ax[0]
    a.plot(Ecorr, f.counts, ".", color=DATA, ms=3, label="measured (HZDR KL_83_1)")
    a.plot(Ecorr, f.model, color=INK, lw=1.2, label="fit (total)")
    for el, c in (("Au", C2), ("Fe", C1), ("Cr", C4), ("Si", C3), ("O", "#6a4ce2")):
        if el in parts:
            a.plot(Ecorr, parts[el], color=c, lw=1.2, label=el)
    a.set_yscale("symlog", linthresh=50)
    a.set_ylabel("Counts per channel")
    a.set_title(f"Measured spectrum KL_83_1 (HZDR), 1.7 MeV He, 170°: full-spectrum fit, χ²_red = {f.chi2_red:.1f}")
    a.legend(loc="upper left", ncol=4, fontsize=8)
    resid = (f.counts - f.model) / np.sqrt(f.model)
    ax[1].plot(Ecorr, resid, color=INK2, lw=0.7)
    ax[1].axhline(0, color=INK, lw=0.6)
    lim = np.ceil(np.abs(resid).max() / 5) * 5
    ax[1].set_ylim(-lim, lim)
    ax[1].text(Ecorr[0], lim * 0.8, "largest residual: low-energy tail of the Au signal (not in the model)",
               color=INK2, fontsize=7.5)
    ax[1].set_ylabel("(data − fit)/√fit")
    ax[1].set_xlabel("Energy (keV, after fitted calibration)")
    fig.tight_layout()
    save(fig, "fig_m2_real_example.png")


# ------------------------------------------------------------------------------------ blind tests
def blind():
    rows = read("blind_results.csv")
    rows = [r for r in rows if isinstance(r["estimate"], float) and np.isfinite(r["estimate"])]
    labels, y, e, colors, marks = [], [], [], [], []
    style = {"width": (C1, "o"), "area": (C2, "s"), "fit (dose known)": (C3, "D"),
             "fit (dose from substrate)": (C4, "^"), "area ratio": (C2, "s"), "fit": (C3, "D"),
             "area ratio (linear background)": (C2, "s")}
    for r in rows:
        labels.append(f"{r['case'].replace('blind_', '')}  {r['quantity']}  {r['method']}")
        y.append(100 * (r["estimate"] / r["truth"] - 1))
        e.append(100 * r["total"] / r["truth"])
        c, m = style.get(r["method"], (INK2, "o"))
        colors.append(c)
        marks.append(m)
    fig, a = plt.subplots(figsize=(8.2, 0.34 * len(rows) + 1.2))
    for i in range(len(rows)):
        a.errorbar(y[i], i, xerr=e[i], color=colors[i], marker=marks[i], capsize=3, ls="none")
    a.axvline(0, color=INK2, lw=0.8)
    a.set_yticks(range(len(rows)))
    a.set_yticklabels(labels, fontsize=8)
    a.invert_yaxis()
    a.set_xlabel("Estimate / truth − 1 (%)   (bars: total 1σ uncertainty from the budget)")
    a.set_title("Blind tests: hidden truth revealed after the analysis")
    a.grid(axis="y", visible=False)
    fig.tight_layout()
    save(fig, "fig_m2_blind_tests.png")


if __name__ == "__main__":
    which = sys.argv[1:] or ["thickness_methods", "thickness_uncertainty", "composition", "real_data", "blind"]
    if which[0] == "real_example":       # python plot_results.py real_example [folder with the HZDR data]
        real_example(which[1] if len(which) > 1 else os.path.join(HERE, "..", "data", "real_hzdr"))
    else:
        for w in which:
            globals()[w]()
