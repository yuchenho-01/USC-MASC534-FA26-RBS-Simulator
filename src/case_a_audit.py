"""
case_a_audit.py -- Case A: artifact audit of the HZDR Fe/Au/Cr/SiO2/Si spectra (Nichterwitz et al.,
Electrochim. Acta 415 (2022) 140170; data RODARE 1858, CC BY 4.0).  MASC 534, Member 2.

Two directions:
  (1) artifacts that could move the published (SIMNRA) numbers: screening, roughness / intermixing of the
      Au layer, the oxide-cap model, resolution, stopping power, dose normalisation;
  (2) artifacts of OUR model that create apparent disagreements with SIMNRA: no screening, no energy
      straggling (our fitted 'effective resolution' absorbs it), gas-phase oxygen stopping.
And the difference between absolute claims (areal density of one sample) and relative claims (one sample
against another, measured the same way), where many systematic terms cancel.

usage:  python case_a_audit.py variants   refit 5 spectra with screening / roughness / intermixing (~40 min, 2 cores)
        python case_a_audit.py relative   absolute vs relative effect of each systematic, from the saved
                                          46-spectrum results (seconds)
        python case_a_audit.py straggling Bohr estimate of the energy straggling at the Au and Fe signals (seconds)
        python case_a_audit.py rough_vs_straggling   fitted Au roughness vs the straggling it can absorb (seconds)
        python case_a_audit.py cap_residuals   do the three cap assumptions fit the Fe signal equally well? (~20 min)
        python case_a_audit.py plot_cap        figure of the cap-residual check
        python case_a_audit.py plot

Outputs: docs/results/caseA_variants.csv, caseA_relative.csv, caseA_straggling.csv; docs/figures/fig_m2_caseA.png
"""
import csv
import os
import sys
from dataclasses import replace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "docs", "results")
FIG = os.path.join(HERE, "..", "docs", "figures")
DATA = os.path.join(HERE, "..", "data", "real_hzdr")

# KL_83_1 (no cap, the authors' most carefully fitted reference) + four capped spectra used in the cap test
PICK = ["18_04_09/KL_83_1", "18_04_09/Batch_01/10_l_random.txt", "18_04_09/Batch_01/12_o_random.txt",
        "18_04_10/batch_01/152_random.txt", "18_04_10/batch_01/180_random.txt"]
VARIANTS = {
    "baseline": dict(screen=None, extra=None),
    "screening": dict(screen="andersen", extra=None),
    "screening + rough Au": dict(screen="andersen", extra=("rough", "Au")),
    "screening + Au/Cr intermixing": dict(screen="andersen", extra=("mix", "Au")),
    "screening + Fe/Au intermixing": dict(screen="andersen", extra=("mix", "Fe")),
}


def _paths(rel):
    raw = os.path.join(DATA, rel)
    base = raw[:-len("_random.txt")] + "_random" if raw.endswith("_random.txt") else raw
    return raw, base + "_RBS.nra"


def analyse_variant(raw, nra, screen=None, extra=None, rough_nodes=10):
    """Same analysis as real_data.analyse (solid O, generic starts, dose / calibration / resolution / background
    fitted), plus a screening model and optionally one roughness or intermixing parameter."""
    import rbs_inverse as I
    import real_data as RD
    from spectrum_io import read_hzdr_txt, read_simnra_nra
    rawd, ref = read_hzdr_txt(raw), read_simnra_nra(nra)
    h = rawd["header"]
    E = float(h["Offset D1 (keV)"]) + float(h["Calib.-Factor D1 (keV/ch)"]) * rawd["channel"]
    hv = lambda prefix: float(next(v for k, v in h.items() if k.startswith(prefix)))
    setup = I.Setup(E0_keV=hv("Beam Energy"), theta_deg=hv("Delta-Position"), alpha_deg=hv("Theta-Position"),
                    psr=RD.START["psr"], fwhm_keV=hv("Detector Resolution"), rough_nodes=rough_nodes)
    sample, free, idx = RD.build_start_sample(ref["layers"])
    if extra is not None:
        kind, label = extra
        free = free + [f"{kind}:{idx[label]}"]
    with I.screening(screen), I.oxygen_phase("solid"):
        off0 = I.align_energy(E, rawd["counts"], sample, setup, RD.WINDOW)
        fit = I.fit_spectrum(E, rawd["counts"], sample, setup, free, RD.WINDOW, offset=off0)
        area = I.area_check(fit, E, rawd["counts"])
    out = {"chi2_red": fit.chi2_red, "deviance": fit.deviance, "n_channels": int(fit.mask.sum()),
           "success": fit.success, "usable": I.usable(fit), "psr": fit.setup.psr, "ref_psr": ref["psr"],
           "fwhm": fit.value("fwhm"), "extra_value": fit.value(free[-1]) if extra else float("nan"),
           "extra_error": fit.error(free[-1]) if extra else float("nan"),
           "Au_area": area.get("Au", np.nan), "Fe_total_area": area.get("Fe", np.nan)}
    for label in ("Fe", "Au", "Cr", "SiO2"):
        out[label] = fit.value(f"Nt:{idx[label]}")
        out["ref_" + label] = ref["layers"][idx[label]][0]
    out["Fe_total"] = sum(Nt * c.get("Fe", 0.0) / sum(c.values()) for c, Nt in fit.sample)
    out["ref_Fe_total"] = sum(Nt * c.get("Fe", 0.0) / sum(c.values()) for Nt, c in ref["layers"])
    x = fit.value(f"x:{idx['SiO2']}:O")
    out["O_Si"] = x / (1 - x)
    # residual of the Au low-energy tail: (data - model) summed over the 40 keV below the Au half-maximum
    mu, y, Ef = fit.model, fit.counts, fit.E_keV * (fit.value("gain") if "gain" in fit.names else 1) \
        + (fit.value("offset") if "offset" in fit.names else 0)
    _, parts = I.model_spectrum(fit.sample, fit.setup, Ef, by_element=True)
    au = parts["Au"]
    half = Ef[np.nonzero(au > 0.5 * au.max())[0][0]]
    tail = (Ef > half - 40) & (Ef < half)
    out["Au_tail_resid_pct"] = 100 * (y[tail].sum() - mu[tail].sum()) / max(au.sum(), 1)
    return out


def _job(args):
    rel, vname = args
    raw, nra = _paths(rel)
    try:
        r = analyse_variant(raw, nra, **VARIANTS[vname])
    except Exception as ex:
        return {"spectrum": rel, "variant": vname, "error": repr(ex)}
    return {"spectrum": os.path.basename(rel).replace("_random.txt", ""), "variant": vname, **r}


def variants():
    """Runs every (spectrum, variant) pair that is not yet in caseA_variants.csv (so an interrupted run can
    be continued)."""
    from multiprocessing import Pool
    p = os.path.join(RES, "caseA_variants.csv")
    rows = [r for r in csv.DictReader(open(p, encoding="utf-8"))] if os.path.exists(p) else []
    done = {(r["spectrum"], r["variant"]) for r in rows if not r.get("error")}
    rows = [r for r in rows if (r["spectrum"], r["variant"]) in done]
    jobs = [(rel, v) for v in VARIANTS for rel in PICK
            if (os.path.basename(rel).replace("_random.txt", ""), v) not in done]
    jobs.sort(key=lambda j: "rough" in j[1])           # cheap jobs first
    with Pool(max(1, min(2, os.cpu_count() or 1))) as pool:
        for r in pool.imap_unordered(_job, jobs):
            rows.append(r)
            print(r.get("spectrum"), r.get("variant"), "chi2r", round(r.get("chi2_red", np.nan), 2),
                  "fwhm", round(r.get("fwhm", np.nan), 2), "extra", r.get("extra_value"),
                  "Au", r.get("Au"), "Fe_tot", r.get("Fe_total"), r.get("error", ""), flush=True)
            _save(rows, "caseA_variants.csv")


def _save(rows, name):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(os.path.join(RES, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


# --------------------------------------------------------------------------------------- absolute vs relative
def relative():
    """For each systematic: the mean shift it causes (what an ABSOLUTE areal density must carry) and the
    spread of the shift from spectrum to spectrum (what a RELATIVE comparison of two spectra must carry),
    from the saved 46-spectrum runs (baseline solid O, gas O, resolution fixed at the header value), the cap
    test (8 spectra), and the variants run (5 spectra)."""
    def load(name):
        p = os.path.join(RES, name)
        return list(csv.DictReader(open(p, encoding="utf-8"))) if os.path.exists(p) else []
    base = {r["sample"]: r for r in load("real_data_results.csv") if r["oxygen"] == "solid"}
    gas = {r["sample"]: r for r in load("real_data_results.csv") if r["oxygen"] == "gas"}
    fw = {r["sample"]: r for r in load("real_data_results_fwhm_header.csv")}
    rows = []

    def add(name, pairs, q, n_note):
        d = np.array([100 * (float(b[q]) / float(a[q]) - 1) for a, b in pairs if a.get(q) and b.get(q)])
        if d.size:
            rows.append({"systematic": name, "quantity": q, "n_spectra": d.size,
                         "absolute_shift_pct": float(np.mean(d)), "relative_spread_pct": float(np.std(d, ddof=1)),
                         "max_abs_pct": float(np.max(np.abs(d))), "source": n_note})

    for q in ("Au", "Fe_total", "Fe", "SiO2", "O_Si"):
        add("oxygen stopping: gas instead of solid", [(base[s], gas[s]) for s in base if s in gas], q,
            "real_data_results.csv")
        add("resolution fixed at header value (16-17 keV) instead of fitted", [(base[s], fw[s]) for s in base if s in fw],
            q, "real_data_results_fwhm_header.csv")
    cap = load("real_data_cap_sensitivity.csv")
    for f in ("0.75", "1.25"):
        pairs = []
        for s in {r["sample"] for r in cap}:
            a = next((r for r in cap if r["sample"] == s and r["cap_factor"] == "1.0"), None)
            b = next((r for r in cap if r["sample"] == s and r["cap_factor"] == f), None)
            if a and b:
                pairs.append((a, b))
        for q in ("Au", "Fe_total", "Fe", "O_Si"):
            add(f"oxide cap x{f}", pairs, q, "real_data_cap_sensitivity.csv")
    var = load("caseA_variants.csv")
    for vname in list(VARIANTS)[1:]:
        pairs = []
        for s in {r["spectrum"] for r in var}:
            a = next((r for r in var if r["spectrum"] == s and r["variant"] == "baseline" and r.get("Au")), None)
            b = next((r for r in var if r["spectrum"] == s and r["variant"] == vname and r.get("Au")), None)
            if a and b:
                pairs.append((a, b))
        for q in ("Au", "Fe_total", "Fe", "O_Si"):
            add(vname, pairs, q, "caseA_variants.csv")
    # stopping power and dose: common to every spectrum of the same stack measured the same way
    for name, shift in (("stopping power x1.04 (dose from substrate)", 4.0), ("dose from charge x1.03", 3.0)):
        for q in ("Au", "Fe_total"):
            rows.append({"systematic": name, "quantity": q, "n_spectra": 0, "absolute_shift_pct": shift,
                         "relative_spread_pct": 0.0, "max_abs_pct": shift,
                         "source": "common scale factor (synthetic studies, artifacts_matrix.csv)"})
    _save(rows, "caseA_relative.csv")
    for r in rows:
        print(f"{r['systematic']:58s} {r['quantity']:9s} n={r['n_spectra']:2d}  absolute {r['absolute_shift_pct']:+7.2f} %"
              f"   relative (SD) {r['relative_spread_pct']:6.2f} %")


# --------------------------------------------------------------------------------------- straggling estimate
def bohr_fwhm(layers_above, setup, K_el, z_frac=1.0):
    """FWHM [keV] of Bohr energy straggling for scattering after the ion crossed layers_above
    [(composition, Nt in 1e15 at/cm2), ...] on the way in and out: Omega^2 = 0.2606 Z1^2 sum(Z2 Nt[1e18]) keV^2
    per path, inbound part scaled by K^2. Bohr is an upper estimate for heavy targets at these energies
    (Chu's correction lowers it)."""
    import rbs_sim as R
    zn = sum(Nt * 1e-3 * sum(f / sum(c.values()) * R.ELEMENTS[el][0] for el, f in c.items()) for c, Nt in layers_above)
    om_in = 0.2606 * 4 * zn / setup.cos_a
    om_out = 0.2606 * 4 * zn / setup.cos_b
    return 2.3548 * np.sqrt(K_el ** 2 * om_in + om_out)


def straggling():
    import rbs_inverse as I
    from spectrum_io import read_simnra_nra
    rows = []
    for rel in PICK:
        raw, nra = _paths(rel)
        ref = read_simnra_nra(nra)
        setup = I.Setup(E0_keV=1700.0, theta_deg=170.0)
        lay = [(c, Nt) for Nt, c in ref["layers"]]
        names = ["".join(sorted(c)) for c, _ in lay]
        iau = next(i for i, (c, _) in enumerate(lay) if set(c) == {"Au"})
        ife = next(i for i, (c, _) in enumerate(lay) if set(c) == {"Fe"})
        r = {"spectrum": os.path.basename(rel).replace("_random.txt", ""),
             "Au_back_edge_strag_fwhm": bohr_fwhm(lay[:iau + 1], setup, I.K("Au", setup)),
             "Fe_back_edge_strag_fwhm": bohr_fwhm(lay[:ife + 1], setup, I.K("Fe", setup)),
             "detector_fwhm_header": 16.0}
        r["Au_back_edge_total_fwhm"] = float(np.hypot(16.0, r["Au_back_edge_strag_fwhm"]))
        rows.append(r)
        print(r)
    _save(rows, "caseA_straggling.csv")


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rel = list(csv.DictReader(open(os.path.join(RES, "caseA_relative.csv"), encoding="utf-8")))
    sel = [r for r in rel if r["quantity"] == "Fe_total"]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axes[0]
    y = np.arange(len(sel))
    ax.barh(y - 0.2, [abs(float(r["absolute_shift_pct"])) for r in sel], 0.4, label="|mean shift|: enters an absolute value")
    ax.barh(y + 0.2, [float(r["relative_spread_pct"]) for r in sel], 0.4, label="SD of the shift: enters a sample-to-sample comparison")
    ax.set_yticks(y, [f"{r['systematic']} (n={r['n_spectra']})" if int(r["n_spectra"]) else r["systematic"] for r in sel],
                  fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("effect on total Fe (%)")
    ax.legend(fontsize=7.5, loc="center right")
    ax.grid(axis="x", alpha=0.3)
    ax.set_title("Absolute vs relative: which systematic terms cancel", fontsize=10)
    ax = axes[1]
    var = list(csv.DictReader(open(os.path.join(RES, "caseA_variants.csv"), encoding="utf-8")))
    specs = sorted({r["spectrum"] for r in var})
    for k, v in enumerate(VARIANTS):
        vals = [next((float(r["chi2_red"]) for r in var if r["spectrum"] == s and r["variant"] == v and r.get("chi2_red")),
                     np.nan) for s in specs]
        ax.plot(range(len(specs)), vals, "o-", label=v, color=f"C{k}")
    ax.set_xticks(range(len(specs)), specs, fontsize=8)
    ax.set_ylabel("$\\chi^2_{red}$ of the fit")
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2)
    ax.grid(alpha=0.3)
    ax.set_title("Does an extra artifact explain the misfit?", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_m2_caseA.png"), dpi=160)




def rough_vs_straggling():
    """Is the fitted 'roughness' of the Au layer really roughness? Compare it with the relative spread of
    Au thickness that would broaden the Au back edge as much as Bohr straggling does (our model has no
    straggling, so a roughness parameter can absorb it)."""
    import rbs_inverse as I
    st = {r["spectrum"]: r for r in csv.DictReader(open(os.path.join(RES, "caseA_straggling.csv"), encoding="utf-8"))}
    eps = I.stopping_factor_surface({"Au": 1.0}, I.Setup(E0_keV=1700.0, theta_deg=170.0)) / 1e3   # keV per 1e15
    rows = []
    for r in csv.DictReader(open(os.path.join(RES, "caseA_variants.csv"), encoding="utf-8")):
        if r["variant"] != "screening + rough Au" or not r.get("extra_value"):
            continue
        fw = float(st[r["spectrum"]]["Au_back_edge_strag_fwhm"])
        rows.append({"spectrum": r["spectrum"], "fitted_rough_rel": float(r["extra_value"]),
                     "fitted_rough_err": float(r["extra_error"]), "Au_Nt": float(r["Au"]),
                     "bohr_strag_fwhm_keV": fw, "straggling_equivalent_rel": fw / 2.3548 / eps / float(r["Au"]),
                     "fwhm_fitted_with_roughness": float(r["fwhm"])})
    _save(rows, "caseA_rough_vs_straggling.csv")
    for r in rows:
        print(f"{r['spectrum']:8s} fitted sigma/mean {r['fitted_rough_rel']:.3f}  straggling-equivalent {r['straggling_equivalent_rel']:.3f}"
              f"  FWHM with roughness {r['fwhm_fitted_with_roughness']:.2f} keV")


# --------------------------------------------------------------------------------------- cap residuals
def _window_stats(y, mu, sel):
    y, mu = y[sel], np.clip(mu[sel], 1e-12, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(y > 0, y * np.log(y / mu), 0.0)
    return {"n": int(sel.sum()), "deviance": float(2 * np.sum(term - (y - mu))),
            "pearson": float(np.sum((y - mu) ** 2 / mu)), "net_resid_pct": float(100 * (y.sum() - mu.sum()) / mu.sum())}


def _cap_job(args):
    raw, nra, factor = args
    import rbs_inverse as I
    import real_data as RD
    r = RD.analyse(raw, nra, cap_factor=factor)
    fit = r["fit"]
    Ef = fit.E_keV * (fit.value("gain") if "gain" in fit.names else 1.0) + (fit.value("offset") if "offset" in fit.names else 0.0)
    _, parts = I.model_spectrum(fit.sample, fit.setup, Ef, by_element=True)
    # Fe in the cap and Fe in the layer, separately (the cap is layer 0 in capped stacks)
    cap_only = [(c, Nt if i == 0 else 1e-6) if i < len(fit.sample) - 1 else (c, Nt) for i, (c, Nt) in enumerate(fit.sample)]
    _, parts_cap = I.model_spectrum(cap_only, fit.setup, Ef, by_element=True)
    return {"sample": os.path.basename(raw).replace("_random.txt", "").replace(".txt", ""), "cap_factor": factor,
            "E": Ef, "y": fit.counts, "mu": fit.model, "mask": np.ones(len(fit.model), bool), "Fe_part": parts.get("Fe"),
            "Fe_cap_part": parts_cap.get("Fe"), "Au_part": parts.get("Au"), "chi2_red": fit.chi2_red,
            "Fe_layer": r["Fe"][0], "Fe_total": r["Fe_total"]}


def cap_residuals():
    """Do the three oxide-cap assumptions (fixed cap x0.75 / 1 / 1.25, as in the cap test) explain the counts
    around the Fe signal equally well? Same 8 spectra and same fits as validate_real_data.py cap; the
    residuals are compared in the channels where the Fe signal of the x1 fit is >= 10 % of its maximum
    (same channels for all three), in the Au window (same rule), and over the whole fit window. Deviance
    differences are divided by the global chi^2_red of the x1 fit (the spectra are over-dispersed with respect
    to the model, chi^2_red ~ 10). Because the residuals are structured, this scaled score is a relative
    measure only; no significance level is attached to it."""
    from multiprocessing import Pool
    import validate_real_data as V
    from spectrum_io import read_simnra_nra
    pairs = [p for p in V.find_pairs(DATA) if any(set(c) == {"Fe", "O"} for _, c in read_simnra_nra(p[1])["layers"])]
    pick = pairs[:: max(1, len(pairs) // 8)][:8]
    jobs = [(raw, nra, f) for raw, nra in pick for f in (0.75, 1.0, 1.25)]
    import pickle
    cache = os.path.join(RES, "..", "..", ".cache_cap_residuals.pkl")
    if os.path.exists(cache):
        res = pickle.load(open(cache, "rb"))
    else:
        with Pool(max(1, min(2, os.cpu_count() or 1))) as pool:
            res = pool.map(_cap_job, jobs)
        pickle.dump(res, open(cache, "wb"))
    rows, arrays = [], {}
    for s in sorted({r["sample"] for r in res}):
        rs = {r["cap_factor"]: r for r in res if r["sample"] == s}
        b = rs[1.0]
        fe = b["Fe_part"]
        sel_fe = b["mask"] & (fe >= 0.1 * fe.max())
        au = b["Au_part"]
        sel_au = b["mask"] & (au >= 0.1 * au.max())
        phi = b["chi2_red"]
        base = {k: _window_stats(b["y"], b["mu"], sel) for k, sel in (("Fe", sel_fe), ("Au", sel_au), ("all", b["mask"]))}
        for f, r in sorted(rs.items()):
            row = {"sample": s, "cap_factor": f, "Fe_layer": r["Fe_layer"], "Fe_total": r["Fe_total"],
                   "Fe_layer_change_pct": 100 * (r["Fe_layer"] / b["Fe_layer"] - 1),
                   "Fe_total_change_pct": 100 * (r["Fe_total"] / b["Fe_total"] - 1), "chi2_red": r["chi2_red"],
                   "overdispersion_phi": phi, "Fe_window_keV": f"{r['E'][sel_fe].min():.0f}-{r['E'][sel_fe].max():.0f}"}
            for k, sel in (("Fe", sel_fe), ("Au", sel_au), ("all", r["mask"])):
                st = _window_stats(r["y"], r["mu"], sel)
                row[f"{k}_n"] = st["n"]
                row[f"{k}_chi2_per_ch"] = st["pearson"] / st["n"]
                row[f"{k}_net_resid_pct"] = st["net_resid_pct"]
                row[f"{k}_dD_scaled"] = (st["deviance"] - base[k]["deviance"]) / phi
            rows.append(row)
            arrays[f"{s}_{f}"] = np.vstack([r["E"], r["y"], r["mu"], r["Fe_part"], r["Fe_cap_part"],
                                            sel_fe.astype(float)])
    _save(rows, "caseA_cap_residuals.csv")
    np.savez_compressed(os.path.join(RES, "caseA_cap_residuals_spectra.npz"), **arrays)
    for r in rows:
        print(f"{r['sample']:9s} cap x{r['cap_factor']:<4}  Fe layer {r['Fe_layer_change_pct']:+6.1f} %  total Fe "
              f"{r['Fe_total_change_pct']:+5.2f} %  | Fe window ({r['Fe_window_keV']} keV, {r['Fe_n']} ch): chi2/ch "
              f"{r['Fe_chi2_per_ch']:5.2f}, net {r['Fe_net_resid_pct']:+5.2f} %, scaled dD {r['Fe_dD_scaled']:+6.2f} | "
              f"Au dD {r['Au_dD_scaled']:+6.2f} | all dD {r['all_dD_scaled']:+6.2f}")


def plot_cap(sample=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = list(csv.DictReader(open(os.path.join(RES, "caseA_cap_residuals.csv"), encoding="utf-8")))
    arr = np.load(os.path.join(RES, "caseA_cap_residuals_spectra.npz"))
    samples = sorted({r["sample"] for r in rows})
    if sample is None:                      # the spectrum whose Fe-layer change is closest to the median
        ch = {s: abs(float(next(r["Fe_layer_change_pct"] for r in rows if r["sample"] == s and r["cap_factor"] == "1.25")))
              for s in samples}
        med = np.median(list(ch.values()))
        sample = min(samples, key=lambda s: abs(ch[s] - med))
    fig = plt.figure(figsize=(13, 6.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[2.2, 1], width_ratios=[1.35, 1], hspace=0.08, wspace=0.28)
    ax, axr, ax2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    colors = {"0.75": "C0", "1.0": "k", "1.25": "C3"}
    E, y, mu1, fe, fecap, sel = arr[f"{sample}_1.0"]
    lo, hi = E[sel > 0].min() - 60, E[sel > 0].max() + 40
    view = (E > lo) & (E < hi)
    ax.plot(E[view], y[view], ".", color="0.5", ms=3, label="measured")
    for f in ("0.75", "1.0", "1.25"):
        _, y_, mu, fe_, fecap_, _ = arr[f"{sample}_{f}"]    # same channels; plotted on the x1 calibration
        E_ = E
        r = next(r for r in rows if r["sample"] == sample and r["cap_factor"] == f)
        ax.plot(E_[view], mu[view], color=colors[f], lw=1.2,
                label=f"cap x{f}: Fe layer {float(r['Fe_layer']):.1f}, total Fe {float(r['Fe_total']):.1f} (1e15 at/cm$^2$)")
        ax.plot(E_[view], fecap_[view], color=colors[f], lw=0.8, ls=":")
        ax.plot(E_[view], (fe_ - fecap_)[view], color=colors[f], lw=0.8, ls="--")
        axr.plot(E_[view], ((y_ - mu) / np.sqrt(np.clip(mu, 1, None)))[view], color=colors[f], lw=0.8)
    for a in (ax, axr):
        a.axvspan(E[sel > 0].min(), E[sel > 0].max(), color="C2", alpha=0.08)
    ax.set_ylabel("counts per channel")
    ipk = np.argmax(np.where(view, mu1, 0))
    ax.annotate("Fe (cap + layer)", (E[ipk], mu1[ipk]), xytext=(8, 0), textcoords="offset points", fontsize=8)
    cr = view & (E < E[sel > 0].min() - 10)
    icr = np.argmax(np.where(cr, mu1, 0))
    ax.annotate("Cr (+ Fe tail)", (E[icr], mu1[icr]), xytext=(-20, 12), textcoords="offset points", fontsize=8)
    ax.set_title(f"{sample}: three cap assumptions (dotted: Fe in cap, dashed: Fe layer, shaded: Fe window)",
                 fontsize=9)
    ax.legend(fontsize=7.5)
    ax.tick_params(labelbottom=False)
    axr.axhline(0, color="k", lw=0.5)
    axr.set_ylabel(r"(data - fit)/$\sqrt{fit}$")
    axr.set_xlabel("energy (keV), calibration of the cap x1 fit (same channels for all three fits)")
    for k, f in enumerate(("0.75", "1.25")):
        sel_rows = [r for r in rows if r["cap_factor"] == f]
        ax2.scatter([float(r["Fe_layer_change_pct"]) for r in sel_rows], [float(r["Fe_dD_scaled"]) for r in sel_rows],
                    color=colors[f], label=f"cap x{f}: Fe window", marker="o")
        ax2.scatter([float(r["Fe_layer_change_pct"]) for r in sel_rows], [float(r["all_dD_scaled"]) for r in sel_rows],
                    color=colors[f], label=f"cap x{f}: whole spectrum", marker="x")
    ax2.axhline(0, color="k", lw=0.5)
    ax2.set_xlabel("change of the Fe layer vs cap x1 (%)")
    ax2.set_ylabel(r"$\Delta$deviance vs cap x1, divided by $\chi^2_{red}$")
    ax2.set_title("All 8 spectra: change of the fit score\n(relative measure; no significance level attached)",
                  fontsize=9)
    ax2.legend(fontsize=7)
    ax2.grid(alpha=0.3)
    fig.savefig(os.path.join(FIG, "fig_m2_caseA_cap_residuals.png"), dpi=160, bbox_inches="tight")
    print("example spectrum:", sample)


if __name__ == "__main__":
    {"variants": variants, "relative": relative, "straggling": straggling, "plot": plot,
     "rough_vs_straggling": rough_vs_straggling, "cap_residuals": cap_residuals,
     "plot_cap": plot_cap}[sys.argv[1]]()
