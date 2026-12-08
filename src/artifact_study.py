"""
artifact_study.py -- how much do RBS artifacts bias thickness and composition, and can the spectrum tell?
(MASC 534, Member 2: artifact-aware fitting and parameter ambiguity)

Each test generates synthetic spectra WITH one artifact (forward model + Gaussian resolution + Poisson noise)
and analyses them with the usual model WITHOUT it ("naive" analysis), on the same noise realisation as an
artifact-free reference. Two questions per artifact:
  bias       : how far the naive result moves (areal density in %, atomic ratio in %)
  visibility : does the naive fit get visibly worse (chi^2_red and deviance compared with the reference)?
An artifact that biases a result while the fit still looks fine is the dangerous kind: nothing in the
spectrum warns the analyst.

usage:  python artifact_study.py matrix       bias / visibility table           (~10 min)
        python artifact_study.py ambiguity    roughness vs intermixing, cap vs Fe layer, resolution vs Nt (~10 min)
        python artifact_study.py plot         figures from the saved CSV files

Outputs: docs/results/artifacts_matrix.csv, artifacts_ambiguity.csv, artifacts_correlations.csv;
         docs/figures/fig_m2_art_matrix.png, fig_m2_art_ambiguity.png
"""
import csv
import os
import sys
from dataclasses import replace

import numpy as np

import rbs_inverse as I

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "docs", "results")
FIG = os.path.join(HERE, "..", "docs", "figures")

# measurement close to the HZDR spectra of Case A: 1.7 MeV 4He+, 170 deg, ~16 keV FWHM, ~1e6 counts
BASE = I.Setup(E0_keV=1700.0, theta_deg=170.0, alpha_deg=0.0, psr=2.0e11, fwhm_keV=16.0)
E_AXIS = np.arange(400.0, 1700.0, 1.5)
SEED = 7
MIX_S = 15.0        # input width of the intermixing test (1e15 at/cm2); see describe_data()

SIO2 = {"Si": 1 / 3, "O": 2 / 3}
TIO19 = {"Ti": 1 / 2.9, "O": 1.9 / 2.9}
SYSTEMS = {
    # name: (sample, free parameters besides psr/fwhm, fit window, quantities {label: how to read it},
    #        index of the layer used for the roughness / intermixing tests)
    "Au film on Si": ([({"Au": 1.0}, 100.0), ({"Si": 1.0}, 8000.0)], ["Nt:0"], (700.0, 1650.0),
                      {"Au Nt": ("Nt", 0)}, 0),
    "Fe/Au/Cr/SiO2/Si (Case A stack)": (
        [({"Fe": 1.0}, 60.0), ({"Au": 1.0}, 60.0), ({"Cr": 1.0}, 16.0), (dict(SIO2), 700.0), ({"Si": 1.0}, 8000.0)],
        ["Nt:0", "Nt:1", "Nt:2", "Nt:3", "x:3:O"], (480.0, 1650.0),
        {"Fe Nt": ("Nt", 0), "Au Nt": ("Nt", 1), "Cr Nt": ("Nt", 2), "O/Si": ("ratio", 3, "O")}, 1),
    "TiO1.9 film on Si": ([(dict(TIO19), 300.0), ({"Si": 1.0}, 8000.0)], ["Nt:0", "x:0:O"], (400.0, 1450.0),
                          {"TiO Nt": ("Nt", 0), "O/Ti": ("ratio", 0, "O")}, 0),
}

# artifact: (label, what the data contain, what the naive analysis assumes)
ARTIFACTS = [
    ("screening", "Andersen-screened cross section", "bare Rutherford"),
    ("roughness", "rough layer, sigma/mean = 0.3", "flat layers"),
    ("intermixing", "erfc interface, s = 15e15 at/cm2 (input)", "sharp interfaces"),
    ("oxygen stopping", "gas-phase O stopping (ASTAR O2)", "solid-phase O stopping"),
    ("stopping +4 %", "stopping 4 % above the tables", "tabulated stopping"),
    ("resolution", "FWHM 18.4 keV", "FWHM fixed at 16 keV"),
    ("dose +3 %", "3 % more ions x sr than assumed", "dose from charge (fixed)"),
]


def quantity(fit, how):
    if how[0] == "Nt":
        return fit.sample[how[1]][1]
    comp = fit.sample[how[1]][0]
    x = comp[how[2]] / sum(comp.values())
    return x / (1 - x)


def truth_value(sample, how):
    if how[0] == "Nt":
        return sample[how[1]][1]
    comp = sample[how[1]][0]
    x = comp[how[2]] / sum(comp.values())
    return x / (1 - x)


def generate(sample, artifact, layer):
    """Synthetic spectrum with the artifact; returns counts on E_AXIS."""
    st, phase, factor, screen = replace(BASE), "solid", 1.0, None
    if artifact == "screening":
        screen = "andersen"
    elif artifact == "roughness":
        st = replace(st, rough={layer: 0.3})
    elif artifact == "intermixing":
        st = replace(st, mix={layer: MIX_S})
    elif artifact == "oxygen stopping":
        phase = "gas"
    elif artifact == "stopping +4 %":
        factor = 1.04
    elif artifact == "resolution":
        st = replace(st, fwhm_keV=18.4)
    elif artifact == "dose +3 %":
        st = replace(st, psr=st.psr * 1.03)
    with I.oxygen_phase(phase), I.scaled_stopping(factor), I.screening(screen):
        return I.synthetic_spectrum(sample, st, E_AXIS, seed=SEED)


def naive_fit(y, sample, free, window, dose, artifact=None):
    """The usual analysis: solid-phase O, tabulated stopping, bare cross section, flat sharp layers.
    dose='substrate' fits ions x sr (constrained by the substrate signal); dose='charge' keeps it fixed."""
    names = list(free) + (["psr"] if dose == "substrate" else []) + (["fwhm"] if artifact != "resolution" else [])
    start = [(dict(c), Nt * 1.1 if i < len(sample) - 1 else Nt) for i, (c, Nt) in enumerate(sample)]
    with I.oxygen_phase("solid"):
        return I.fit_spectrum(E_AXIS, y, start, BASE, names, window)


def describe_data(label, data_has, sample, layer):
    """What the generated data contain. For intermixing also the width the model applied, which is smaller
    than the input when a thin neighbour limits the zone (Case A stack: the 16e15 at/cm2 Cr layer)."""
    if label == "intermixing":
        (s_in, s_used), = I.applied_mix(sample, {layer: MIX_S}).values()
        if s_used < s_in * (1 - 1e-9):
            return f"{data_has}; applied s = {s_used:.2f} (zone limited by the thin neighbour)"
    return data_has


def matrix():
    rows = []
    for sys_name, (sample, free, window, quants, layer) in SYSTEMS.items():
        y_ref = generate(sample, None, layer)
        for dose in ("substrate", "charge"):
            ref = naive_fit(y_ref, sample, free, window, dose)
            for label, data_has, analysis_assumes in ARTIFACTS:
                if label == "oxygen stopping" and not any(h[0] == "ratio" for h in quants.values()):
                    continue
                if label == "dose +3 %" and dose == "substrate":
                    continue                      # a fitted dose absorbs it by construction
                y = generate(sample, label, layer)
                f = naive_fit(y, sample, free, window, dose, label)
                for qname, how in quants.items():
                    t = truth_value(sample, how)
                    rows.append({"system": sys_name, "dose": dose, "artifact": label,
                                 "data": describe_data(label, data_has, sample, layer),
                                 "analysis": analysis_assumes, "quantity": qname, "truth": t,
                                 "naive": quantity(f, how), "reference": quantity(ref, how),
                                 "bias_pct": 100 * (quantity(f, how) - quantity(ref, how)) / t,
                                 "chi2_red": f.chi2_red, "chi2_red_ref": ref.chi2_red,
                                 "delta_deviance": f.deviance - ref.deviance, "n_channels": int(f.mask.sum()),
                                 "fwhm_fitted": f.value("fwhm") if "fwhm" in f.names else BASE.fwhm_keV,
                                 "success": f.success})
                print(f"{sys_name:34s} {dose:9s} {label:16s} chi2r {f.chi2_red:6.2f} (ref {ref.chi2_red:4.2f}) "
                      + "  ".join(f"{r['quantity']} {r['bias_pct']:+6.2f}%" for r in rows[-len(quants):]), flush=True)
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(RES, "artifacts_matrix.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


# ------------------------------------------------------------------------------------------------ ambiguity
def ambiguity():
    """(1) Roughness vs intermixing for a 100e15 at/cm2 Au film on Si: spectra generated with one, fitted
    with each model; the deviance difference shows how well the counts tell them apart, at three dose
    levels. Delta D = 9 is drawn as a reference level only: the two models are not nested, so it is not a
    calibrated significance threshold.
    (2) Fisher correlations of parameter pairs that trade off against each other."""
    sample, free, window = SYSTEMS["Au film on Si"][0], ["Nt:0", "psr", "fwhm"], (700.0, 1650.0)
    rows = []
    for dose_scale in (0.1, 1.0, 10.0):
        st0 = replace(BASE, psr=BASE.psr * dose_scale)
        for truth_kind in ("rough", "mix"):
            for level in (0.05, 0.1, 0.15, 0.2, 0.3):
                gen = replace(st0, rough={0: level}) if truth_kind == "rough" else replace(st0, mix={0: 100.0 * level})
                y = I.synthetic_spectrum(sample, gen, E_AXIS, seed=SEED)
                fr = I.fit_spectrum(E_AXIS, y, sample, st0, free + ["rough:0"], window)
                fm = I.fit_spectrum(E_AXIS, y, sample, st0, free + ["mix:0"], window)
                fn = I.fit_spectrum(E_AXIS, y, sample, st0, free, window)
                good, other = (fr, fm) if truth_kind == "rough" else (fm, fr)
                rows.append({"dose_scale": dose_scale, "truth": truth_kind,
                             "level": level, "sigma_abs_1e15": 100.0 * level,
                             "au_counts": float(y[E_AXIS > 1450].sum()),
                             "D_true_model": good.deviance, "D_other_model": other.deviance,
                             "D_flat": fn.deviance, "delta_D": other.deviance - good.deviance,
                             "Nt_true_model": good.value("Nt:0"), "Nt_other_model": other.value("Nt:0"),
                             "Nt_flat": fn.value("Nt:0"), "fwhm_flat": fn.value("fwhm"),
                             "rough_fit": fr.value("rough:0"), "mix_fit": fm.value("mix:0")})
                r = rows[-1]
                print(f"dose x{dose_scale:<4} truth {truth_kind:5s} level {level:4.2f}  Au counts {r['au_counts']:9.3g}  "
                      f"dD(other-true) {r['delta_D']:8.1f}  dD(flat-true) {r['D_flat'] - r['D_true_model']:8.1f}  "
                      f"Nt: true {r['Nt_true_model']:.1f} other {r['Nt_other_model']:.1f} flat {r['Nt_flat']:.1f}",
                      flush=True)
    with open(os.path.join(RES, "artifacts_ambiguity.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    corr_rows = []
    # (a) Fe in a thin oxide cap vs Fe layer below it (Case A stack with the authors' cap)
    capped = [({"Fe": 0.4, "O": 0.6}, 40.0), ({"Fe": 1.0}, 50.0), ({"Au": 1.0}, 60.0), ({"Cr": 1.0}, 16.0),
              (dict(SIO2), 700.0), ({"Si": 1.0}, 8000.0)]
    y = I.synthetic_spectrum(capped, BASE, E_AXIS, seed=SEED)
    names = ["Nt:0", "Nt:1", "Nt:2", "Nt:3", "Nt:4", "x:4:O", "psr", "fwhm"]
    f = I.fit_spectrum(E_AXIS, y, capped, BASE, names, (480.0, 1650.0))
    est = {e["name"]: e for e in I.estimability(f)}
    corr_rows.append({"pair": "oxide cap Nt vs Fe layer Nt (Case A stack, cap free)",
                      "corr": f.corr[0, 1], "err_a_pct": 100 * f.error("Nt:0") / f.value("Nt:0"),
                      "err_b_pct": 100 * f.error("Nt:1") / f.value("Nt:1"),
                      "status": f"{est['Nt:0']['status']}/{est['Nt:1']['status']}"})
    # (b) resolution vs areal density for thin Au films (signal narrower than the resolution)
    for Nt in (30.0, 60.0, 300.0):
        s = [({"Au": 1.0}, Nt), ({"Si": 1.0}, 8000.0)]
        y = I.synthetic_spectrum(s, BASE, E_AXIS, seed=SEED)
        for dose in ("charge", "substrate"):
            names = ["Nt:0", "fwhm"] + (["psr"] if dose == "substrate" else [])
            f = I.fit_spectrum(E_AXIS, y, s, BASE, names, (700.0, 1650.0))
            corr_rows.append({"pair": f"Au Nt vs FWHM, Au {Nt:.0f}e15 at/cm2 (~{Nt / 5.90:.0f} nm), dose from {dose}",
                              "corr": f.corr[0, 1], "err_a_pct": 100 * f.error("Nt:0") / f.value("Nt:0"),
                              "err_b_pct": 100 * f.error("fwhm") / f.value("fwhm"), "status": ""})
    # (c) dose vs stopping power: a dose fitted from the substrate height scales with the substrate stopping
    s = [({"Au": 1.0}, 100.0), ({"Si": 1.0}, 8000.0)]
    with I.scaled_stopping(1.04):
        y = I.synthetic_spectrum(s, BASE, E_AXIS, seed=SEED)
    f = I.fit_spectrum(E_AXIS, y, s, BASE, ["Nt:0", "psr", "fwhm"], (700.0, 1650.0))
    corr_rows.append({"pair": "data with stopping +4 %, dose fitted from the substrate: dose shift / Au Nt shift (%)",
                      "corr": float("nan"), "err_a_pct": 100 * (f.setup.psr / BASE.psr - 1),
                      "err_b_pct": 100 * (f.value("Nt:0") / 100.0 - 1), "status": "shifts, not errors"})
    for r in corr_rows:
        print(f"{r['pair']:90s} corr {r['corr']:+.3f}  {r['err_a_pct']:7.2f}  {r['err_b_pct']:7.2f}  {r['status']}")
    with open(os.path.join(RES, "artifacts_correlations.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(corr_rows[0]))
        w.writeheader()
        w.writerows(corr_rows)


# ------------------------------------------------------------------------------------------------ figures
def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = list(csv.DictReader(open(os.path.join(RES, "artifacts_matrix.csv"), encoding="utf-8")))
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.2), sharex=False)
    for ax, sys_name in zip(axes, SYSTEMS):
        rs = [r for r in rows if r["system"] == sys_name]
        labels, qs = [], list(SYSTEMS[sys_name][3])
        y0 = 0
        for dose in ("substrate", "charge"):
            for art, _, _ in ARTIFACTS:
                sel = [r for r in rs if r["artifact"] == art and r["dose"] == dose]
                if not sel:
                    continue
                for k, q in enumerate(qs):
                    r = next(r for r in sel if r["quantity"] == q)
                    b = float(r["bias_pct"])
                    visible = float(r["chi2_red"]) > 1.2 * float(r["chi2_red_ref"]) + 0.1
                    ax.barh(y0 + k * 0.8 / len(qs), b, height=0.8 / len(qs), color=f"C{k}",
                            hatch="" if visible else "///", edgecolor="white" if visible else "k", linewidth=0.3)
                labels.append((y0 + 0.4 - 0.4 / len(qs), f"{art} [{'dose fit' if dose == 'substrate' else 'dose fixed'}]"))
                y0 += 1
        ax.set_yticks([p for p, _ in labels], [t for _, t in labels], fontsize=7.5)
        ax.invert_yaxis()
        ax.axvline(0, color="k", lw=0.6)
        ax.set_xlabel("bias of the naive analysis (%)")
        ax.set_title(sys_name, fontsize=10)
        from matplotlib.patches import Patch
        handles = [Patch(color=f"C{k}", label=q) for k, q in enumerate(qs)]
        handles.append(Patch(facecolor="white", edgecolor="k", hatch="///", label="fit looks fine"))
        ax.legend(handles=handles, fontsize=7.5, loc="lower right")
        ax.grid(axis="x", alpha=0.3)
    fig.suptitle("Artifact present in the data but not in the analysis. Hatched: the naive fit still looks fine "
                 "(chi$^2_{red}$ within 20 % of the artifact-free fit)", fontsize=10)
    fig.tight_layout()
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, "fig_m2_art_matrix.png"), dpi=160)

    rows = list(csv.DictReader(open(os.path.join(RES, "artifacts_ambiguity.csv"), encoding="utf-8")))
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, truth in zip(axes, ("rough", "mix")):
        for k, ds in enumerate(("0.1", "1.0", "10.0")):
            sel = [r for r in rows if r["truth"] == truth and r["dose_scale"] == ds]
            x = [float(r["sigma_abs_1e15"]) for r in sel]
            yv = [max(float(r["delta_D"]), 0.1) for r in sel]
            ax.semilogy(x, yv, "o-", color=f"C{k}", label=f"{float(sel[0]['au_counts']):.1e} counts in the Au signal")
        ax.axhline(9, color="k", ls="--", lw=0.8)
        ax.text(x[0], 11, "reference level $\\Delta D$ = 9 (not a calibrated test)", fontsize=8)
        ax.set_xlabel("sigma of the thickness distribution / intermixing profile (1e15 at/cm$^2$)")
        ax.set_ylabel("deviance: wrong model - true model (floor 0.1)")
        ax.set_title("data: rough Au film; fitted as intermixed" if truth == "rough"
                     else "data: intermixed Au/Si; fitted as rough", fontsize=10)
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    fig.suptitle("Roughness or intermixing? 100e15 at/cm$^2$ (17 nm) Au on Si, 1.7 MeV He, 170$^\\circ$, 16 keV FWHM",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_m2_art_ambiguity.png"), dpi=160)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "matrix"
    {"matrix": matrix, "ambiguity": ambiguity, "plot": plot}[cmd]()
