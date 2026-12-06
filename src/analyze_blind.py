"""
analyze_blind.py -- blind analysis of the test spectra in ../data/test_spectra (Member 2, Obj. 2 & 3).

For every spectrum the analysis uses only what the CSV header tells the analyst. The workflow is the
one a user would follow in the Streamlit page:
  1. find the edges, identify the surface element(s) from their energies (literature-type candidate list)
  2. Objective 2: areal density by the width method, the area method and the full-spectrum fit
     Objective 3: atomic ratio from peak areas / cross sections, and from the fit with free composition
  3. uncertainty budget: counting statistics + stopping power (4 %) + dose x solid angle (3 %)
     + detector resolution / background choices, each propagated by repeating the analysis
  4. only then compare with answers.json.

usage: python analyze_blind.py   -> ../docs/results/blind_results.csv, prints a table
"""
import csv, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rbs_inverse as I
import rbs_sim as R
from spectrum_io import load_spectrum_csv

DATA = os.path.join(HERE, "..", "data", "test_spectra")
OUT = os.path.join(HERE, "..", "docs", "results")
REL_STOPPING = 0.04      # 1-sigma stopping-power uncertainty for He (assumed; see README)
REL_DOSE = 0.03          # 1-sigma uncertainty of charge x solid angle (assumed; see README)
SUB = ({"Si": 1.0}, 12000.0)


def read_case(path):
    hdr = {}
    for line in open(path, encoding="utf-8"):
        if line.startswith("#") and "=" in line:
            k, v = line[1:].split("=", 1)
            hdr[k.strip()] = v.strip()
    E, y = load_spectrum_csv(path)
    st = I.Setup(E0_keV=float(hdr["E0_keV"]), theta_deg=float(hdr["theta_deg"]), alpha_deg=float(hdr["alpha_deg"]),
                 psr=float(hdr["psr"]), fwhm_keV=float(hdr["fwhm_keV"]))
    return E, y, st


def has_stopping(sym):
    return sym in R.STOPPING_TABLES


def identify(E, y, st, window):
    """Surface-edge energy in window -> candidates. Returns (chosen element, identification dict)."""
    E_s, how = I.surface_edge(E, y, window, st.fwhm_keV)
    ident = I.identify_element(E_s, st, I.COMMON_FILM_ELEMENTS + ["O", "N", "C", "Si"], sigma_E_keV=3.0)
    usable = [m[0] for m in ident["matches"] if has_stopping(m[0])]
    ident.update(E_edge=E_s, edge_method=how, usable=usable)
    return (usable[0] if usable else None), ident


def fit_nt(E, y, sample, st, free, window, stopping=1.0):
    with I.scaled_stopping(stopping):
        return I.fit_spectrum(E, y, sample, st, free, window)


def row(case, qty, method, est, stat, sys_stop=0.0, sys_dose=0.0, sys_other=0.0, note=""):
    tot = float(np.sqrt(stat ** 2 + sys_stop ** 2 + sys_dose ** 2 + sys_other ** 2))
    return {"case": case, "quantity": qty, "method": method, "estimate": est, "stat": stat,
            "sys_stopping": sys_stop, "sys_dose": sys_dose, "sys_other": sys_other, "total": tot, "note": note}


# ---------------------------------------------------------------------------------- Objective 2
def single_film(case, E, y, st):
    rows, info = [], {}
    edges = I.find_edges(E, y, st.fwhm_keV)
    lo = edges[1]["E_edge"] + 2 * st.fwhm_keV if len(edges) > 1 else 0.6 * st.E0_keV
    window = (lo, st.E0_keV + 3 * st.fwhm_keV)
    el, ident = identify(E, y, st, window)
    info["ident"] = ident
    comp = {el: 1.0}
    ed = I.signal_edges(E, y, window)
    fit_win = (0.45 * st.E0_keV, st.E0_keV + 3 * st.fwhm_keV)
    Nt0 = I.areal_density_from_area(ed["area"], el, comp, st)
    free = ["Nt:0", "offset", "fwhm"]
    f = fit_nt(E, y, [(comp, Nt0), SUB], st, free, fit_win)
    Nt_fit = f.value("Nt:0")

    # width method (valid only if the signal is wider than ~2 detector FWHM). The half-maximum width
    # still reads high when the signal is only a few FWHM wide; that resolution bias is estimated by
    # applying the same procedure to the noise-free best-fit spectrum and kept as a systematic.
    if ed["width"] > 2 * st.fwhm_keV:
        Nt_w = I.areal_density_from_width(ed["width"], comp, st)
        boot = []
        mu_full = I.model_spectrum(f.sample, f.setup, E + f.value("offset"))
        for b in range(15):
            yb = I.poisson_sample(mu_full, seed=500 + b)
            boot.append(I.areal_density_from_width(I.signal_edges(E, yb, window)["width"], comp, st))
        res_bias = I.areal_density_from_width(I.signal_edges(E, mu_full, window)["width"], comp, st) - Nt_fit
        with I.scaled_stopping(1 + REL_STOPPING):
            Nt_w_s = I.areal_density_from_width(ed["width"], comp, st)
        rows.append(row(case, "Nt", "width", Nt_w, float(np.std(boot, ddof=1)), abs(Nt_w_s - Nt_w),
                        sys_other=abs(res_bias), note=f"resolution bias estimate {res_bias:+.2f}"))
    else:
        rows.append(row(case, "Nt", "width", np.nan, np.nan,
                        note=f"signal width {ed['width']:.1f} keV < 2 x FWHM: below resolution"))

    # area method
    Nt_a = I.areal_density_from_area(ed["area"], el, comp, st)
    with I.scaled_stopping(1 + REL_STOPPING):
        Nt_a_s = I.areal_density_from_area(ed["area"], el, comp, st)
    alt = [s for s in ident["usable"] if s != el]
    id_shift, id_note = 0.0, ""
    if alt:
        Nt_a_alt = I.areal_density_from_area(ed["area"], alt[0], {alt[0]: 1.0}, st)
        id_shift, id_note = abs(Nt_a_alt - Nt_a), f"if the film were {alt[0]}: Nt = {Nt_a_alt:.2f}"
    rows.append(row(case, "Nt", "area", Nt_a, Nt_a / np.sqrt(ed["area"]), abs(Nt_a_s - Nt_a), REL_DOSE * Nt_a,
                    id_shift, id_note))

    # full-spectrum fit, dose fixed to the nominal value
    f_s = fit_nt(E, y, f.sample, st, free, fit_win, stopping=1 + REL_STOPPING)
    st_d = I.Setup(**{**st.__dict__, "psr": st.psr * (1 + REL_DOSE)})
    f_d = fit_nt(E, y, f.sample, st_d, free, fit_win)
    other, note = 0.0, ""
    alt = [s for s in ident["usable"] if s != el]
    if alt:                                     # candidate the edge cannot exclude
        f_alt = fit_nt(E, y, [({alt[0]: 1.0}, Nt_fit), SUB], st, free, fit_win)
        other = abs(f_alt.value("Nt:0") - Nt_fit)
        note = f"if the film were {alt[0]}: Nt = {f_alt.value('Nt:0'):.2f}"
    rows.append(row(case, "Nt", "fit (dose known)", Nt_fit, f.error("Nt:0"), abs(f_s.value("Nt:0") - Nt_fit),
                    abs(f_d.value("Nt:0") - Nt_fit), other, note))

    # full-spectrum fit, dose taken from the Si substrate signal
    free_p = ["Nt:0", "psr", "offset", "fwhm"]
    g = fit_nt(E, y, f.sample, st, free_p, fit_win)
    g_s = fit_nt(E, y, g.sample, g.setup, free_p, fit_win, stopping=1 + REL_STOPPING)
    g_other = 0.0
    if alt:
        g_alt = fit_nt(E, y, [({alt[0]: 1.0}, g.value("Nt:0")), SUB], g.setup, free_p, fit_win)
        g_other = abs(g_alt.value("Nt:0") - g.value("Nt:0"))
    rows.append(row(case, "Nt", "fit (dose from substrate)", g.value("Nt:0"), g.error("Nt:0"),
                    abs(g_s.value("Nt:0") - g.value("Nt:0")), sys_other=g_other,
                    note=f"fitted dose / nominal = {g.value('psr') / st.psr:.4f}"))
    info.update(element=el, fit=f, window=window, offset=f.value("offset"), fwhm_fit=f.value("fwhm"))
    return rows, info


# ---------------------------------------------------------------------------------- Objective 3
def alloy(case, E, y, st):
    rows, info = [], {}
    w = st.fwhm_keV
    edges = I.find_edges(E, y, w)
    e1, e2 = edges[0]["E_edge"], edges[1]["E_edge"]
    sub_lo = edges[2]["E_edge"] + 2 * w if len(edges) > 2 else 0.6 * st.E0_keV
    el_a, id_a = identify(E, y, st, (e2 + 1.5 * w, st.E0_keV + 3 * w))
    el_b, id_b = identify(E, y, st, (sub_lo, e2 + 1.5 * w))
    info.update(ident_a=id_a, ident_b=id_b, elements=(el_a, el_b))
    # full-spectrum fit first: it also tells us whether the two signals are separated at all
    A_tot = y[(E >= sub_lo) & (E <= st.E0_keV + 3 * w)].sum()
    Nt0 = A_tot / (0.5 * (I.sigma(el_a, st.E0_keV, st) + I.sigma(el_b, st.E0_keV, st))) * st.cos_a / st.psr / 1e15
    free = ["Nt:0", f"x:0:{el_a}", "offset", "fwhm"]
    win = (0.45 * st.E0_keV, st.E0_keV + 3 * w)
    f = fit_nt(E, y, [({el_a: 0.5, el_b: 0.5}, Nt0), SUB], st, free, win)
    f_s = fit_nt(E, y, f.sample, st, free, win, stopping=1 + REL_STOPPING)
    f_d = fit_nt(E, y, f.sample, I.Setup(**{**st.__dict__, "psr": st.psr * (1 + REL_DOSE)}), free, win)
    xa = f"x:0:{el_a}"
    # area ratio only if the fitted model says the two signal bands do not overlap
    # (each element checked separately: share of its counts outside its window, and other elements' counts
    # inside it, both below 1 %)
    ov = I.overlap_check(f.sample, f.setup, E + f.value("offset"), 0, el_a, el_b)
    leak, off = ov["worst"], f.value("offset")
    split = ov["split"] - off                    # back to the data energy axis
    info.update(split=split, leak=leak, overlap=ov)
    if ov["ok"]:
        a_hi, b_lo = ov["window_a"][1] - off, ov["window_b"][0] - off
        A_a = y[(E >= split) & (E <= a_hi)].sum()
        A_b = y[(E >= b_lo) & (E < split)].sum()
        r, dr = I.atomic_ratio_from_areas(A_a, A_b, el_a, el_b, st)
        x, dx = r / (1 + r), dr / (1 + r) ** 2
        shifts = []
        for d in (-w, w):                         # sensitivity to where the two peaks are split
            Aa = y[(E >= split + d) & (E <= a_hi)].sum()
            Ab = y[(E >= b_lo) & (E < split + d)].sum()
            rr = I.atomic_ratio_from_areas(Aa, Ab, el_a, el_b, st)[0]
            shifts.append(abs(rr / (1 + rr) - x))
        rows.append(row(case, f"x_{el_a}", "area ratio", x, dx, sys_other=max(shifts),
                        note=f"split {split:.0f} keV +/- 1 FWHM; worst per-element overlap {100 * leak:.2f} %"))
    else:
        rows.append(row(case, f"x_{el_a}", "area ratio", np.nan, np.nan,
                        note=f"signals overlap ({100 * leak:.1f} % for the worse element): area ratio not used"))
    rows.append(row(case, f"x_{el_a}", "fit", f.value(xa), f.error(xa), abs(f_s.value(xa) - f.value(xa)),
                    abs(f_d.value(xa) - f.value(xa))))
    rows.append(row(case, "Nt", "fit (dose known)", f.value("Nt:0"), f.error("Nt:0"),
                    abs(f_s.value("Nt:0") - f.value("Nt:0")), abs(f_d.value("Nt:0") - f.value("Nt:0"))))
    info["fit"] = f
    return rows, info


def oxide(case, E, y, st):
    rows, info = [], {}
    edges = I.find_edges(E, y, st.fwhm_keV)
    top, mid, low = edges[0], edges[1], edges[-1]
    el_m, id_m = identify(E, y, st, (mid["E_edge"] + 2 * st.fwhm_keV, st.E0_keV + 3 * st.fwhm_keV))
    # a light-element edge sits on the sloping substrate signal, so its position is less certain
    id_light = I.identify_element(low["E_edge"], st, ["C", "N", "O", "F", "Na", "Mg", "Al"], sigma_E_keV=6.0)
    el_l = id_light["matches"][0][0] if id_light["matches"] else id_light["nearest"][0]
    # the middle edge: substrate Si, pushed down by the energy lost in the film
    shift = I.K("Si", st) * st.E0_keV - mid["E_edge"]
    info.update(ident_metal=id_m, ident_light=id_light, elements=(el_m, el_l), substrate_shift=shift,
                edges=[e["E_edge"] for e in edges])
    # light element: area above a straight background drawn under its peak (Si substrate continuum)
    w = st.fwhm_keV
    lo_bg = (E > low["E_edge"] - 6 * w) & (E < low["E_edge"] - 4.5 * w)
    hi_bg = (E > low["E_edge"] + 1.5 * w) & (E < low["E_edge"] + 3 * w)
    pk = (E >= low["E_edge"] - 4.5 * w) & (E <= low["E_edge"] + 1.5 * w)
    pfit = np.polyfit(np.r_[E[lo_bg], E[hi_bg]], np.r_[y[lo_bg], y[hi_bg]], 1)
    bg = np.polyval(pfit, E[pk])
    A_l = float((y[pk] - bg).sum())
    dA_l = float(np.sqrt(y[pk].sum() + bg.sum()))
    win_m = (mid["E_edge"] + 2 * w, st.E0_keV + 3 * w)
    A_m = float(y[(E >= win_m[0]) & (E <= win_m[1])].sum())
    r = (A_l / I.sigma(el_l, st.E0_keV, st)) / (A_m / I.sigma(el_m, st.E0_keV, st))
    dr = r * np.sqrt((dA_l / A_l) ** 2 + 1 / A_m)
    rows.append(row(case, f"{el_l}/{el_m}", "area ratio (linear background)", r, dr,
                    note="background under the O peak drawn as a straight line"))
    x0 = r / (1 + r)
    comp = {el_m: 1 - x0, el_l: x0}
    Nt0 = A_m / I.sigma(el_m, st.E0_keV, st) * st.cos_a / st.psr / 1e15 / (1 - x0)
    free = ["Nt:0", f"x:0:{el_l}", "offset", "fwhm"]
    win = (0.3 * st.E0_keV, st.E0_keV + 3 * w)
    f = fit_nt(E, y, [(comp, Nt0), SUB], st, free, win)
    xl = f"x:0:{el_l}"
    to_ratio = lambda q: q / (1 - q)
    f_s = fit_nt(E, y, f.sample, st, free, win, stopping=1 + REL_STOPPING)
    f_d = fit_nt(E, y, f.sample, I.Setup(**{**st.__dict__, "psr": st.psr * (1 + REL_DOSE)}), free, win)
    with I.oxygen_phase("gas"):
        f_g = fit_nt(E, y, f.sample, st, free, win)
    rr = to_ratio(f.value(xl))
    rows.append(row(case, f"{el_l}/{el_m}", "fit", rr, f.error(xl) / (1 - f.value(xl)) ** 2,
                    abs(to_ratio(f_s.value(xl)) - rr), abs(to_ratio(f_d.value(xl)) - rr),
                    abs(to_ratio(f_g.value(xl)) - rr), note=f"gas-phase O stopping gives {to_ratio(f_g.value(xl)):.3f}"))
    rows.append(row(case, "Nt", "fit (dose known)", f.value("Nt:0"), f.error("Nt:0"),
                    abs(f_s.value("Nt:0") - f.value("Nt:0")), abs(f_d.value("Nt:0") - f.value("Nt:0")),
                    abs(f_g.value("Nt:0") - f.value("Nt:0")), note="other = gas vs solid O stopping"))
    info["fit"] = f
    return rows, info


def main():
    cases = {"blind_A": single_film, "blind_B": single_film, "blind_C": single_film,
             "blind_D": alloy, "blind_E": oxide}
    rows, infos = [], {}
    for case, fn in cases.items():
        E, y, st = read_case(os.path.join(DATA, case + ".csv"))
        r, info = fn(case, E, y, st)
        rows += r
        infos[case] = info
        print(case, "done", flush=True)

    import pickle
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "blind_rows.pkl"), "wb") as fh:      # keep results before comparing
        pickle.dump({"rows": rows, "infos": {c: {k: v for k, v in inf.items() if k != "fit"} for c, inf in infos.items()}}, fh)

    # ---- only now: compare with the hidden truth ----
    ans = json.load(open(os.path.join(DATA, "answers.json"), encoding="utf-8"))
    for rw in rows:
        a = ans[rw["case"]]
        q = rw["quantity"]
        if q == "Nt":
            truth = a["Nt_1e15"]
        elif q.startswith("x_"):
            truth = a["film"].get(q[2:], np.nan)
        else:                                          # ratio like O/Ti
            num, den = q.split("/")
            truth = a["film"][num] / a["film"][den]
        rw["truth"] = truth
        rw["z"] = (rw["estimate"] - truth) / rw["total"] if rw["total"] and np.isfinite(rw["estimate"]) else np.nan
        rw["rel_error_%"] = 100 * (rw["estimate"] / truth - 1) if np.isfinite(rw["estimate"]) else np.nan
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "blind_results.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(OUT, "blind_identification.json"), "w", encoding="utf-8") as fh:
        json.dump({c: {k: (v if not hasattr(v, "table") else None) for k, v in inf.items() if k != "fit"}
                   for c, inf in infos.items()}, fh, indent=1, default=float)
    for rw in rows:
        print(f"{rw['case']:8s} {rw['quantity']:6s} {rw['method']:28s} est {rw['estimate']:9.4g} +/- {rw['total']:.3g}"
              f"  truth {rw['truth']:9.4g}  err {rw['rel_error_%']:+6.2f}%  z {rw['z']:+5.2f}  {rw['note']}")


if __name__ == "__main__":
    main()
