"""
validate_real_data.py -- run the Member 2 inverse analysis on every standard-RBS spectrum of the HZDR
dataset (RODARE 1858) and compare with the authors' SIMNRA results.

usage:  python validate_real_data.py run  ../data/real_hzdr   all 46 spectra, solid and gas O (~30 min, 2 cores)
        python validate_real_data.py cap  ../data/real_hzdr   oxide-cap sensitivity, 8 spectra x 3 (~10 min)
        python validate_real_data.py fwhm ../data/real_hzdr   resolution fixed at the header value (16-17 keV),
                                                              solid O (~15 min)
        python validate_real_data.py windows ../data/real_hzdr  how closely the authors' SIMNRA simulation follows
                                                              the measured counts in the Au and Fe windows, and the
                                                              area-check difference this predicts (seconds; needs
                                                              the CSV of 'run')
        python validate_real_data.py plot                     figures from the saved CSV
Data: Nichterwitz et al., RODARE (2022), https://doi.org/10.14278/rodare.1858, CC BY 4.0.
"""
import csv, glob, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_CSV = os.path.join(HERE, "..", "docs", "results", "real_data_results.csv")
FIELDS = ["sample", "theta", "Au", "dAu", "ref_Au", "Au_area", "Fe", "dFe", "ref_Fe", "Fe_total", "Fe_total_area",
          "ref_Fe_total", "Cr", "dCr", "ref_Cr", "SiO2", "dSiO2", "ref_SiO2", "O_Si", "dO_Si", "psr", "ref_psr",
          "fwhm_fit", "chi2_red", "success", "usable", "not_determined", "n_counts", "has_cap", "warnings", "oxygen",
          "folder"]
OUT_CSV_FWHM = os.path.join(HERE, "..", "docs", "results", "real_data_results_fwhm_header.csv")


def find_pairs(root):
    """(raw spectrum, SIMNRA file) pairs for the standard vacuum RBS measurements whose SIMNRA file holds
    a fitted target ending in a Si substrate (excludes the liquid-cell runs behind a SiN window)."""
    from spectrum_io import read_simnra_nra
    pairs = []
    for nra in sorted(glob.glob(os.path.join(root, "18_0[46]_*", "**", "*RBS.nra"), recursive=True)):
        try:
            layers = read_simnra_nra(nra)["layers"]
        except (ValueError, IndexError, StopIteration):
            continue
        if (len(layers) < 3 or layers[-1][1] != {"Si": 1.0}
                or any({"Si", "N"} <= set(c) for _, c in layers)):
            continue
        base = nra[:-len("_RBS.nra")]
        for raw in (base + ".txt", base):
            if os.path.isfile(raw):
                pairs.append((raw, nra))
                break
    return pairs


def _one(args):
    raw, nra, phase, root = args[:4]
    fit_fwhm = args[4] if len(args) > 4 else True
    import rbs_inverse as I
    import real_data as RD
    I.set_oxygen_stopping(phase)
    try:
        r = RD.analyse(raw, nra, fit_fwhm=fit_fwhm)
    except Exception as ex:                       # keep going; report the failure
        return {"sample": os.path.basename(raw), "error": repr(ex)}
    f = r["fit"]
    rel = os.path.relpath(raw, root).replace(os.sep, "/")     # "/" on every system
    row = {"sample": os.path.basename(raw).replace("_random.txt", "").replace(".txt", ""), "theta": r["theta"], "psr": f.setup.psr, "ref_psr": r["ref_psr"],
           "chi2_red": f.chi2_red, "oxygen": phase, "folder": rel.rsplit("/", 1)[0] if "/" in rel else ""}
    for k in ("Au", "Fe", "Cr", "SiO2", "O_Si"):
        if k in r:
            row[k], row["d" + k] = r[k]
            if "ref_" + k in r:
                row["ref_" + k] = r["ref_" + k]
    for k in ("Au_area", "Fe_total", "Fe_total_area", "ref_Fe_total", "fwhm_fit", "success", "usable", "n_counts",
              "has_cap"):
        row[k] = r.get(k)
    row["not_determined"] = " ".join(r.get("not_determined", []))
    row["warnings"] = " | ".join(r.get("warnings", []))
    return row


def _cap(args):
    raw, nra, factor = args
    import real_data as RD
    r = RD.analyse(raw, nra, cap_factor=factor)
    return {"sample": os.path.basename(raw).replace("_random.txt", "").replace(".txt", ""), "cap_factor": factor,
            "Au": r["Au"][0], "Fe_total": r["Fe_total"], "Fe": r["Fe"][0], "SiO2": r["SiO2"][0],
            "O_Si": r["O_Si"][0], "chi2_red": r["fit"].chi2_red, "success": r["success"], "usable": r["usable"]}


def cap_sensitivity(root, n=8, factors=(0.75, 1.0, 1.25)):
    """Refit capped samples with the fixed oxide cap scaled by 0.75 / 1 / 1.25."""
    from multiprocessing import Pool
    from spectrum_io import read_simnra_nra
    pairs = [p for p in find_pairs(root) if any(set(c) == {"Fe", "O"} for _, c in read_simnra_nra(p[1])["layers"])]
    pick = pairs[:: max(1, len(pairs) // n)][:n]
    jobs = [(raw, nra, f) for raw, nra in pick for f in factors]
    with Pool(max(1, os.cpu_count() or 1)) as pool:
        rows = pool.map(_cap, jobs)
    out = os.path.join(HERE, "..", "docs", "results", "real_data_cap_sensitivity.csv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", out)


WINDOWS = {"Au": (1500.0, 1600.0), "Fe": (1240.0, 1310.0)}     # keV, on SIMNRA's energy calibration


def screening(sym, E_keV, Z1=2):
    """L'Ecuyer electron-screening factor of the Rutherford cross section, 1 - 0.049 Z1 Z2^(4/3) / E[keV]
    (the correction SIMNRA applies by default; rbs_sim's cross section has none)."""
    import rbs_sim as R
    return 1.0 - 0.049 * Z1 * R.ELEMENTS[sym][0] ** (4.0 / 3.0) / E_keV


def simnra_windows(root, csv_path=OUT_CSV):
    """For each SIMNRA project: (simulated - measured) / measured counts in the Au and Fe windows, and the
    difference of our area check from SIMNRA's areal density that this predicts:
        Nt_area / Nt_SIMNRA - 1  ~  (measured / simulated) x (dose_SIMNRA / dose_ours) x F_screening - 1,
    with F_screening = sigma_screened / sigma_unscreened at E0. An approximate decomposition: the three factors
    are taken as independent and the window sums stand for the element signals (the Fe window also holds
    some Cr counts)."""
    import rbs_inverse as I
    from spectrum_io import read_simnra_nra
    ours = {}
    for r in csv.DictReader(open(csv_path, encoding="utf-8")):
        if r.get("oxygen") == "solid":
            ours[(r["folder"], r["sample"])] = r
    rows = []
    for raw, nra in find_pairs(root):
        d = read_simnra_nra(nra)
        rel = os.path.relpath(raw, root).replace(os.sep, "/")
        key = (rel.rsplit("/", 1)[0] if "/" in rel else "",
               os.path.basename(raw).replace("_random.txt", "").replace(".txt", ""))
        if key not in ours:
            continue
        ch_e, y_e = d["exp"]
        ch_s, y_s = d["sim"]
        cal = lambda ch: d["offset_keV"] + d["keV_per_ch"] * ch + d["quad"] * ch ** 2
        row = {"folder": key[0], "sample": key[1], "theta": d["theta"]}
        dose = float(ours[key]["ref_psr"]) / float(ours[key]["psr"])
        for el, (lo, hi) in WINDOWS.items():
            m_e, m_s = (cal(ch_e) >= lo) & (cal(ch_e) <= hi), (cal(ch_s) >= lo) & (cal(ch_s) <= hi)
            exp_c, sim_c = y_e[m_e].sum(), y_s[m_s].sum()
            row[f"{el}_sim_minus_exp"] = sim_c / exp_c - 1
            row[f"{el}_predicted_area_diff"] = (exp_c / sim_c) * dose * screening(el, d["E0"]) - 1
            area = float(ours[key]["Au_area" if el == "Au" else "Fe_total_area"])
            ref = float(ours[key]["ref_Au" if el == "Au" else "ref_Fe_total"])
            row[f"{el}_observed_area_diff"] = area / ref - 1
        row["dose_ours_vs_simnra"] = 1 / dose - 1
        rows.append(row)
    out = os.path.join(HERE, "..", "docs", "results", "real_data_simnra_windows.csv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    med = lambda k: 100 * float(np.median([r[k] for r in rows]))
    mean = lambda k: 100 * float(np.mean([r[k] for r in rows]))
    print(f"{len(rows)} projects; screening factor at E0: Au {screening('Au', 1700):.4f}, Fe {screening('Fe', 1700):.4f}")
    for el in WINDOWS:
        n_low = sum(r[f"{el}_sim_minus_exp"] < -0.03 for r in rows)
        n_high = sum(r[f"{el}_sim_minus_exp"] > 0.03 for r in rows)
        print(f"{el}: SIMNRA simulation minus measured counts, median {med(el + '_sim_minus_exp'):+.2f} % "
              f"(below -3 %: {n_low}, above +3 %: {n_high}); predicted area-check difference median "
              f"{med(el + '_predicted_area_diff'):+.1f} %, mean {mean(el + '_predicted_area_diff'):+.1f} %; observed mean "
              f"{mean(el + '_observed_area_diff'):+.1f} %")
    print(f"dose ours vs SIMNRA: mean {mean('dose_ours_vs_simnra'):+.2f} %, wrote {out}")


def run(root, phases=("solid", "gas"), fit_fwhm=True, out_csv=OUT_CSV):
    from multiprocessing import Pool
    pairs = find_pairs(root)
    print(f"{len(pairs)} spectra")
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    jobs = [(raw, nra, ph, root, fit_fwhm) for ph in phases for raw, nra in pairs]
    with Pool(max(1, os.cpu_count() or 1)) as pool, open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS + ["error"], extrasaction="ignore")
        w.writeheader()
        for row in pool.imap_unordered(_one, jobs):
            w.writerow(row)
            fh.flush()
            print(row.get("sample"), row.get("oxygen"), row.get("error", ""), flush=True)


if __name__ == "__main__":
    sys.path.insert(0, HERE)
    if sys.argv[1] == "run":
        run(sys.argv[2])
    elif sys.argv[1] == "cap":
        cap_sensitivity(sys.argv[2])
    elif sys.argv[1] == "windows":
        simnra_windows(sys.argv[2])
    elif sys.argv[1] == "fwhm":
        run(sys.argv[2], phases=("solid",), fit_fwhm=False, out_csv=OUT_CSV_FWHM)
    elif sys.argv[1] == "plot":
        import plot_results
        plot_results.real_data(OUT_CSV)
