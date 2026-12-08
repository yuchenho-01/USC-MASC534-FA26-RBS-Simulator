"""
robustness.py -- robustness indicator for published RBS claims (MASC 534, Member 2).

    R = |claimed effect| / sqrt( sum of the squared uncertainty terms that do NOT cancel for this claim )

    R >= 3        robust: the claim survives the artifacts considered
    1 <= R < 3    marginal: the claim needs the extra measurement or information named in the comment
    R < 1         not supported by the RBS data alone

Which terms enter depends on the kind of claim:
  * absolute claim (an areal density, a thickness, a stoichiometry): every term with its mean shift;
  * relative claim (sample A against sample B, measured and analysed the same way): only the part of each
    systematic shift that differs between spectra (its spectrum-to-spectrum SD, x sqrt(2) for a difference of
    two spectra) plus the counting statistics of both spectra. Common scale factors (stopping power, a
    common dose calibration, screening) cancel.

usage: python robustness.py      -> docs/results/robustness.csv (needs caseA_relative.csv)
"""
import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "docs", "results")


def robustness(effect, terms):
    """terms: {name: 1-sigma value in the units of effect}. Returns (R, combined sigma, verdict)."""
    s = float(np.sqrt(sum(v ** 2 for v in terms.values())))
    R = abs(effect) / s if s > 0 else np.inf
    verdict = "robust" if R >= 3 else ("marginal" if R >= 1 else "not supported by RBS alone")
    return R, s, verdict


def minimum_effect(terms, R=3.0):
    """Smallest effect that reaches the given R with these uncertainty terms."""
    return R * float(np.sqrt(sum(v ** 2 for v in terms.values())))


def _load(name):
    p = os.path.join(RES, name)
    return list(csv.DictReader(open(p, encoding="utf-8"))) if os.path.exists(p) else []


def case_a():
    """Total Fe of the HZDR standard-RBS samples (Case A; the in situ liquid-cell spectra are not covered): uncertainty terms for an absolute value and for a
    sample-to-sample comparison. The oxide cap (+-25 %) and the choice of interface model (rough Au or
    intermixed interfaces, which fit about equally well) are treated as uncertainties; screening, solid-phase
    oxygen and a fitted resolution are corrections we apply, not uncertainties."""
    rel = _load("caseA_relative.csv")
    get = lambda sysname, q, col: [float(r[col]) for r in rel if r["systematic"].startswith(sysname) and r["quantity"] == q]
    rows = []
    for q, stat in (("Fe_total", 1.2), ("Au", 0.2)):
        cap_abs = np.mean(np.abs(get("oxide cap", q, "absolute_shift_pct"))) if get("oxide cap", q, "absolute_shift_pct") else 0.0
        cap_sd = np.max(get("oxide cap", q, "relative_spread_pct")) if get("oxide cap", q, "relative_spread_pct") else 0.0
        mod_abs = get("screening + ", q, "absolute_shift_pct")
        mod_sd = get("screening + ", q, "relative_spread_pct")
        scr = get("screening", q, "absolute_shift_pct")
        scr_only = scr[0] if scr else 0.0
        # model terms relative to the screened fit: shift of each interface model minus the screening shift
        model_abs = float(np.max(np.abs(np.array(mod_abs) - scr_only))) if mod_abs else 0.0
        model_sd = float(np.max(mod_sd)) if mod_sd else 0.0
        absolute = {"counting statistics": stat, "stopping power (dose from substrate)": 4.0,
                    "oxide cap +-25 %": cap_abs, "interface model (rough / intermixed)": model_abs}
        relative = {"counting statistics, two spectra": stat * np.sqrt(2),
                    "oxide cap, spectrum-to-spectrum": cap_sd * np.sqrt(2),
                    "interface model, spectrum-to-spectrum": model_sd * np.sqrt(2)}
        for kind, terms in (("absolute", absolute), ("relative", relative)):
            rows.append({"case": "A (Nichterwitz 2022, HZDR spectra)", "claim": f"{q}: {kind} value",
                         "terms": "; ".join(f"{k} {v:.2f} %" for k, v in terms.items()),
                         "combined_sigma": float(np.sqrt(sum(v ** 2 for v in terms.values()))),
                         "minimum_effect_R3": minimum_effect(terms), "unit": "%",
                         "effect": "", "R": "", "verdict": "smallest difference that would be robust (R = 3)",
                         "note": f"standard (vacuum) spectra only, not the in situ liquid-cell spectra of the paper's Fig. 4; "
                                 f"screening correction applied: {scr_only:+.2f} % (not an uncertainty)"})
    return rows


def main():
    rows = case_a()
    with open(os.path.join(RES, "robustness.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        R = f"R = {float(r['R']):.2f}" if r["R"] != "" else ""
        print(f"{r['case']:36s} {r['claim']:46s} sigma {float(r['combined_sigma']):5.2f} {r['unit']:3s} "
              f"min effect (R=3) {float(r['minimum_effect_R3']):5.2f} {r['unit']}  {R} {r['verdict']}")


if __name__ == "__main__":
    main()
