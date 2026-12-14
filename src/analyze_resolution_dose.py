"""Compare RBS resolution, actual dose, and assumed dose on synthetic Au/Si."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import rbs_inverse as inverse
from demo_detection_limit import AU_DENSITY, BACKGROUND, au_si
from validate_thickness import E, FILM_WINDOW, FIT_WINDOW, SETUP, au

ROOT = Path(__file__).resolve().parents[1]
SOLID_ANGLE_MSR = 5.0
REFERENCE_CHARGE_UC = 10.0
LOD_RESOLUTION_CHARGE_UC = 0.10
FILM = au(20)
NT_TRUE = FILM[0][1]


def group_table(filename, field):
    groups = {}
    with filename.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            values = {key: float(value) for key, value in row.items()}
            groups.setdefault(values[field], []).append(values)
    return sorted(groups.items())


def values(rows, field):
    return np.array([row[field] for row in rows])


def mean_bias(rows, field):
    return float(np.mean(100 * (values(rows, field) / values(rows, "Nt_true") - 1)))


def lod(charge, fwhm):
    psr = inverse.psr_from_charge(charge, SOLID_ANGLE_MSR, charge_state=1)
    model = au_si(replace(SETUP, psr=psr, fwhm_keV=fwhm), BACKGROUND)
    limit = model.limit()
    if limit is None or not np.isclose(model.probability(limit), 0.95, atol=1e-6):
        raise RuntimeError(f"No verified 95% power crossing for {charge} µC, {fwhm} keV")
    return {
        "lod_blank_counts": model.decision.background_counts,
        "lod_threshold_counts": model.decision.threshold_counts,
        "lod_false_positive": model.decision.false_positive,
        "lod_atoms_cm2": limit,
        "lod_equivalent_nm": model.equivalent_nm(limit, AU_DENSITY),
    }


def resolution_scan(results_dir):
    rows, spectra = [], {}
    for fwhm, group in group_table(results_dir / "thickness_C_resolution.csv", "fwhm_true"):
        setup = replace(SETUP, fwhm_keV=fwhm)
        _, parts = inverse.model_spectrum(FILM, setup, E, by_element=True)
        au_counts = parts["Au"]
        spectra[fwhm] = au_counts
        rows.append({
            "true_fwhm_keV": fwhm,
            "thickness_scan_charge_uC": REFERENCE_CHARGE_UC,
            "lod_scan_charge_uC": LOD_RESOLUTION_CHARGE_UC,
            "replicates": len(group),
            "au_peak_counts_per_2keV_channel": float(au_counts.max()),
            "au_total_counts": float(au_counts.sum()),
            "mean_half_max_width_keV": float(values(group, "measured_width").mean()),
            "width_bias_pct": mean_bias(group, "width"),
            "area_bias_pct": mean_bias(group, "area"),
            "fit_known_fwhm_bias_pct": mean_bias(group, "fit"),
            "fit_assumed_15keV_bias_pct": mean_bias(group, "fit_assumed15"),
            "fit_free_fwhm_bias_pct": mean_bias(group, "fit_fwhm_free"),
            **lod(LOD_RESOLUTION_CHARGE_UC, fwhm),
        })
    return rows, spectra


def actual_dose_scan(results_dir):
    rows = []
    for factor, group in group_table(results_dir / "thickness_B_dose.csv", "dose_factor"):
        charge = factor * REFERENCE_CHARGE_UC
        fits = values(group, "fit")
        truth = values(group, "Nt_true")
        rows.append({
            "actual_charge_factor": factor,
            "actual_charge_uC": charge,
            "fwhm_keV": SETUP.fwhm_keV,
            "replicates": len(group),
            "expected_au_counts": float(values(group, "peak_counts").mean()),
            "fit_bias_pct": mean_bias(group, "fit"),
            "fit_empirical_sd_pct_of_truth": float(np.std(100 * fits / truth, ddof=1)),
            "fit_mean_predicted_sigma_pct_of_truth": float(np.mean(100 * values(group, "fit_err") / truth)),
            **lod(charge, SETUP.fwhm_keV),
        })
    return rows


def calibration_scan():
    # Keep the same deterministic expected spectrum for every assumed dose.
    expected = inverse.model_spectrum(FILM, SETUP, E)
    lo, hi = FILM_WINDOW
    area = expected[(E >= lo) & (E <= hi)].sum()
    rows = []
    for factor in (0.8, 0.9, 1.0, 1.1, 1.2):
        assumed = replace(SETUP, psr=SETUP.psr * factor)
        area_nt = inverse.areal_density_from_area(area, "Au", FILM[0][0], assumed)
        fit = inverse.fit_spectrum(E, expected, FILM, assumed, ["Nt:0"], FIT_WINDOW)
        if not fit.success:
            raise RuntimeError(f"Thickness fit failed at dose calibration factor {factor}")
        fit_nt = fit.value("Nt:0")
        rows.append({
            "actual_charge_uC": REFERENCE_CHARGE_UC,
            "assumed_charge_uC": REFERENCE_CHARGE_UC * factor,
            "assumed_charge_error_pct": 100 * (factor - 1),
            "fixed_window_counts": float(area),
            "inverse_dose_prediction_bias_pct": 100 * (1 / factor - 1),
            "area_thickness_nm": inverse.thickness_nm(area_nt, AU_DENSITY),
            "area_bias_pct": 100 * (area_nt / NT_TRUE - 1),
            "fit_thickness_nm": inverse.thickness_nm(fit_nt, AU_DENSITY),
            "fit_bias_pct": 100 * (fit_nt / NT_TRUE - 1),
            "fit_reduced_chi_square": fit.chi2_red,
        })
    return rows


def write_table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot_resolution(output, rows, spectra):
    fwhm = values(rows, "true_fwhm_keV")
    fig, (spectrum, bias, detection) = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    for width in (8, 15, 40):
        spectrum.plot(E, spectra[width], label=f"{width} keV")
    spectrum.set(xlim=(1760, 1910), xlabel="Energy (keV)", ylabel="Au counts per 2 keV channel",
                 title="Au spectrum · 20 nm, 10 µC")
    spectrum.legend()
    for field, label in (("width_bias_pct", "Width method"),
                         ("fit_known_fwhm_bias_pct", "Fit · known FWHM"),
                         ("fit_assumed_15keV_bias_pct", "Fit · assumes 15 keV")):
        bias.plot(fwhm, values(rows, field), "o-", label=label)
    bias.axhline(0, color="0.65", linewidth=1)
    bias.set(xlabel="True FWHM (keV)", ylabel="Mean thickness bias (%)",
             title="Thickness retrieval · 20 nm, 10 µC")
    bias.legend()
    detection.plot(fwhm, values(rows, "lod_atoms_cm2") / 1e15, "o-")
    detection.set(xlabel="True FWHM (keV)", ylabel="Detection limit (10¹⁵ atoms/cm²)",
                  title="Au detection · 0.10 µC")
    fig.savefig(output, dpi=180)
    plt.close(fig)


def plot_dose(output, actual, calibration):
    charge = values(actual, "actual_charge_uC")
    error = values(calibration, "assumed_charge_error_pct")
    fig, (precision, detection, bias) = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    precision.loglog(charge, values(actual, "fit_empirical_sd_pct_of_truth"), "o-", label="Across trials")
    precision.loglog(charge, values(actual, "fit_mean_predicted_sigma_pct_of_truth"), "s--", label="Predicted 1σ")
    precision.set(xlabel="Actual charge (µC)", ylabel="Thickness SD (% of true thickness)",
                  title="Counting precision · 20 nm")
    precision.legend()
    detection.loglog(charge, values(actual, "lod_atoms_cm2") / 1e15, "o-")
    detection.set(xlabel="Actual charge (µC)", ylabel="Detection limit (10¹⁵ atoms/cm²)", title="Au detection")
    for field, label in (("inverse_dose_prediction_bias_pct", "Inverse-dose scaling"),
                         ("area_bias_pct", "Area method"), ("fit_bias_pct", "Full-spectrum fit")):
        bias.plot(error, values(calibration, field), "o-", label=label)
    bias.axhline(0, color="0.65", linewidth=1)
    bias.set(xlabel="Assumed charge error (%)", ylabel="Thickness bias (%)",
             title="Calibration bias · same spectrum")
    bias.legend()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)
    results_dir = ROOT / "docs" / "results"
    resolution, spectra = resolution_scan(results_dir)
    actual = actual_dose_scan(results_dir)
    calibration = calibration_scan()

    write_table(output / "instrument_resolution.csv", resolution)
    write_table(output / "instrument_actual_dose.csv", actual)
    write_table(output / "instrument_dose_calibration.csv", calibration)
    plot_resolution(output / "instrument_resolution.png", resolution, spectra)
    plot_dose(output / "instrument_dose.png", actual, calibration)
    print(f"Wrote three tables and two figures to {output}")


if __name__ == "__main__":
    main()
