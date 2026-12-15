"""Case C: compare approximate published Au peak shapes with RBS model scenarios."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from rbs_inverse import Setup, model_spectrum, thickness_nm
from rbs_sim import ATOM_DENSITY

# Malinský et al. (2012), Figure 4, PDF page 4, rendered at 135 dpi.
# Pixel centers of the plotted markers, selected over the usable peak region.
# The plot limits are x=359..814 (channels 480..520), with y=1259 at zero.
MARKERS = {
    "glass": [(483, 1238), (494.5, 1232), (507, 1225), (518, 1211),
              (529.5, 1196), (541, 1173), (552, 1140), (563, 1116.5),
              (574.5, 1095), (586, 1065), (597.5, 1034), (609, 993),
              (620.5, 957.5), (632, 923), (643, 912), (653.5, 927.5),
              (665.5, 968), (677, 1014), (688, 1067.5), (699, 1120),
              (711, 1163), (723, 1192), (734, 1217), (745, 1232.5),
              (756.5, 1246), (767.5, 1250.5)],
    "Si": [(487.5, 1253), (499, 1251), (510.5, 1251), (522, 1247),
           (533, 1243), (545, 1239.5), (556.5, 1225), (568, 1214),
           (579.5, 1194), (591, 1159.5), (602.5, 1096), (614, 1032),
           (625.5, 940), (637, 908.5), (648.5, 915), (660, 979),
           (671.5, 1054), (683, 1119), (694.5, 1178), (706.5, 1211),
           (717.5, 1237.5), (729, 1246), (741, 1254)],
}
KINETICS = {"glass": (2.00, 59.70, 0.59), "Si": (2.16, 28.9, 0.92)}
ENERGY = np.arange(1475.0, 1700.001, 0.25)
SETUP = Setup(E0_keV=1750.0, theta_deg=170.0, alpha_deg=0.0, fwhm_keV=15.0)
DENSITY = ATOM_DENSITY["Au"]


def published_trace(substrate):
    x, y = np.array(MARKERS[substrate]).T
    intensity = 1259 - y
    return 480 + (x - 359) * 40 / 455, intensity / intensity.max()


def mean_coverage(substrate, seconds=5.0):
    """Eq. (2) with the published Table 1 parameters, in 10^15 atoms/cm²."""
    flux, sites, sticking = KINETICS[substrate]
    arrival = flux * seconds
    return arrival + sites * np.log1p((1 - sticking) * np.expm1(-arrival / sites))


def au_spectrum(coverage, fwhm):
    # Only the Au signal is analyzed. The incoming and exiting paths for
    # scattering in this top film traverse Au, independently of the substrate.
    return model_spectrum([({"Au": 1.0}, coverage)], replace(SETUP, fwhm_keV=fwhm),
                          ENERGY, fine_keV=0.10)


def peak_metrics(x, y):
    i = int(np.argmax(y))
    a, b, _ = np.polyfit(x[i-1:i+2] - x[i], y[i-1:i+2], 2)
    peak = x[i] - b / (2 * a)
    half_max = (y[i] - b * b / (4 * a)) / 2
    left = peak - np.interp(half_max, y[:i+1], x[:i+1])
    right = np.interp(half_max, y[i:][::-1], x[i:][::-1]) - peak
    return peak, left, right


def write_table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    output = parser.parse_args().output_dir
    output.mkdir(parents=True, exist_ok=True)
    coverage = {sample: mean_coverage(sample) for sample in KINETICS}
    thicker_area = 0.05
    thin = coverage["glass"] / 2
    thick = (coverage["glass"] - (1 - thicker_area) * thin) / thicker_area
    mixture = ((1 - thicker_area) * au_spectrum(thin, 15) + thicker_area * au_spectrum(thick, 15))

    fig, (observed, modeled) = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    metrics, digitized = [], []

    def record(source, sample, unit, x, y, fwhm=""):
        peak, left, right = peak_metrics(x, y)
        metrics.append({
            "source": source, "scenario": sample, "energy_axis_unit": unit,
            "detector_fwhm_keV": fwhm, "peak_position": peak,
            "peak_fwhm": left + right, "low_half_width": left, "high_half_width": right,
            "low_high_asymmetry": (left - right) / (left + right),
        })
        return peak

    for sample, color, marker in (("Si", "#243f68", "s"), ("glass", "#ab442c", "o")):
        x, y = published_trace(sample)
        digitized.extend({"substrate": sample, "channel": ch, "relative_intensity": intensity}
                         for ch, intensity in zip(x, y))
        peak = record("Figure 4 marker digitization", sample, "channel", x, y)
        observed.plot(x - peak, y, marker=marker, markersize=3.4, color=color, label=sample)
    observed.set(title="Published Figure 4 · 5 s", xlabel="Channels relative to peak")
    observed.legend()

    for sample, fwhm in (("Si", 15), ("glass", 10), ("glass", 12), ("glass", 15),
                         ("glass", 18), ("glass", 20), ("glass", 24)):
        spectrum = au_spectrum(coverage[sample], fwhm)
        peak = record("Uniform model", sample, "keV", ENERGY, spectrum, fwhm)
        if (sample, fwhm) in (("Si", 15), ("glass", 15), ("glass", 24)):
            modeled.plot(ENERGY - peak, spectrum / spectrum.max(), label=f"{sample}, {fwhm} keV",
                         linestyle="--" if sample == "Si" else "-")
    center = record("Two-thickness model", "glass example", "keV", ENERGY, mixture, 15)
    modeled.plot(ENERGY - center, mixture / mixture.max(), color="#ab442c",
                 label="glass, varying thickness, 15 keV")
    modeled.set(title="Synthetic Au response", xlabel="Energy relative to peak (keV)", xlim=(-36, 28))
    modeled.legend(fontsize=8)
    for ax in (observed, modeled):
        ax.set(ylabel="Peak-normalized intensity", ylim=(0, 1.05))
        ax.axvline(0, color="0.75", linewidth=0.75, zorder=0)

    fig.savefig(output / "case_c_spectrum.png", dpi=185)
    plt.close(fig)
    density_rows = [
        {"substrate": sample, "eq2_atoms_cm2": coverage[sample] * 1e15,
         "fraction_of_bulk_density": fraction, "equivalent_nm": thickness_nm(coverage[sample], DENSITY * fraction)}
        for sample in KINETICS for fraction in (1.0, 0.8, 0.6)
    ]
    write_table(output / "case_c_figure4_trace.csv", digitized)
    write_table(output / "case_c_shape_metrics.csv", metrics)
    write_table(output / "case_c_density.csv", density_rows)


if __name__ == "__main__":
    main()
