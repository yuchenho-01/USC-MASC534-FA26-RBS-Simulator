"""Reproduce the Objective 4 synthetic Au/Si benchmark and power curve."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from detection_limit import FilmDetection, PoissonDecision
from detector import gaussian_broaden, poisson_sample
from rbs_inverse import Setup, psr_from_charge
from rbs_sim import ATOM_DENSITY

ENERGY = np.arange(300.0, 2100.0, 2.0)
WINDOW = (1810.0, 1880.0)
SUBSTRATE = [({"Si": 1.0}, 12000.0)]
SETUP = Setup(psr=psr_from_charge(0.10, 5.0, charge_state=1))
BACKGROUND = 2.0
AU_DENSITY = ATOM_DENSITY["Au"]


def au_si(setup=SETUP, background=BACKGROUND):
    return FilmDetection("Au", SUBSTRATE, setup, ENERGY, WINDOW, background)


def check_detector():
    energy = np.arange(1501) * 0.2
    peak = np.zeros_like(energy)
    peak[750] = 1000
    broadened = gaussian_broaden(energy, peak, 15.0)
    right = broadened[750:]
    hwhm = np.interp(right[0] / 2, right[::-1], (energy[750:] - energy[750])[::-1])
    assert np.isclose(2 * hwhm, 15.0, atol=0.01)
    assert np.isclose(broadened.sum(), peak.sum())
    assert np.array_equal(gaussian_broaden(energy, peak, 0), peak)
    assert gaussian_broaden([0, 1], [0, 100], 15).shape == (2,)
    assert np.array_equal(poisson_sample([1, 10, 100], 42), poisson_sample([1, 10, 100], 42))
    print(f"Detector check: FWHM {2 * hwhm:.4f} keV; sum {broadened.sum():.1f} counts")


def check_poisson():
    blank = PoissonDecision(0.0)
    assert blank.threshold_counts == 1
    assert np.isclose(blank.required_mean, -np.log(0.05))
    one = PoissonDecision(1.0)
    assert one.threshold_counts == 4
    assert np.isclose(one.false_positive, 1 - np.exp(-1) * (1 + 1 + 1/2 + 1/6))
    print(f"Hand check, B=1: k={one.threshold_counts}; false positive={one.false_positive:.6f}")


def check_monte_carlo(model, limit, repetitions):
    rng = np.random.default_rng(534)
    print("Au atoms/cm²   Window mean   Exact power   Simulated power")
    for amount in (0.0, limit, 2 * limit):
        means = model.expected_spectrum(amount)[model.window]
        draws = poisson_sample(np.broadcast_to(means, (repetitions, means.size)), rng)
        empirical = (draws.sum(axis=1) >= model.decision.threshold_counts).mean()
        exact = model.decision.probability(means.sum())
        tolerance = 5 * np.sqrt(exact * (1 - exact) / repetitions) + 5 / repetitions
        assert abs(empirical - exact) <= tolerance
        print(f"{amount:12.5g}   {means.sum():11.4f}   {exact:11.5f}   {empirical:15.5f}")


def plot_power(model, limit, output):
    amounts = np.linspace(0, 2 * limit, 65)
    power = [model.probability(x) for x in amounts]
    fig, ax = plt.subplots(figsize=(7.5, 4.4), layout="constrained")
    ax.plot(amounts / 1e15, power, color="#165787", linewidth=2, label="Exact Poisson power")
    ax.axhline(1 - model.decision.beta, color="#80562b", linestyle="--", label="95% power")
    ax.axvline(limit / 1e15, color="#374151", linestyle=":", label="Detection limit")
    ax.set(xlabel="Au areal density (10¹⁵ atoms/cm²)", ylabel="Detection probability",
           title="Synthetic Au on Si · 1810–1880 keV", ylim=(0, 1.04), xlim=(0, None))
    ax.legend(loc="lower right")
    fig.savefig(output, dpi=180)
    plt.close(fig)


def supplemental_sensitivity(output):
    """Write settings outside the resolution and actual-dose summary tables."""
    conditions = [("charge", q, 15.0, BACKGROUND) for q in (0.01, 0.03)]
    conditions.extend(("background", 0.10, 15.0, bkg) for bkg in (0, 1, 5, 10))
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["scan", "charge_uC_He_plus", "solid_angle_msr", "fwhm_keV",
                         "background_per_channel", "blank_window_counts", "threshold_counts",
                         "false_positive", "limit_atoms_cm2", "equivalent_nm"])
        for label, charge, fwhm, background in conditions:
            setup = replace(SETUP, psr=psr_from_charge(charge, 5), fwhm_keV=fwhm)
            model = au_si(setup, background)
            limit = model.limit()
            decision = model.decision
            writer.writerow([label, charge, 5, fwhm, background, decision.background_counts,
                             decision.threshold_counts, decision.false_positive, limit,
                             model.equivalent_nm(limit, AU_DENSITY) if limit is not None else ""])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    check_detector()
    check_poisson()
    model = au_si()
    limit = model.limit()
    assert limit is not None
    decision = model.decision
    assert np.isclose(model.probability(limit), 1 - decision.beta, atol=1e-6)
    print(f"Au/Si: {model.window.sum()} channels; blank mean {decision.background_counts:.6f}; "
          f"k={decision.threshold_counts}; false positive {decision.false_positive:.6%}")
    print(f"Limit {limit:.6g} atoms/cm² = {model.equivalent_nm(limit, AU_DENSITY):.6g} nm; "
          f"required total mean {decision.required_mean:.6f}")
    check_monte_carlo(model, limit, repetitions=100_000)
    plot_power(model, limit, args.output_dir / "objective4_power.png")
    supplemental_sensitivity(args.output_dir / "objective4_sensitivity.csv")


if __name__ == "__main__":
    main()
