"""Energy resolution, flat background and counting statistics for RBS."""

import numpy as np
from scipy.signal import convolve


def gaussian_broaden(E_keV, counts, fwhm_keV):
    """Broaden counts on a uniform grid; events outside the grid are lost."""
    energy = np.asarray(E_keV, dtype=float)
    counts = np.asarray(counts, dtype=float)
    if (energy.ndim != 1 or energy.size < 2 or energy.shape != counts.shape
            or not np.all(np.isfinite(energy)) or not np.all(np.isfinite(counts))):
        raise ValueError("Energy and counts must be matching finite 1-D arrays with at least two bins")
    spacing = np.diff(energy)
    if spacing[0] <= 0 or not np.allclose(spacing, spacing[0], rtol=1e-7, atol=0):
        raise ValueError("Energy channels must be uniformly spaced in ascending order")
    if not np.isfinite(fwhm_keV) or fwhm_keV < 0:
        raise ValueError("FWHM must be finite and nonnegative")

    sigma_bins = fwhm_keV / (2.354820045 * spacing[0])
    if sigma_bins < 0.3:
        return counts.copy()
    radius = int(5 * sigma_bins) + 1
    offsets = np.arange(-radius, radius + 1)
    kernel = np.exp(-0.5 * (offsets / sigma_bins) ** 2)
    return convolve(counts, kernel / kernel.sum(), mode="same", method="direct")



def add_background(expected, counts_per_channel=0.0):
    """Add a constant mean background to the expected counts in each channel."""
    expected = np.asarray(expected, dtype=float)
    if not np.isfinite(counts_per_channel) or counts_per_channel < 0:
        raise ValueError("Background must be finite and nonnegative")
    if not np.all(np.isfinite(expected)) or np.any(expected < 0):
        raise ValueError("Expected counts must be finite and nonnegative")
    return expected + counts_per_channel


def poisson_sample(expected, seed=None):
    """Draw independent Poisson counts with the supplied channel means."""
    expected = add_background(expected)
    return np.random.default_rng(seed).poisson(expected).astype(float)
