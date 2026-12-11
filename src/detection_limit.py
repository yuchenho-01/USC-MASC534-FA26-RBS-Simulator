"""Fixed-window Poisson detection with known background for an RBS surface film."""

from dataclasses import dataclass, replace
from functools import cached_property

import numpy as np
from scipy.optimize import brentq
from scipy.special import gammaincinv
from scipy.stats import poisson

from detector import add_background
from rbs_inverse import model_spectrum, thickness_nm


@dataclass(frozen=True)
class PoissonDecision:
    background_counts: float
    alpha: float = 0.05
    beta: float = 0.05

    def __post_init__(self):
        if not np.isfinite(self.background_counts) or self.background_counts < 0:
            raise ValueError("Background mean must be finite and nonnegative")
        if not (0 < self.alpha < 1 and 0 < self.beta < 1 and self.alpha + self.beta < 1):
            raise ValueError("Require 0 < alpha, beta < 1 and alpha + beta < 1")

    @cached_property
    def threshold_counts(self):
        """Smallest integer k with P(N >= k | background) <= alpha."""
        boundary = poisson.isf(self.alpha, self.background_counts)
        # SciPy uses a floating-point discrete quantile. Check both adjacent tails.
        if not np.isfinite(boundary):
            raise ValueError("Cannot resolve a finite Poisson threshold")
        k = max(1, int(boundary) + 1)
        while poisson.sf(k - 1, self.background_counts) > self.alpha:
            k += 1
        while k > 1 and poisson.sf(k - 2, self.background_counts) <= self.alpha:
            k -= 1
        return k

    def probability(self, mean_counts):
        """Detection probability at the supplied total window mean."""
        return float(poisson.sf(self.threshold_counts - 1, mean_counts))

    @property
    def false_positive(self):
        return self.probability(self.background_counts)

    @property
    def required_mean(self):
        """Total mean needed to attain detection power 1 - beta."""
        return float(gammaincinv(self.threshold_counts, 1 - self.beta))


class FilmDetection:
    """Pure surface film over a specified stack, in a preselected energy window.

    Substrate amounts follow model_spectrum (units of 1e15 atoms/cm²).
    Film amounts accepted and returned here are in atoms/cm².
    """

    def __init__(self, element, substrate, setup, energy_keV, window_keV,
                 background_per_channel=0.0, alpha=0.05, beta=0.05):
        self.element = element
        self.substrate = [(dict(comp), nt) for comp, nt in substrate]
        self.setup = replace(setup)
        self.energy = np.asarray(energy_keV, dtype=float).copy()
        spacing = np.diff(self.energy) if self.energy.ndim == 1 else np.array([])
        if (spacing.size == 0 or not np.all(np.isfinite(self.energy))
                or spacing[0] <= 0 or not np.allclose(spacing, spacing[0], rtol=1e-7, atol=0)):
            raise ValueError("Energy must be a finite, ascending uniform grid")
        low, high = window_keV
        if not np.isfinite(low) or not np.isfinite(high) or low >= high:
            raise ValueError("Window must have finite, increasing bounds")
        self.window = (self.energy >= low) & (self.energy <= high)
        if not np.any(self.window):
            raise ValueError("Window contains no channel centers")
        if not np.isfinite(setup.psr) or setup.psr <= 0:
            raise ValueError("Dose times solid angle must be finite and positive")
        if any(element in composition for composition, _ in self.substrate):
            raise ValueError("The background stack must contain no target element")
        self.background_per_channel = background_per_channel
        self.blank_spectrum = self.expected_spectrum(0)
        self.decision = PoissonDecision(float(self.blank_spectrum[self.window].sum()), alpha, beta)

    def expected_spectrum(self, areal_density):
        """Expected spectrum including the detector and flat background."""
        if not np.isfinite(areal_density) or areal_density < 0:
            raise ValueError("Areal density must be finite and nonnegative")
        # model_spectrum floors nonzero layers at 1e-6 in its layer units.
        # At still lower coverages the first-order change is linear in amount.
        model_floor = 1e9
        if 0 < areal_density < model_floor:
            film_spectrum = self.expected_spectrum(model_floor)
            return self.blank_spectrum + (film_spectrum - self.blank_spectrum) * (areal_density / model_floor)
        stack = self.substrate
        if areal_density > 0:
            stack = [({self.element: 1.0}, areal_density / 1e15), *stack]
        counts = model_spectrum(stack, self.setup, self.energy) if stack else np.zeros_like(self.energy)
        return add_background(counts, self.background_per_channel)

    def window_mean(self, areal_density):
        return float(self.expected_spectrum(areal_density)[self.window].sum())

    def probability(self, areal_density):
        return self.decision.probability(self.window_mean(areal_density))

    def limit(self, max_areal_density=1e17):
        """Find the first sampled crossing on a thin-film search up to the given cap.

        A fixed window can lose signal as a film thickens. Scan from the blank
        before refining a crossing, rather than assuming monotonicity to the cap.
        """
        if not np.isfinite(max_areal_density) or max_areal_density <= 0:
            raise ValueError("Search upper bound must be finite and positive")
        required = self.decision.required_mean

        def excess(amount):
            return self.window_mean(amount) - required

        lower = 0.0
        for upper in np.geomspace(1e-8, 1.0, 65) * max_areal_density:
            if excess(upper) >= 0:
                return float(brentq(excess, lower, upper, xtol=1e-6, rtol=1e-9))
            lower = upper
        return None

    @staticmethod
    def equivalent_nm(areal_density, atomic_density_cm3):
        """Convert atoms/cm² to an equivalent thickness using atoms/cm³."""
        if not np.isfinite(atomic_density_cm3) or atomic_density_cm3 <= 0:
            raise ValueError("Atomic density must be finite and positive")
        return thickness_nm(areal_density / 1e15, atomic_density_cm3)
