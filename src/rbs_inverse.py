"""
rbs_inverse.py -- inverse analysis of RBS spectra (MASC 534, Member 2: Objectives 2 and 3)

Turns a measured (or blind simulated) spectrum back into sample properties.

Objective 2 -- film thickness
    width method  : signal width   dE = [eps] * Nt                 (needs stopping power)
    area method   : signal area    A  = (Q*Omega) * sigma * Nt / cos(alpha)   (needs Q*Omega)
    spectrum fit  : Poisson maximum-likelihood fit of the whole spectrum (uses both)
    Nt (areal density, 1e15 atoms/cm^2) -> thickness t = Nt / n  (n = atomic density, assumed)

Objective 3 -- elemental composition
    element identification : surface-edge energy E = K*E0 -> target mass (kinematic factor)
    atomic ratio           : N_A/N_B = (A_A/sigma_A) / (A_B/sigma_B)   (Q*Omega cancels)
    spectrum fit           : film composition as a free parameter (for overlapping signals)

Physics (kinematic factor, stopping power, cross section, spectrum synthesis) is Member 1's
rbs_sim.py. Detector resolution and counting noise come from Member 3's detector module when it
exists (functions gaussian_broaden and poisson_sample); otherwise a minimal fallback is used.

Units: energy keV, areal density 1e15 atoms/cm^2, thickness nm, angles deg.
"""
import contextlib
import os
import re
import threading
from dataclasses import dataclass, field, replace
import numpy as np
from scipy.optimize import brentq, least_squares

import rbs_sim as R

# ---------------- elements needed by the validation samples (missing from rbs_sim) ----------------
# (Z, atomic mass [u], mean excitation energy I [eV]); I is only used by rbs_sim's Bethe fallback.
# N has no ASTAR table here, so rbs_sim's Bethe estimate is used for it (reasonable for light elements; the page
# warns when an element has no table).
for _sym, _val in {"Fe": (26, 55.845, 286.0), "Cr": (24, 51.996, 257.0),
                   "Pt": (78, 195.084, 790.0), "N": (7, 14.007, 82.0)}.items():
    R.ELEMENTS.setdefault(_sym, _val)
for _sym, _n in {"Fe": 8.49e22, "Cr": 8.33e22, "Pt": 6.62e22}.items():   # bulk atoms/cm^3
    R.ATOM_DENSITY.setdefault(_sym, _n)

LOADED_TABLES = R.load_astar_folder()


def _interpolated_stopping(sym, lower, upper):
    """Stopping for an element with no ASTAR table, interpolated linearly in Z between two
    neighbouring elements that have tables (used for Cr: between Ti and Fe)."""
    Z, Zl, Zu = R.ELEMENTS[sym][0], R.ELEMENTS[lower][0], R.ELEMENTS[upper][0]
    E = np.logspace(4, np.log10(2e7), 300)                                   # eV
    el, eu = R.stopping_cross_section(E, lower), R.stopping_cross_section(E, upper)
    R.set_stopping_table(sym, E / 1e3, (el + (Z - Zl) / (Zu - Zl) * (eu - el)) / 1e-15)


if "Cr" not in R.STOPPING_TABLES and {"Ti", "Fe"} <= set(R.STOPPING_TABLES):
    _interpolated_stopping("Cr", "Ti", "Fe")

# ---------------- oxygen: gas-phase vs solid-phase stopping ----------------
# ASTAR's oxygen table is for O2 gas. In oxides the stopping per O atom is lower (phase/chemical
# effect), so Bragg's rule with gas-phase O overestimates the stopping of SiO2 by 3-14 % for
# 0.6-1.7 MeV He (compare ASTAR's SiO2 compound table). The solid-phase O stopping below is derived
# from ASTAR's SiO2 and Si tables:  eps_O,solid = (3 eps_SiO2 - eps_Si) / 2.
#
# Member 2's physics choices -- oxygen phase, a stopping scale factor (to propagate the stopping-power
# uncertainty) and electron screening (below) -- are stored per thread (each Streamlit session runs in its own
# thread) and are NOT written into rbs_sim permanently. They act only inside the block `m2_stopping`, which
# TEMPORARILY CHANGES SHARED MODULE STATE of rbs_sim (STOPPING_TABLES for the oxygen phase and the scale
# factor, rutherford_cross_section for screening) under STOPPING_LOCK and restores it on exit. Importing this
# module changes nothing.
# Concurrency boundary: the lock protects only calls that take the same lock. All of Member 2's code does, so
# two Member 2 sessions never see each other's choices. A direct call into rbs_sim from another thread (e.g. a
# Member 1 page in the same app) does not take the lock; while a Member 2 block is open it sees the temporary
# tables AND the screened cross section (about -2 % on Au with Andersen screening), and rbs_sim's own
# screening switch then raises the double-screening error. Until there is real per-thread isolation (planned
# before Member 1's page joins the same app; rbs_sim taking these choices as arguments), such calls should be
# wrapped in `with rbs_inverse.STOPPING_LOCK:`. The isolation must be tested separately for the screening and
# for the oxygen / stopping tables, since they are patched in different places.
_O_GAS = R.STOPPING_TABLES.get("O")
DEFAULT_OXYGEN_PHASE = "solid"
STOPPING_LOCK = threading.RLock()
_tls = threading.local()


def _solid_oxygen_table(path=None):
    path = path or os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "SiO2_ASTAR.txt")
    E, S = [], []
    for line in open(path, encoding="utf-8"):
        t = line.split()
        try:
            E.append(float(t[0]))
            S.append(float(t[1]))
        except (ValueError, IndexError):
            continue
    E_eV = np.array(E) * 1e6
    eps_comp = np.array(S) * (R.ELEMENTS["Si"][1] + 2 * R.ELEMENTS["O"][1]) / 3 * 1.66054e-18  # eV cm^2/atom
    eps_O = (3 * eps_comp - R.stopping_cross_section(E_eV, "Si")) / 2
    return E_eV, eps_O


_O_SOLID = _solid_oxygen_table() if (_O_GAS is not None and "Si" in R.STOPPING_TABLES) else None


def _state():
    """This thread's physics choices: oxygen phase, stopping scale factor, electron screening of the cross
    section, nesting depth of m2_stopping."""
    if not hasattr(_tls, "phase"):
        _tls.phase = DEFAULT_OXYGEN_PHASE if _O_SOLID is not None else "gas"
        _tls.factor, _tls.depth = 1.0, 0
    if not hasattr(_tls, "screen"):
        _tls.screen = None
    return _tls


# ---------------- electron screening of the Rutherford cross section ----------------
# The bare Rutherford formula treats both nuclei as point charges. The atomic electrons screen the nuclear
# charges and lower the cross section by a factor F < 1 that grows with Z2 and falls with energy
# (L'Ecuyer et al., Nucl. Instrum. Methods 160 (1979) 337; Andersen et al., Phys. Rev. A 21 (1980) 1891).
# E_c is the centre-of-mass energy in keV:
#   L'Ecuyer : F = 1 - 0.049 Z1 Z2^(4/3) / E_c   (rbs_sim.screening_factor_lecuyer; 0.04873 if that is absent)
#   Andersen : F = (1 + V1/(2E_c))^2 / {1 + V1/E_c + [V1/(2 E_c sin(theta_c/2))]^2}^2,
#              V1 = 0.04873 Z1 Z2 (Z1^(2/3) + Z2^(2/3))^(1/2) keV, theta_c = centre-of-mass scattering angle
# Member 1's rbs_sim has its own optional switch (simulate(..., screening="lecuyer"), default off). Member 2
# applies a screening choice only inside m2_stopping (same mechanism, and same concurrency boundary, as the
# oxygen choice: see the note above STOPPING_LOCK), and its 'lecuyer' option uses rbs_sim's own L'Ecuyer factor
# when it exists, so the team has one L'Ecuyer formula; 'andersen' (the model used by SIMNRA) exists only here.
# A cross section that is screened twice raises an error.
SCREENING_MODELS = (None, "lecuyer", "andersen")


def screening_factor(Z2, M2, E_keV, theta_deg, model, Z1=R.Z_HE, M1=R.M_HE):
    """Ratio screened / bare Rutherford cross section at lab energy E_keV (keV) and lab angle theta_deg."""
    E = np.asarray(E_keV, float)
    if model is None:
        return np.ones_like(E)
    Ec = E * M2 / (M1 + M2)
    if model == "lecuyer":
        if hasattr(R, "screening_factor_lecuyer"):          # Member 1's implementation (constant 0.049)
            return np.asarray(R.screening_factor_lecuyer(E * 1e3, Z1, M1, Z2, M2), float)
        return 1.0 - 0.04873 * Z1 * Z2 ** (4.0 / 3.0) / Ec
    if model == "andersen":
        V1 = 0.04873 * Z1 * Z2 * np.sqrt(Z1 ** (2.0 / 3.0) + Z2 ** (2.0 / 3.0))
        th = np.radians(theta_deg)
        thc = th + np.arcsin(np.clip(M1 / M2 * np.sin(th), -1.0, 1.0))
        r = V1 / Ec
        return (1.0 + 0.5 * r) ** 2 / (1.0 + r + (0.5 * r / np.sin(thc / 2.0)) ** 2) ** 2
    raise ValueError(f"unknown screening model {model!r}; use one of {SCREENING_MODELS}")


def _screened(bare, model):
    """rbs_sim's cross section multiplied by this thread's screening factor. Accepts rbs_sim's own `screening`
    keyword (newer rbs_sim) but refuses to screen twice."""
    def cross_section(E_eV, Z1, M1, Z2, M2, theta_deg, screening=None):
        if screening is not None:
            raise ValueError("screening requested both in rbs_sim (screening=...) and in Member 2's "
                             "rbs_inverse.screening(); use one of them")
        return bare(E_eV, Z1, M1, Z2, M2, theta_deg) * screening_factor(
            Z2, M2, np.asarray(E_eV, float) / 1e3, theta_deg, model, Z1, M1)
    return cross_section


def __getattr__(name):                      # rbs_inverse.OXYGEN_PHASE: this thread's current choice
    if name == "OXYGEN_PHASE":
        return _state().phase
    raise AttributeError(name)


@contextlib.contextmanager
def m2_stopping():
    """Inside the block rbs_sim uses this thread's choices (oxygen phase, stopping scale factor, screening);
    its tables and cross section are restored on exit. Holds STOPPING_LOCK, so code that also takes the lock
    (all of Member 2's code does) never sees another thread's temporary state; a call into rbs_sim that does
    not take the lock can see it (see the note above STOPPING_LOCK). Nested blocks are free."""
    s = _state()
    with STOPPING_LOCK:
        if s.depth:
            s.depth += 1
            try:
                yield
            finally:
                s.depth -= 1
            return
        saved = dict(R.STOPPING_TABLES)
        bare = R.rutherford_cross_section
        s.depth = 1
        try:
            if s.phase == "solid" and _O_SOLID is not None and "O" in saved:
                R.STOPPING_TABLES["O"] = _O_SOLID
            if s.factor != 1.0:
                for sym, (Et, et) in list(R.STOPPING_TABLES.items()):
                    R.STOPPING_TABLES[sym] = (Et, et * s.factor)
            if s.screen is not None:
                R.rutherford_cross_section = _screened(bare, s.screen)
            yield
        finally:
            R.STOPPING_TABLES.clear()
            R.STOPPING_TABLES.update(saved)
            R.rutherford_cross_section = bare
            s.depth = 0


def set_oxygen_stopping(phase="solid"):
    """Oxygen stopping for Member 2's calculations in the calling thread: 'solid' (default) = derived
    from ASTAR SiO2; 'gas' = ASTAR O2 gas table (what rbs_sim itself uses)."""
    if phase not in ("solid", "gas"):
        raise ValueError(phase)
    if phase == "solid" and _O_SOLID is None:
        raise ValueError("solid-phase oxygen needs the ASTAR O, Si and SiO2 tables in src/data")
    _state().phase = phase


@contextlib.contextmanager
def oxygen_phase(phase):
    """Use gas- or solid-phase oxygen stopping inside a with-block (fit, model curve and chi-square
    computed inside the block all use the same stopping), then restore the previous choice."""
    s = _state()
    previous = s.phase
    set_oxygen_stopping(phase)
    try:
        yield
    finally:
        s.phase = previous


def set_screening(model=None):
    """Electron screening of the cross section for Member 2's calculations in the calling thread:
    None (bare Rutherford, as rbs_sim; the default), 'lecuyer' or 'andersen'."""
    if model not in SCREENING_MODELS:
        raise ValueError(f"unknown screening model {model!r}; use one of {SCREENING_MODELS}")
    _state().screen = model


@contextlib.contextmanager
def screening(model):
    """Use a screening model inside a with-block (fit, model curve and chi-square computed inside the block
    all use it), then restore the previous choice."""
    s = _state()
    previous = s.screen
    set_screening(model)
    try:
        yield
    finally:
        s.screen = previous


@contextlib.contextmanager
def scaled_stopping(factor):
    """Multiply every tabulated stopping power by `factor` for Member 2's calculations inside a
    with-block (used to propagate a stopping-power uncertainty by repeating an analysis, or to generate
    perturbed test spectra). The choice belongs to the calling thread; while it is applied, the concurrency
    note above STOPPING_LOCK holds."""
    s = _state()
    previous = s.factor
    s.factor = previous * factor
    try:
        yield
    finally:
        s.factor = previous

# ---------------- detector response (Member 3) ----------------
try:
    from detector import gaussian_broaden, poisson_sample      # Member 3's module, when available
    DETECTOR_SOURCE = "detector.py (Member 3)"
except ImportError:
    DETECTOR_SOURCE = "built-in fallback: Gaussian resolution + Poisson noise"

    def gaussian_broaden(E_keV, counts, fwhm_keV):
        """Convolve a spectrum on a uniform energy grid with a Gaussian of the given FWHM."""
        dE = E_keV[1] - E_keV[0]
        sig = fwhm_keV / 2.354820045 / dE
        if sig < 0.3:
            return np.asarray(counts, float).copy()
        x = np.arange(-int(5 * sig) - 1, int(5 * sig) + 2)
        k = np.exp(-0.5 * (x / sig) ** 2)
        return np.convolve(counts, k / k.sum(), mode="same")

    def poisson_sample(expected, seed=None):
        """One Poisson realisation of an expected spectrum."""
        return np.random.default_rng(seed).poisson(np.clip(expected, 0, None)).astype(float)


QE = 1.602176634e-19


# ---------------- experiment description ----------------
@dataclass
class Setup:
    """Measurement conditions. psr = (number of incident ions) x (detector solid angle in sr);
    this product (SIMNRA calls it 'particles*sr') is all the absolute yield depends on."""
    E0_keV: float = 2000.0
    theta_deg: float = 170.0
    alpha_deg: float = 0.0          # incidence angle from the surface normal (IBM geometry)
    psr: float = 3.12e11            # = 10 uC of He+ x 5 msr
    fwhm_keV: float = 15.0          # detector resolution
    # sample artifacts (see model_spectrum): {layer index: sigma / mean areal density} for a rough layer
    # (Gamma distribution of local areal densities, Mayer, NIM B 194 (2002) 177), and {i: s in 1e15 at/cm^2}
    # (standard deviation s of an erfc-shaped intermixing profile) between layers i and i+1
    rough: dict = field(default_factory=dict)
    mix: dict = field(default_factory=dict)
    rough_nodes: int = 16           # equal-probability quantile nodes of the thickness distribution
    mix_sublayers: int = 8          # sublayers of an intermixing zone

    @property
    def beta_deg(self):
        return 180.0 - self.theta_deg - self.alpha_deg

    @property
    def cos_a(self):
        return np.cos(np.radians(self.alpha_deg))

    @property
    def cos_b(self):
        return np.cos(np.radians(self.beta_deg))


def psr_from_charge(Q_uC, solid_angle_msr, charge_state=1):
    """ions x sr from collected charge. A 1.7-2 MeV He beam is usually He+ (charge_state=1)."""
    return Q_uC * 1e-6 / (charge_state * QE) * solid_angle_msr * 1e-3


# standard atomic weights [u] of elements that commonly appear in thin films (identification only;
# the simulator needs stopping data and uses rbs_sim.ELEMENTS)
MASSES = {"B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "Na": 22.990, "Mg": 24.305,
          "Al": 26.982, "Si": 28.086, "P": 30.974, "S": 32.06, "Cl": 35.45, "Ar": 39.948, "Ca": 40.078,
          "Ti": 47.867, "V": 50.942, "Cr": 51.996, "Mn": 54.938, "Fe": 55.845, "Co": 58.933, "Ni": 58.693,
          "Cu": 63.546, "Zn": 65.38, "Ga": 69.723, "Ge": 72.630, "As": 74.922, "Se": 78.971, "Sr": 87.62,
          "Y": 88.906, "Zr": 91.224, "Nb": 92.906, "Mo": 95.95, "Ru": 101.07, "Rh": 102.91, "Pd": 106.42,
          "Ag": 107.87, "In": 114.82, "Sn": 118.71, "Sb": 121.76, "Te": 127.60, "Ba": 137.33, "La": 138.91,
          "Hf": 178.49, "Ta": 180.95, "W": 183.84, "Re": 186.21, "Ir": 192.22, "Pt": 195.08, "Au": 196.97,
          "Pb": 207.2, "Bi": 208.98}
COMMON_FILM_ELEMENTS = ["Al", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ge", "Zr", "Nb", "Mo",
                        "Ru", "Pd", "Ag", "Sn", "Hf", "Ta", "W", "Ir", "Pt", "Au", "Pb"]


def mass(sym):
    return R.ELEMENTS[sym][1] if sym in R.ELEMENTS else MASSES[sym]


def parse_composition(text):
    """'Au' -> {'Au': 1}; 'Fe0.4O0.6' or 'SiO2' -> atomic fractions {'Si': 1/3, 'O': 2/3}."""
    parts = re.findall(r"([A-Z][a-z]?)([0-9]*\.?[0-9]*)", text.replace(" ", ""))
    if not parts or "".join(a + b for a, b in parts) != text.replace(" ", ""):
        raise ValueError(f"cannot read the composition '{text}' (use e.g. Au, SiO2, Fe0.4O0.6)")
    comp = {}
    for el, n in parts:
        if el not in R.ELEMENTS and el not in MASSES:
            raise ValueError(f"unknown element '{el}' in '{text}'")
        comp[el] = comp.get(el, 0.0) + (float(n) if n else 1.0)
    tot = sum(comp.values())
    return {el: v / tot for el, v in comp.items()}


def K(sym, setup):
    return float(R.kinematic_factor(R.M_HE, mass(sym), setup.theta_deg))


def sigma(sym, E_keV, setup):
    """Rutherford cross section [cm^2/sr] of element sym at ion energy E_keV."""
    Z2, M2, _ = R.ELEMENTS[sym]
    with m2_stopping():                       # applies this thread's screening choice, if any
        return R.rutherford_cross_section(np.asarray(E_keV, float) * 1e3, R.Z_HE, R.M_HE, Z2, M2,
                                          setup.theta_deg)


def _eps_raw(E_keV, comp):
    E = np.asarray(E_keV, float) * 1e3
    return sum(f * R.stopping_cross_section(E, s) for s, f in comp.items()) / 1e-15


def eps_mix(E_keV, comp):
    """Stopping cross section of a mixture [eV per 1e15 atoms/cm^2] (Bragg additivity), with Member 2's
    stopping choices (oxygen phase, scale factor)."""
    with m2_stopping():
        return _eps_raw(E_keV, comp)


# ---------------- sample description ----------------
# A sample is a list of layers [(composition dict, areal density in 1e15 at/cm^2), ...], surface first.
# The last layer is the substrate (give it an areal density large enough to cover the energy window).

def _slab_counts(sample):
    """Number of integration slabs per layer (~<=1 keV energy loss per slab in films, coarser in the
    substrate). Kept fixed during a fit so the model is a smooth function of the parameters."""
    n = []
    for i, (comp, Nt) in enumerate(sample):
        per_slab = 20.0 if i == len(sample) - 1 else 4.0
        n.append(int(np.clip(np.ceil(Nt / per_slab), 2, 600)))
    return n


def _to_layers(sample, slabs):
    """Convert to rbs_sim.Layer objects with dz = 1 nm: thickness_nm = number of slabs and the
    atomic density is chosen so that n*t equals the requested areal density (only n*t matters)."""
    out = []
    for (comp, Nt), ns in zip(sample, slabs):
        tot = sum(comp.values())
        comp = {s: f / tot for s, f in comp.items()}
        out.append(R.Layer(comp, float(ns), max(Nt, 1e-6) * 1e15 / (ns * 1e-7)))
    return out


def _rebin(E_fine, y_fine, E_out):
    """Integrate counts on a fine uniform grid into channels centred at E_out (uniform spacing)."""
    f = E_fine[1] - E_fine[0]
    w = np.median(np.diff(E_out))
    fine_edges = np.concatenate([E_fine - f / 2, [E_fine[-1] + f / 2]])
    cum = np.concatenate([[0.0], np.cumsum(y_fine)])
    edges = np.concatenate([E_out - w / 2, [E_out[-1] + w / 2]])
    return np.diff(np.interp(edges, fine_edges, cum, left=0.0, right=cum[-1]))


def gamma_nodes(mean, rel_sigma, n=16):
    """Local areal densities of a rough layer: n equal-probability nodes of a Gamma distribution with the
    given mean and relative standard deviation (Mayer, NIM B 194 (2002) 177: alpha = 1/rel^2, only
    positive thicknesses). Node k is the (k+0.5)/n quantile; the nodes are rescaled so that their mean is
    exactly `mean` (the layer keeps its number of atoms). Returns (values, weights)."""
    from scipy import stats
    if rel_sigma <= 1e-4 or mean <= 0:
        return np.array([float(mean)]), np.array([1.0])
    a = 1.0 / rel_sigma ** 2
    q = (np.arange(n) + 0.5) / n
    if a > 1e4:                                    # Gamma -> Gaussian for very small roughness
        d = mean * (1.0 + rel_sigma * stats.norm.ppf(q))
    else:
        d = stats.gamma.ppf(q, a, scale=mean / a)
    d = d * mean / d.mean()
    return d, np.full(n, 1.0 / n)


MIX_ZONE = 2.5          # an intermixing zone runs from -2.5 s to +2.5 s
MIX_MAX_SHARE = 0.95    # the zones may take at most this share of any layer's areal density


def mix_cuts(sample, mix):
    """Areal density (1e15 at/cm^2) that each intermixed interface takes from EACH of its two neighbours:
    {i: c_i}, i = interface between layers i and i+1. Starts from c_i = 2.5 s_i, then
      (1) c_i <= 0.95 x the areal density of either neighbour;
      (2) a layer between two intermixed interfaces gives c_(j-1) + c_j <= 0.95 x its areal density; if the
          two zones together would take more, both are scaled down by the same factor (their ratio is kept).
    Without (2) a thin layer mixed on both sides could be given away twice: its pure core would get a
    negative areal density and the simulator, which clips it to zero, would see more atoms than the sample
    has. Scaling only lowers the c_i, so one pass from the top satisfies (1) and (2) everywhere."""
    cut = {}
    for i, sig in mix.items():
        i = int(i)
        if sig > 0 and i + 1 < len(sample):
            cut[i] = min(MIX_ZONE * sig, MIX_MAX_SHARE * sample[i][1], MIX_MAX_SHARE * sample[i + 1][1])
    for j in range(1, len(sample) - 1):
        if j - 1 in cut and j in cut:
            total, cap = cut[j - 1] + cut[j], MIX_MAX_SHARE * sample[j][1]
            if total > cap:
                cut[j - 1] *= cap / total
                cut[j] *= cap / total
    return cut


def applied_mix(sample, mix):
    """{i: (s_input, s_applied)} for each intermixed interface. s_applied < s_input when a thin layer limits
    the zone (see mix_cuts); report s_applied, since that is the width the model actually used."""
    cut = mix_cuts(sample, mix)
    return {i: (float(mix.get(i, mix.get(str(i)))), cut[i] / MIX_ZONE) for i in sorted(cut)}


def intermix(sample, slabs, mix, n_sub=8):
    """Replace sharp interfaces by intermixed (diffuse) interfaces. mix = {i: s}: the concentration of layer
    i's material across the interface with layer i+1 follows 0.5*erfc(z / (sqrt(2) s)) (a Gaussian-broadened
    step, the shape of a diffusion profile), with s in 1e15 at/cm^2. The zone z = -2.5 s ... +2.5 s is cut into
    n_sub sublayers; each neighbour gives 2.5 s of its own areal density (limited as in mix_cuts, which then
    reduces s; applied_mix reports the width actually used), and because the profile is antisymmetric every
    element keeps its number of atoms. Returns (sample, slabs) with the sublayers inserted (2 integration
    slabs each, independent of s, so the model stays smooth in s)."""
    from scipy.special import erfc
    cut = mix_cuts(sample, mix)
    out, sl = [], []
    for i, ((comp, Nt), ns) in enumerate(zip(sample, slabs)):
        out.append((comp, Nt - cut.get(i, 0.0) - cut.get(i - 1, 0.0)))
        sl.append(ns)
        if i in cut:
            up, lo = comp, sample[i + 1][0]
            tu, tl = sum(up.values()), sum(lo.values())
            c_half, s_eff = cut[i], cut[i] / MIX_ZONE
            z = -c_half + (np.arange(n_sub) + 0.5) * 2 * c_half / n_sub
            f = 0.5 * erfc(z / (np.sqrt(2.0) * s_eff))
            f = f - (f.sum() - 0.5 * n_sub) / n_sub          # exact conservation after discretisation
            for fk in np.clip(f, 0.0, 1.0):
                c = {el: fk * up.get(el, 0.0) / tu + (1 - fk) * lo.get(el, 0.0) / tl for el in set(up) | set(lo)}
                out.append((c, 2.0 * c_half / n_sub))
                sl.append(2)
    return out, sl


def _variants(sample, slabs, setup):
    """[(weight, sample, slabs)] whose weighted sum of spectra is the spectrum of the sample with the
    roughness and intermixing in setup.rough / setup.mix (one rough layer at a time; no correlation between
    the local thicknesses seen on the way in and out, as in Mayer 2002)."""
    rough = {int(i): v for i, v in (setup.rough or {}).items() if v > 1e-4}
    if len(rough) > 1:
        raise ValueError("roughness can be given for one layer at a time")
    base = [(1.0, sample)]
    if rough:
        (i, rel), = rough.items()
        if i >= len(sample) - 1:
            raise ValueError("the substrate cannot be the rough layer in this model")
        d, w = gamma_nodes(sample[i][1], rel, setup.rough_nodes)
        base = [(wk, [(c, dk if j == i else Nt) for j, (c, Nt) in enumerate(sample)]) for dk, wk in zip(d, w)]
    mix = {int(i): v for i, v in (setup.mix or {}).items() if v > 0}
    return [(wk, *(intermix(s, slabs, mix, setup.mix_sublayers) if mix else (s, slabs))) for wk, s in base]


def model_spectrum(sample, setup, E_keV, slabs=None, by_element=False, fine_keV=0.5, broaden=True, *,
                   stopping_tables=None):
    """Expected counts in channels centred at E_keV (keV, uniform spacing), with detector resolution.
    by_element=True also returns {element: counts}. A rough layer (setup.rough) is the weighted sum of
    smooth-layer spectra over its thickness distribution; intermixed interfaces (setup.mix) are graded
    sublayers."""
    slabs = slabs or _slab_counts(sample)
    total_fine, parts_fine, r = 0.0, {}, None
    for wk, s, sl in _variants(sample, slabs, setup):
        with m2_stopping():
            r = R.simulate(setup.E0_keV, setup.theta_deg, _to_layers(s, sl), alpha_deg=setup.alpha_deg,
                           dz_nm=1.0, bin_keV=fine_keV, stopping_tables=stopping_tables)
        total_fine = total_fine + wk * r["counts"]
        if by_element:
            for el, v in r["by_element"].items():
                parts_fine[el] = parts_fine.get(el, 0.0) + wk * v
    scale = setup.psr / (r["ions"] * r["omega_sr"])

    def proc(y):
        y = y * scale
        if broaden:
            y = gaussian_broaden(r["E_keV"], y, setup.fwhm_keV)
        return _rebin(r["E_keV"], y, np.asarray(E_keV, float))

    total = proc(total_fine)
    if by_element:
        return total, {s: proc(v) for s, v in parts_fine.items()}
    return total


def synthetic_spectrum(sample, setup, E_keV, seed=None):
    """Blind test spectrum: forward model + detector resolution + Poisson counting noise."""
    return poisson_sample(model_spectrum(sample, setup, E_keV), seed)


# ======================================================================================
# Objective 2 -- thickness
# ======================================================================================
def signal_edges(E_keV, counts, window, smooth_keV=None):
    """Front (high-energy) and back (low-energy) half-maximum edges of an isolated signal in
    window=(E_lo, E_hi). Each edge uses half of the signal height next to that edge.
    Returns dict(front, back, width, height_front, height_back, area)."""
    E, y = np.asarray(E_keV, float), np.asarray(counts, float)
    m = (E >= window[0]) & (E <= window[1])
    E, y = E[m], y[m]
    dE = E[1] - E[0]
    nb = max(1, int(round((smooth_keV or 3 * dE) / dE)))
    ys = np.convolve(y, np.ones(nb) / nb, mode="same")
    top = ys.max()
    above = np.nonzero(ys > 0.25 * top)[0]
    i_lo, i_hi = above[0], above[-1]
    span = max(3, int(round(0.25 * (i_hi - i_lo))))                  # region next to each edge
    h_front = ys[max(i_lo, i_hi - span):i_hi + 1].max()
    h_back = ys[i_lo:min(i_hi, i_lo + span) + 1].max()

    def crossing(i_start, step, level):
        i = i_start
        while 0 <= i + step < len(ys) and ys[i] >= level:
            i += step
        j = i - step                                                  # ys[j] >= level > ys[i]
        return E[i] + (level - ys[i]) * (E[j] - E[i]) / (ys[j] - ys[i])

    i_peak_f = i_hi - np.argmax(ys[i_hi::-1][:span + 1] >= h_front * 0.999)
    i_peak_b = i_lo + np.argmax(ys[i_lo:][:span + 1] >= h_back * 0.999)
    front = crossing(i_peak_f, +1, 0.5 * h_front)
    back = crossing(i_peak_b, -1, 0.5 * h_back)
    return {"front": front, "back": back, "width": front - back, "height_front": h_front,
            "height_back": h_back, "area": y.sum()}


def _path(E_start, comp, Nt, cosf, n=400):
    """Energy after crossing Nt (1e15 at/cm^2) of material comp at angle 1/cosf (midpoint steps)."""
    E, d = E_start, Nt / n / cosf / 1e3          # eps [eV per 1e15] * d -> keV
    with m2_stopping():
        for _ in range(n):
            E = E - _eps_raw(E - 0.5 * _eps_raw(E, comp) * d, comp) * d
    return E


def width_of_film(Nt, comp, setup, sym=None):
    """Energy width of the signal of element sym from a surface film of areal density Nt."""
    sym = sym or max(comp, key=lambda s: mass(s))
    E_back_in = _path(setup.E0_keV, comp, Nt, setup.cos_a)
    E_back_out = _path(K(sym, setup) * E_back_in, comp, Nt, setup.cos_b)
    return K(sym, setup) * setup.E0_keV - E_back_out


def stopping_factor_surface(comp, setup, sym=None):
    """[eps]_0 = K*eps(E0)/cos(alpha) + eps(K*E0)/cos(beta)  [eV per 1e15 at/cm^2] (surface energy approx.)."""
    sym = sym or max(comp, key=lambda s: mass(s))
    k = K(sym, setup)
    return k * eps_mix(setup.E0_keV, comp) / setup.cos_a + eps_mix(k * setup.E0_keV, comp) / setup.cos_b


def areal_density_from_width(dE_keV, comp, setup, sym=None):
    """Width method: invert dE(Nt) with the full energy-loss integral (no surface approximation)."""
    f = lambda Nt: width_of_film(Nt, comp, setup, sym) - dE_keV
    hi = 2.0 * dE_keV * 1e3 / stopping_factor_surface(comp, setup, sym) + 10.0
    return brentq(f, 1e-3, hi, xtol=1e-4)


def areal_density_from_area(area, sym, comp, setup, iterations=6):
    """Area method: N_sym*t = A cos(alpha) / (psr <sigma>), <sigma> averaged over the ion energies
    inside the film (iterated, since those energies depend on Nt). Returns total areal density of the
    layer (all elements), i.e. N_sym*t / fraction_of_sym."""
    frac = comp[sym] / sum(comp.values())
    Nt = area * setup.cos_a / (setup.psr * sigma(sym, setup.E0_keV, setup) * 1e15) / frac
    for _ in range(iterations):
        depth = np.linspace(0, Nt, 41)
        E_in = [setup.E0_keV] + [_path(setup.E0_keV, comp, x, setup.cos_a, n=60) for x in depth[1:]]
        s_mean = np.mean(sigma(sym, np.array(E_in), setup))
        Nt = area * setup.cos_a / (setup.psr * s_mean * 1e15) / frac
    return Nt


def thickness_nm(Nt, n_cm3):
    """Areal density [1e15 at/cm^2] -> thickness [nm] for atomic density n [atoms/cm^3]."""
    return Nt * 1e15 / n_cm3 * 1e7


def atomic_density(comp, rho_g_cm3=None):
    """Atomic density [atoms/cm^3]. Without rho: bulk value of a pure element from rbs_sim.ATOM_DENSITY.
    With rho (g/cm^3): n = rho * N_A / (mean atomic mass)."""
    tot = sum(comp.values())
    if rho_g_cm3 is None:
        if len(comp) != 1:
            raise ValueError("give the mass density for a compound")
        return R.ATOM_DENSITY[next(iter(comp))]
    m_mean = sum(f / tot * mass(s) for s, f in comp.items())
    return rho_g_cm3 * 6.02214076e23 / m_mean


# ---------------- full-spectrum Poisson fit ----------------
@dataclass
class FitResult:
    names: list
    values: np.ndarray
    errors: np.ndarray          # 1-sigma statistical (counting) errors from the Fisher information
    corr: np.ndarray
    sample: list
    setup: Setup
    model: np.ndarray           # expected counts in the fitted channels
    E_keV: np.ndarray
    counts: np.ndarray
    mask: np.ndarray
    chi2_red: float
    deviance: float
    success: bool
    fisher: np.ndarray = None   # Fisher information in scaled parameters (p / scale)
    scale: np.ndarray = None    # parameter scales used by the optimiser
    bounds: list = field(default_factory=list)   # (lower, upper) of each parameter

    def value(self, name):
        return float(self.values[self.names.index(name)])

    def error(self, name):
        return float(self.errors[self.names.index(name)])

    def table(self):
        return "\n".join(f"{n:>12s} = {v:.5g} +/- {e:.2g}" for n, v, e in zip(self.names, self.values, self.errors))


def _apply(p, names, sample, setup):
    """Parameter vector -> (sample, setup, energy shift). Parameter names:
       'Nt:i'      areal density of layer i
       'x:i:El'    atomic fraction of element El in binary layer i (partner gets 1-x)
       'psr'       ions x sr
       'offset'    energy-axis correction [keV]   E_true = gain * E_data + offset
       'gain'      energy-axis scale factor (default 1)
       'fwhm'      detector resolution [keV]
       'bkg'       flat background [counts per channel] (pile-up, electronic noise in real spectra)
       'rough:i'   relative roughness sigma/mean of layer i (Gamma thickness distribution)
       'mix:i'     width s [1e15 at/cm^2] of an erfc intermixing profile between layers i and i+1"""
    sample = [(dict(c), Nt) for c, Nt in sample]
    setup = replace(setup, rough=dict(setup.rough or {}), mix=dict(setup.mix or {}))
    shift, gain, bkg = 0.0, 1.0, 0.0
    for v, n in zip(p, names):
        parts = n.split(":")
        if parts[0] == "Nt":
            i = int(parts[1])
            sample[i] = (sample[i][0], v)
        elif parts[0] == "x":
            i, el = int(parts[1]), parts[2]
            other = [s for s in sample[i][0] if s != el]
            if len(other) != 1:
                raise ValueError("composition fit needs a binary layer")
            sample[i] = ({el: v, other[0]: 1.0 - v}, sample[i][1])
        elif n == "psr":
            setup.psr = v
        elif n == "offset":
            shift = v
        elif n == "gain":
            gain = v
        elif n == "bkg":
            bkg = v
        elif n == "fwhm":
            setup.fwhm_keV = v
        elif parts[0] == "rough":
            setup.rough[int(parts[1])] = v
        elif parts[0] == "mix":
            setup.mix[int(parts[1])] = v
        else:
            raise ValueError(n)
    return sample, setup, shift, gain, bkg


def _default_bounds(name, v):
    if name.startswith("Nt"):
        return 1e-3, max(10 * v, 100.0)
    if name.startswith("x"):
        return 1e-4, 1 - 1e-4
    if name == "psr":
        return 0.2 * v, 5 * v
    if name == "offset":
        return v - 40.0, v + 40.0
    if name == "gain":
        return 0.97, 1.03
    if name == "bkg":
        return 0.0, 1e4
    if name == "fwhm":
        return 3.0, 80.0
    if name.startswith("rough"):
        return 0.0, 1.5
    if name.startswith("mix"):
        return 0.0, 400.0
    raise ValueError(name)


def _mix_room(sample, setup, free, i):
    """[(j, k, available)] for the two neighbours j of interface i: 0.95 x the areal density of j, less what an
    intermixed interface k on the other side of j takes (half of it if k is fitted too; its fixed zone from
    setup.mix otherwise). k is None when j has no intermixable interface on its other side."""
    fixed_mix = {int(m): v for m, v in (setup.mix or {}).items()}
    room = []
    for j, k in ((i, i - 1), (i + 1, i + 1)):          # neighbour layer j, interface k on its other side
        a = MIX_MAX_SHARE * sample[j][1]
        if 0 <= k < len(sample) - 1:
            if f"mix:{k}" in free:
                a *= 0.5
            else:
                a -= mix_cuts(sample, {k: fixed_mix.get(k, 0.0)}).get(k, 0.0)
        else:
            k = None
        room.append((j, k, max(a, 0.0)))
    return room


def mix_s_max(sample, setup, free, i, margin=0.8):
    """Default upper bound of the fit parameter 'mix:i': keeps the zone inside the limits of mix_cuts with a
    margin, so that two fitted widths on both sides of one layer cannot meet the joint limit together.
    The bound is computed from the STARTING areal densities. If the fit then lowers a shared layer by more than
    the margin allows, the joint limit can still act (e.g. Cr 30 -> 20 with both widths at 4.56: the model
    uses 3.8 on each side); fit_diagnostics warns and applied_mix gives the widths actually used.
    Returns 0 when a neighbour has no room left (see fit_spectrum, which then stops with an explanation)."""
    return margin * min(a for _, _, a in _mix_room(sample, setup, free, i)) / MIX_ZONE


def _no_mix_room_message(sample, setup, free, i):
    for j, k, a in _mix_room(sample, setup, free, i):
        if a <= 0.0:
            comp = "".join(sample[j][0])
            if k is not None:
                s_k = {int(m): v for m, v in (setup.mix or {}).items()}.get(k, 0.0)
                return (f"'mix:{i}' cannot be fitted: layer {j} ({comp}, {sample[j][1]:g}e15 at/cm2) has no room left "
                        f"for intermixing, because the fixed intermixing 'mix:{k}' (s = {s_k:g}) already takes the "
                        f"{MIX_MAX_SHARE:.0%} of it that the zones may use. Reduce the fixed width of 'mix:{k}', or fit "
                        f"both sides (add 'mix:{k}' to the free parameters).")
            return f"'mix:{i}' cannot be fitted: layer {j} ({comp}) has a zero areal density."
    return f"'mix:{i}' cannot be fitted: no room for an intermixing zone."


def fit_spectrum(E_keV, counts, sample, setup, free, window, offset=0.0, bounds=None, max_nfev=300):
    """Poisson maximum-likelihood fit of the spectrum in window=(E_lo, E_hi).
    sample, setup: starting values; free: parameter names (see _apply); offset: start value of the
    energy-axis correction (the model is evaluated at gain * E_keV + offset).
    Statistical errors: inverse Fisher information F_ab = sum_i (dmu_i/da)(dmu_i/db)/mu_i."""
    E_keV, counts = np.asarray(E_keV, float), np.asarray(counts, float)
    mask = (E_keV >= window[0]) & (E_keV <= window[1])
    slabs = _slab_counts(sample)
    p0, lo, hi = [], [], []
    for n in free:
        if n.startswith("Nt"):
            v = sample[int(n.split(":")[1])][1]
        elif n.startswith("x"):
            i, el = int(n.split(":")[1]), n.split(":")[2]
            v = sample[i][0][el] / sum(sample[i][0].values())
        elif n == "psr":
            v = setup.psr
        elif n == "offset":
            v = offset
        elif n == "gain":
            v = 1.0
        elif n == "bkg":
            v = 1.0
        elif n.startswith("rough"):
            v = (setup.rough or {}).get(int(n.split(":")[1]), 0.0) or 0.15
        elif n.startswith("mix"):
            v = (setup.mix or {}).get(int(n.split(":")[1]), 0.0) or 10.0
        else:
            v = setup.fwhm_keV
        b = (bounds or {}).get(n, _default_bounds(n, v))
        if n.startswith("mix") and not (bounds and n in bounds):
            # keep s below the limits of mix_cuts (with margin, since the areal densities are fitted too):
            # beyond them the model no longer follows s
            s_max = mix_s_max(sample, setup, free, int(n.split(":")[1]))
            if s_max <= 0.0:                 # would give the optimiser the bounds (0, 0)
                raise ValueError(_no_mix_room_message(sample, setup, free, int(n.split(":")[1])))
            b = (0.0, min(b[1], s_max))
            v = min(v, 0.5 * s_max)
        p0.append(min(max(v, b[0] * 1.0001), b[1] * 0.9999))
        lo.append(b[0])
        hi.append(b[1])
    p0, lo, hi = map(np.array, (p0, lo, hi))
    y = counts[mask]

    fixed_shift = 0.0 if "offset" in free else offset

    def mu_of(p):
        s, st, shift, gain, bkg = _apply(p, free, sample, setup)
        return np.clip(model_spectrum(s, st, gain * E_keV[mask] + shift + fixed_shift, slabs=slabs) + bkg,
                       1e-9, None)

    def resid(p):                                    # Poisson deviance residuals
        mu = mu_of(p)
        t = np.where(y > 0, y * np.log(np.where(y > 0, y, 1.0) / mu), 0.0)
        return np.sign(y - mu) * np.sqrt(np.clip(2 * (mu - y + t), 0, None))

    scale = np.where(p0 != 0, np.abs(p0), 1.0)
    sol = least_squares(lambda q: resid(q * scale), p0 / scale, bounds=(lo / scale, hi / scale),
                        diff_step=1e-3, x_scale="jac", max_nfev=max_nfev)
    if not sol.success and sol.status == 0:          # evaluation limit reached: restart once from there
        sol = least_squares(lambda q: resid(q * scale), sol.x, bounds=(lo / scale, hi / scale),
                            diff_step=1e-3, x_scale="jac", max_nfev=max_nfev)
    p = sol.x * scale
    mu = mu_of(p)
    J = np.empty((mu.size, p.size))
    for a in range(p.size):                          # central differences for dmu/dp
        h = 1e-3 * (abs(p[a]) if p[a] != 0 else 1.0)
        pp, pm = p.copy(), p.copy()
        pp[a] += h
        pm[a] -= h
        J[:, a] = (mu_of(pp) - mu_of(pm)) / (2 * h)
    Js = J * scale                                   # work in scaled parameters (psr ~ 1e11 vs x ~ 1)
    F = Js.T @ (Js / mu[:, None])
    cov = np.linalg.pinv(F) * np.outer(scale, scale)
    err = np.sqrt(np.clip(np.diag(cov), 0, None))
    corr = cov / np.outer(err, err) if np.all(err > 0) else np.full_like(cov, np.nan)
    s_fit, st_fit, _, _, _ = _apply(p, free, sample, setup)
    used = mu > 1e-3                                 # channels that can hold counts at all
    chi2 = float(np.sum((y[used] - mu[used]) ** 2 / mu[used]))
    return FitResult(list(free), p, err, corr, s_fit, st_fit, mu, E_keV[mask], y, mask,
                     chi2 / max(1, used.sum() - p.size), float(np.sum(resid(p) ** 2)), bool(sol.success),
                     F, scale, list(zip(lo, hi)))


def align_energy(E_keV, counts, sample, setup, window, shifts=np.arange(-80, 80.5, 1.0)):
    """Coarse energy-offset search before a fit: the shift that best correlates sqrt(data) with
    sqrt(model). Returns the shift [keV] to use as the fit's starting 'offset'."""
    E_keV, counts = np.asarray(E_keV, float), np.asarray(counts, float)
    m = (E_keV >= window[0]) & (E_keV <= window[1])
    dE = np.median(np.diff(E_keV))
    grid = np.arange(window[0] - 100, window[1] + 100, dE)
    mu = np.sqrt(model_spectrum(sample, setup, grid))
    yd = np.sqrt(counts[m])
    if yd.size < 3 or np.std(yd) == 0:              # nothing to align on (empty or flat window)
        return 0.0

    def score(sh):
        mm = np.interp(E_keV[m] + sh, grid, mu)
        return np.corrcoef(yd, mm)[0, 1] if np.std(mm) > 0 else -np.inf
    return float(max(shifts, key=score))


def best_start(E_keV, counts, sample, setup, free, window, offset=0.0,
               factors=(0.25, 0.5, 1.0, 2.0, 4.0, 8.0), fractions=(0.15, 0.3, 0.5, 0.7, 0.85)):
    """Coarse grid search for starting values before fit_spectrum: all fitted areal densities scaled
    together by each factor, and each fitted fraction stepped over a grid; the combination with the
    lowest Poisson deviance wins (normalisation optimised analytically when the dose is free).
    Protects the fit against poor starting values, which also fix its integration grid."""
    import itertools
    E, y = np.asarray(E_keV, float), np.asarray(counts, float)
    m = (E >= window[0]) & (E <= window[1])
    yy = y[m]
    nt_layers = [int(n.split(":")[1]) for n in free if n.startswith("Nt:")]
    x_pars = [(int(n.split(":")[1]), n.split(":")[2]) for n in free if n.startswith("x:")]
    best, best_dev = sample, np.inf
    for fac, *xs in itertools.product(factors, *[fractions] * len(x_pars)):
        trial = [(dict(c), Nt * fac if i in nt_layers else Nt) for i, (c, Nt) in enumerate(sample)]
        for (i, el), xv in zip(x_pars, xs):
            other = next(e for e in trial[i][0] if e != el)
            trial[i] = ({el: xv, other: 1 - xv}, trial[i][1])
        mu = np.clip(model_spectrum(trial, setup, E[m] + offset), 1e-9, None)
        if "psr" in free:
            mu *= yy.sum() / mu.sum()
        t = np.where(yy > 0, yy * np.log(np.where(yy > 0, yy, 1.0) / mu), 0.0)
        dev = 2 * np.sum(mu - yy + t)
        if dev < best_dev:
            best, best_dev = trial, dev
    return best


# limits on the 1-sigma counting error above which a parameter is reported as poorly determined ('weak')
# or not determined ('none'); relative for areal density, dose and resolution, absolute otherwise
ESTIMABLE_LIMITS = {"Nt": ("rel", 0.2, 0.5), "x": ("abs", 0.05, 0.2), "psr": ("rel", 0.05, 0.3),
                    "fwhm": ("rel", 0.15, 0.5), "offset": ("abs", 3.0, 20.0), "gain": ("abs", 0.002, 0.01),
                    "rough": ("abs", 0.1, 0.5), "mix": ("rel", 0.3, 1.0)}


def estimability(fit, min_counts=10, vif_weak=1e3, singular=1e-8):
    """Can each fitted parameter be determined from the counts in the fit window? This is a separate
    question from whether the optimiser converged: a fit of a window that holds no signal of a layer
    'converges' at the starting value with a zero error. For every parameter the test uses the Fisher
    information of the Poisson likelihood at the fitted values:
      * no information (the expected counts do not change with it: its signal is outside the window), or a
        direction of the information matrix with (numerically) zero curvature (only a combination of
        parameters is fixed by the data, e.g. dose x areal density of a thin film without the substrate)
        -> 'none'
      * 1-sigma counting error above the limits in ESTIMABLE_LIMITS, or at a bound of its allowed range
        -> 'weak' or 'none'
      * variance inflation above vif_weak (nearly degenerate with another parameter) -> 'weak'
    The flat background may sit at its lower bound (zero) without a warning.
    Returns [{name, value, error, status ('ok' | 'weak' | 'none'), reason}], errors from the information
    matrix (equal to fit.errors when it is well conditioned)."""
    names, p = fit.names, np.asarray(fit.values, float)
    out = [{"name": n, "value": float(v), "error": float(e), "status": "ok", "reason": ""}
           for n, v, e in zip(names, p, fit.errors)]

    def mark(i, status, reason):
        if {"ok": 0, "weak": 1, "none": 2}[status] > {"ok": 0, "weak": 1, "none": 2}[out[i]["status"]]:
            out[i]["status"], out[i]["reason"] = status, reason

    n_counts = float(np.sum(fit.counts))
    if n_counts < min_counts:
        for i in range(len(out)):
            mark(i, "none", f"only {n_counts:.0f} counts in the fit window")
        return out
    if fit.fisher is None:                       # FitResult made elsewhere: fall back to the errors
        return out
    F, scale = np.asarray(fit.fisher, float), np.asarray(fit.scale, float)
    d = np.sqrt(np.clip(np.diag(F), 0, None))
    has = np.isfinite(d) & (d > 1e-12 * max(1.0, d.max(initial=0.0)))
    for i in np.nonzero(~has)[0]:
        out[i]["error"] = float("inf")
        mark(i, "none", "the counts in the window do not depend on it (its signal is outside the window)")
    idx = np.nonzero(has)[0]
    if idx.size:
        C = F[np.ix_(idx, idx)] / np.outer(d[idx], d[idx])
        lam, V = np.linalg.eigh(C)
        flat = lam < singular
        for k in np.nonzero(flat)[0]:
            members = [int(idx[j]) for j in np.nonzero(np.abs(V[:, k]) > 0.2)[0]]
            for i in members:
                partners = ", ".join(names[j] for j in members if j != i) or "other parameters"
                out[i]["error"] = float("inf")
                mark(i, "none", f"only a combination with {partners} is fixed by the data")
        good = ~np.isin(np.arange(idx.size), [j for k in np.nonzero(flat)[0]
                                                for j in np.nonzero(np.abs(V[:, k]) > 0.2)[0]])
        if good.any():
            g = idx[good]
            Cg = F[np.ix_(g, g)] / np.outer(d[g], d[g])
            inv = np.linalg.inv(Cg)
            corr = inv / np.sqrt(np.outer(np.diag(inv), np.diag(inv)))
            for a, i in enumerate(g):
                sig = scale[i] * np.sqrt(max(inv[a, a], 0.0)) / d[i]
                out[i]["error"] = float(sig)
                if inv[a, a] > vif_weak:
                    c = corr[a].copy()
                    c[a] = 0
                    j = int(np.argmax(np.abs(c)))
                    mark(i, "weak", f"strongly correlated with {names[g[j]]} (r = {c[j]:+.4f})")
    for i, n in enumerate(names):
        kind = n.split(":")[0]
        v, sig = out[i]["value"], out[i]["error"]
        if fit.bounds:
            lo, hi = fit.bounds[i]
            tol = 1e-5 * (hi - lo)
            at_lo = v <= lo + (max(tol, 0.5 * lo) if kind == "Nt" else tol)
            at_hi = v >= hi - tol
            if kind == "Nt" and at_lo:
                mark(i, "none", "went to zero: no signal of this layer in the window")
            elif kind in ("rough", "mix") and at_lo:
                pass                                  # zero roughness / no intermixing is a valid answer
            elif (at_lo and kind != "bkg") or at_hi:
                mark(i, "none", f"stopped at the {'lower' if at_lo else 'upper'} limit of its allowed range "
                                f"({lo:.4g} to {hi:.4g}): the limit, not the data, sets the value")
        if kind in ESTIMABLE_LIMITS and np.isfinite(sig):
            how, weak, none = ESTIMABLE_LIMITS[kind]
            size = sig / abs(v) if how == "rel" and v != 0 else (np.inf if how == "rel" else sig)
            if how == "rel":
                shown = "more than 10 times the value" if size > 10 else f"{100 * size:.0f} % of the value"
            else:
                shown = f"±{size:.3g}"
            if size > none:
                mark(i, "none", f"counting error {shown}: not determined by the data in the window")
            elif size > weak:
                mark(i, "weak", f"counting error {shown}: poorly determined")
    return out


def usable(fit, names=None):
    """True when the optimiser converged and every quantity of interest (areal densities and fractions by
    default, or the given parameter names) can be determined from the data."""
    est = {e["name"]: e for e in estimability(fit)}
    names = names or [n for n in fit.names if n.startswith(("Nt", "x"))]
    return bool(fit.success) and all(est[n]["status"] != "none" for n in names)


def fit_diagnostics(fit, max_chi2_red=5.0):
    """Plain-language warnings about a FitResult. Convergence of the optimiser and estimability of each
    parameter are reported separately (see estimability()); also too few counts and a reduced chi-square
    so large that the model misses real features (then the statistical errors underestimate the true
    uncertainty)."""
    w = []
    if not fit.success:
        w.append("the optimiser did not report convergence: treat the numbers as unreliable")
    if fit.counts.sum() < 100:
        w.append(f"only {int(fit.counts.sum())} counts in the fit window")
    for e in estimability(fit):
        if e["status"] == "none":
            w.append(f"{e['name']} cannot be determined: {e['reason']}")
        elif e["status"] == "weak":
            w.append(f"{e['name']} is poorly determined: {e['reason']}")
    if fit.chi2_red > max_chi2_red:
        w.append(f"reduced chi-square {fit.chi2_red:.1f}: the model misses features of the spectrum "
                 "(roughness, interdiffusion, detector tail); statistical errors are lower limits")
    return w + mix_warnings(fit.sample, fit.setup)


def mix_warnings(sample, setup):
    """One warning per intermixed interface whose applied width is smaller than the input (mix_cuts limits)."""
    w = []
    for i, (s_in, s_used) in applied_mix(sample, {int(k): v for k, v in (setup.mix or {}).items()}).items():
        if s_used < s_in * (1 - 1e-9):
            w.append(f"mix:{i}: the model used s = {s_used:.3g}, not {s_in:.3g} (1e15 at/cm2): the intermixing zones "
                     f"may take at most {MIX_MAX_SHARE:.0%} of a layer; report the applied width")
    return w


def overlap_check(sample, setup, E_keV, layer, a, b, max_fraction=0.01):
    """Can the atomic ratio of elements a (heavier) and b of one layer be taken from two peak areas?
    Judged from the (fitted) model of that layer and everything below it. The two windows are
        window a = [split, K_a E0 + 3 FWHM],    window b = [onset of b's signal - 2 FWHM, split),
    with the split at the lowest energy where a's signal exceeds b's. Each element is checked separately,
    so a weak signal next to a strong one is not hidden by a small combined fraction:
        loss_a = share of a's counts outside window a,  loss_b likewise,
        cont_a = counts of all other elements (b, substrate, deeper layers) in window a / a's counts there,
        cont_b likewise.
    The area ratio is allowed (key 'ok') only if all four are below max_fraction.
    Returns dict(split, window_a, window_b, loss_a, loss_b, cont_a, cont_b, worst, ok)."""
    comp, Nt = sample[layer]
    one = [({a: comp[a], b: comp[b]}, Nt)] + [(dict(c), n) for c, n in sample[layer + 1:]]
    total, parts = model_spectrum(one, setup, E_keV, by_element=True)
    pa, pb = parts[a], parts[b]
    E = np.asarray(E_keV, float)
    bad = {"split": float("nan"), "window_a": None, "window_b": None, "loss_a": 1.0, "loss_b": 1.0,
           "cont_a": np.inf, "cont_b": np.inf, "worst": 1.0, "ok": False}
    lo, hi = K(b, setup) * setup.E0_keV - 3 * setup.fwhm_keV, K(a, setup) * setup.E0_keV + 3 * setup.fwhm_keV
    m = (E > lo) & (E < hi)
    if not np.any(m) or pa.sum() <= 0 or pb.sum() <= 0 or pa[m].sum() <= 0 or pb[m].sum() <= 0:
        return bad
    cross = np.nonzero(m & (pa >= pb))[0]
    split = float(E[cross[0]]) if cross.size else float(E[m][-1])
    b_lo = float(E[np.nonzero(pb > 0.02 * pb.max())[0][0]]) - 2 * setup.fwhm_keV
    in_a = (E >= split) & (E <= hi)
    in_b = (E >= b_lo) & (E < split)
    if pa[in_a].sum() <= 0 or pb[in_b].sum() <= 0:
        return {**bad, "split": split}
    others_a, others_b = (total - pa)[in_a].sum(), (total - pb)[in_b].sum()
    r = {"split": split, "window_a": (split, hi), "window_b": (b_lo, split),
         "loss_a": float(max(0.0, 1 - pa[in_a].sum() / pa.sum())), "loss_b": float(max(0.0, 1 - pb[in_b].sum() / pb.sum())),
         "cont_a": float(max(others_a, 0.0) / pa[in_a].sum()), "cont_b": float(max(others_b, 0.0) / pb[in_b].sum())}
    r["worst"] = max(r["loss_a"], r["loss_b"], r["cont_a"], r["cont_b"])
    r["ok"] = bool(r["worst"] < max_fraction)
    return r


def signal_overlap(sample, setup, E_keV, layer, a, b):
    """(split energy, worst per-element fraction) from overlap_check(); the area ratio is meaningful only
    when the fraction is small (below 1 %). Kept for scripts that use the two numbers."""
    r = overlap_check(sample, setup, E_keV, layer, a, b)
    return r["split"], float(r["worst"])


def area_check(fit, E_keV, counts, min_share=0.7):
    """Area estimate of each element's total areal density, using the fitted dose and calibration:
    counts in the element's window minus the flat background and the other elements' fitted counts,
    divided by the element's fitted counts, times its fitted areal density. The window spans the
    element's signal (above 2 % of its maximum, +/- 2 FWHM) and stops where another element's signal
    becomes larger. Unlike the fit, this counts every atom of the element whatever its depth profile
    (roughness, interdiffusion tails). Elements of the substrate and elements whose window is
    dominated by other signals (share < min_share) are skipped. Returns {element: areal density}."""
    E = np.asarray(E_keV, float)
    gain = fit.value("gain") if "gain" in fit.names else 1.0
    off = fit.value("offset") if "offset" in fit.names else 0.0
    bkg = fit.value("bkg") if "bkg" in fit.names else 0.0
    Ec = gain * E + off
    _, parts = model_spectrum(fit.sample, fit.setup, Ec, by_element=True)
    substrate = set(fit.sample[-1][0])
    out = {}
    for el, own in parts.items():
        if el in substrate or own.max() <= 0:
            continue
        core = np.nonzero(own > 0.02 * own.max())[0]
        lo, hi = Ec[core[0]] - 2 * fit.setup.fwhm_keV, Ec[core[-1]] + 2 * fit.setup.fwhm_keV
        E_peak = Ec[np.argmax(own)]
        for o, other in parts.items():
            if o == el:
                continue
            below = (Ec < E_peak) & (other > own)
            above = (Ec > E_peak) & (other > own)
            if below.any():
                lo = max(lo, Ec[below].max())
            if above.any():
                hi = min(hi, Ec[above].min())
        w = (Ec >= lo) & (Ec <= hi)
        others = sum(v for k, v in parts.items() if k != el)
        share = own[w].sum() / max((own[w] + others[w]).sum(), 1e-12)
        if share < min_share:
            continue
        net = np.asarray(counts, float)[w].sum() - bkg * w.sum() - others[w].sum()
        Nt_model = sum(Nt * c.get(el, 0.0) / sum(c.values()) for c, Nt in fit.sample)
        out[el] = float(Nt_model * net / own[w].sum())
    return out


def refit_systematics(E_keV, counts, fit, window, offset=0.0, rel_stopping=0.04, rel_dose=0.03,
                      dose_fitted=False):
    """Propagate the stopping-power and dose uncertainties by repeating the fit with perturbed inputs
    (stopping x (1+rel_stopping); dose x (1+rel_dose) when the dose is fixed). Returns
    {parameter: (shift from stopping, shift from dose)} using the fit's own parameter names."""
    start = fit.sample
    with scaled_stopping(1 + rel_stopping):
        fs = fit_spectrum(E_keV, counts, start, fit.setup, fit.names, window, offset=offset)
    out = {n: [abs(fs.value(n) - fit.value(n)), 0.0] for n in fit.names}
    if not dose_fitted and rel_dose:
        st = replace(fit.setup, psr=fit.setup.psr * (1 + rel_dose))
        fd = fit_spectrum(E_keV, counts, start, st, fit.names, window, offset=offset)
        for n in fit.names:
            out[n][1] = abs(fd.value(n) - fit.value(n))
    return {n: tuple(v) for n, v in out.items()}


# ======================================================================================
# Objective 3 -- composition
# ======================================================================================
def find_edges(E_keV, counts, fwhm_keV, min_step_frac=0.03, n_sigma=5.0, E_min_keV=None):
    """Front edges (counts drop with increasing energy) in a spectrum, highest energy first.
    Each edge: dict(E_edge = half-step position, step, below, above). A step must exceed
    min_step_frac of the maximum and n_sigma counting-noise standard deviations. Only energies above
    E_min_keV are searched (default: 0.3 x the highest energy with counts). For a thin film the
    half-step position is biased upward; refine it with surface_edge()."""
    E, y = np.asarray(E_keV, float), np.asarray(counts, float)
    if E_min_keV is None:
        E_min_keV = 0.3 * E[np.nonzero(y > 0)[0][-1]] if np.any(y > 0) else E[0]
    dE = E[1] - E[0]
    sig = max(0.5 * fwhm_keV / 2.3548 / dE, 0.5)
    x = np.arange(-int(4 * sig) - 1, int(4 * sig) + 2)
    k = np.exp(-0.5 * (x / sig) ** 2)
    ys = np.convolve(y, k / k.sum(), mode="same")
    d = np.gradient(ys, E)
    w = max(1, int(round(fwhm_keV / dE)))
    pad = np.concatenate([ys, np.zeros(5 * w + 1)])            # zero counts above the last channel
    edges = []
    for i in range(5 * w, len(E)):
        if E[i] < E_min_keV or not (d[i] < 0 and d[i] <= d[i - 1] and (i + 1 >= len(d) or d[i] <= d[i + 1])):
            continue
        below, above = pad[i - 2 * w:i - w].mean(), pad[i + w:i + 2 * w].mean()
        outer_b, outer_a = pad[i - 5 * w:i - 4 * w].mean(), pad[i + 4 * w:i + 5 * w].mean()
        # step S on top of a linear slope b:  below-above = S + 3wb,  outer_b-outer_a = S + 9wb.
        # The slope correction may only reduce the step (outer windows can reach other signals).
        step = min(below - above, 0.5 * (3 * (below - above) - (outer_b - outer_a)))
        noise = np.sqrt((below + above) / w)
        if step < min_step_frac * ys.max() or step < n_sigma * noise:
            continue
        # a real edge is sharp: its steepest slope is ~ step / (sqrt(2 pi) sigma_total); a smooth
        # slope (e.g. the sloping top of a thick-film signal) is much flatter than its 'step'
        sig_tot = np.hypot(fwhm_keV / 2.3548, sig * dE)
        if -d[i] * np.sqrt(2 * np.pi) * sig_tot < 0.6 * step:
            continue
        level = 0.5 * (below + above)
        j = i
        while j < len(E) - 1 and ys[j] > level:
            j += 1
        while j > 0 and ys[j - 1] < level:
            j -= 1
        E_edge = E[j - 1] + (level - ys[j - 1]) * (E[j] - E[j - 1]) / (ys[j] - ys[j - 1]) if ys[j] != ys[j - 1] else E[j]
        edges.append({"E_edge": float(E_edge), "step": float(step), "below": float(below), "above": float(above)})
    # thin layers give peaks narrower than the step windows above: add significant peaks too, with the
    # edge at the high-energy half maximum
    from scipy.signal import find_peaks
    pk, props = find_peaks(ys, prominence=max(min_step_frac * ys.max(), 1.0), distance=max(1, w))
    for i, prom in zip(pk, props["prominences"]):
        if E[i] < E_min_keV or prom < n_sigma * np.sqrt(max(ys[i], 1.0) / w):
            continue
        level = ys[i] - 0.5 * prom
        j = i
        while j < len(E) - 1 and ys[j] > level:
            j += 1
        if j == i or ys[j] == ys[j - 1]:
            continue
        E_edge = E[j - 1] + (level - ys[j - 1]) * (E[j] - E[j - 1]) / (ys[j] - ys[j - 1])
        edges.append({"E_edge": float(E_edge), "step": float(prom), "below": float(ys[i]),
                      "above": float(ys[i] - prom)})
    merged = []
    for e in sorted(edges, key=lambda q: -q["step"]):          # keep the largest step within 1.5 FWHM
        if all(abs(e["E_edge"] - m["E_edge"]) > 1.5 * fwhm_keV for m in merged):
            merged.append(e)
    return sorted(merged, key=lambda q: -q["E_edge"])


def surface_edge(E_keV, counts, window, fwhm_keV):
    """Energy of the high-energy end of an isolated surface signal in window=(E_lo, E_hi).
    Thick signal (half-max width > 2 FWHM): half-maximum of the front edge.
    Thin signal: centroid + w/2 with the intrinsic width w from the variance,
    var = w^2/12 + sigma_det^2 (rectangle convolved with the Gaussian resolution)."""
    ed = signal_edges(E_keV, counts, window)
    if ed["width"] > 2 * fwhm_keV:
        return ed["front"], "half-maximum"
    E, y = np.asarray(E_keV, float), np.asarray(counts, float)
    m = (E >= window[0]) & (E <= window[1])
    E, y = E[m], np.clip(y[m], 0, None)
    c = np.sum(E * y) / y.sum()
    var = np.sum((E - c) ** 2 * y) / y.sum()
    w = np.sqrt(max(12 * (var - (fwhm_keV / 2.3548) ** 2), 0.0))
    return float(c + w / 2), "centroid + width/2"


def mass_from_K(Kval, theta_deg, M1=R.M_HE):
    """Invert the kinematic factor: target mass M2 [u] from K = E1/E0 (elastic, M2 > M1)."""
    k = np.sqrt(Kval)
    th = np.radians(theta_deg)
    a = M1 * (k - np.cos(th))
    disc = (a * k) ** 2 + (1 - k * k) * (a * a + (M1 * np.sin(th)) ** 2)
    return (a * k + np.sqrt(disc)) / (1 - k * k)


def identify_element(E_edge_keV, setup, candidates, sigma_E_keV=3.0, n_sigma=2.0):
    """Surface-edge energy -> target mass with an uncertainty -> candidate elements.
    sigma_E_keV: 1-sigma uncertainty of the edge position (edge fit + energy calibration).
    Returns dict(mass, mass_lo, mass_hi, matches=[(element, mass, distance in sigma)])."""
    M = float(mass_from_K(E_edge_keV / setup.E0_keV, setup.theta_deg))
    M_lo = float(mass_from_K((E_edge_keV - n_sigma * sigma_E_keV) / setup.E0_keV, setup.theta_deg))
    hiK = min((E_edge_keV + n_sigma * sigma_E_keV) / setup.E0_keV, 0.9999)
    M_hi = float(mass_from_K(hiK, setup.theta_deg))
    dMdE = (float(mass_from_K((E_edge_keV + 0.5) / setup.E0_keV, setup.theta_deg))
            - float(mass_from_K((E_edge_keV - 0.5) / setup.E0_keV, setup.theta_deg)))
    sig_M = dMdE * sigma_E_keV
    matches = sorted(((s, mass(s), abs(mass(s) - M) / sig_M) for s in candidates
                      if M_lo <= mass(s) <= M_hi), key=lambda t: t[2])
    nearest = min(candidates, key=lambda s: abs(mass(s) - M))
    return {"mass": M, "mass_lo": M_lo, "mass_hi": M_hi, "sigma_mass": sig_M, "matches": matches,
            "nearest": (nearest, mass(nearest), abs(mass(nearest) - M) / sig_M)}


def mass_resolution(sym, setup, dE_keV=None):
    """Smallest mass difference distinguishable near element sym when edges must differ by dE
    (default: one detector FWHM): dM = dE / (E0 * dK/dM2)."""
    dE_keV = dE_keV or setup.fwhm_keV
    M2, h = mass(sym), 0.01
    dKdM = (float(R.kinematic_factor(R.M_HE, M2 + h, setup.theta_deg))
            - float(R.kinematic_factor(R.M_HE, M2 - h, setup.theta_deg))) / (2 * h)
    return dE_keV / (setup.E0_keV * dKdM)


def atomic_ratio_from_areas(area_a, area_b, sym_a, sym_b, setup, E_a_keV=None, E_b_keV=None):
    """N_a/N_b from separated peak areas: (A_a/sigma_a)/(A_b/sigma_b). Q*Omega and stopping cancel
    for a thin film; E_* = ion energy at which the cross sections are evaluated (default E0).
    Returns (ratio, 1-sigma counting error)."""
    Ea = E_a_keV or setup.E0_keV
    Eb = E_b_keV or setup.E0_keV
    r = (area_a / sigma(sym_a, Ea, setup)) / (area_b / sigma(sym_b, Eb, setup))
    return float(r), float(r * np.sqrt(1.0 / area_a + 1.0 / area_b))
