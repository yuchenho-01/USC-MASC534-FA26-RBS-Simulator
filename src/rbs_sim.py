"""
rbs_sim.py -- RBS forward simulator (MASC 534, Objective 1)

Pipeline (ideal spectrum, no detector broadening):
    kinematic factor K  ->  energy loss (stopping power)  ->  Rutherford cross section
    ->  slab-by-slab sum  ->  RBS spectrum (counts vs. detected energy)

Assumptions: flat, laterally uniform layers; single scattering; Bragg additivity;
electronic stopping only; built-in Bethe formula is a placeholder (use set_stopping_table with SRIM/ASTAR data).
Internal units: energy in eV, length in cm (inputs in nm), cross section in cm^2/sr.
"""
import os
from dataclasses import dataclass
import numpy as np

# ---------------- constants ----------------
E2 = 1.43996          # e^2/(4*pi*eps0)  [eV nm]
MEC2 = 510998.95      # electron rest energy [eV]
AMU = 931.494102e6    # atomic mass unit [eV]
QE = 1.602176634e-19  # elementary charge [C]
M_HE, Z_HE = 4.002602, 2
E_MIN = 2.0e5         # below this energy (eV) the Bethe model is not trusted

# symbol: (Z, atomic mass [u], mean excitation energy I [eV]); None requires a table.
ELEMENTS = {
    "C": (6, 12.011, 81.0), "O": (8, 15.999, 95.0), "Al": (13, 26.982, 166.0),
    "Si": (14, 28.086, 173.0), "Ti": (22, 47.867, 233.0), "Ni": (28, 58.693, 311.0),
    "Cu": (29, 63.546, 322.0), "Ge": (32, 72.630, 350.0), "Ag": (47, 107.868, 470.0),
    "Ta": (73, 180.948, 718.0), "W": (74, 183.84, 727.0), "Au": (79, 196.967, 790.0),
    "V": (23, 50.9415, None), "Zn": (30, 65.38, None), "Zr": (40, 91.222, None),
    "Nb": (41, 92.90637, None), "Mo": (42, 95.95, None), "Ru": (44, 101.07, None),
    "Pd": (46, 106.42, None), "Sn": (50, 118.71, None), "Pb": (82, 207.2, None),
}
# atomic density of the elemental solids [atoms/cm^3]
ATOM_DENSITY = {"Al": 6.02e22, "Si": 4.99e22, "Ti": 5.67e22, "Ni": 9.14e22, "Cu": 8.49e22,
                "Ge": 4.41e22, "Ag": 5.86e22, "Ta": 5.55e22, "W": 6.30e22, "Au": 5.90e22,
                "V": 7.093e22, "Zn": 6.571e22, "Zr": 4.304e22, "Nb": 5.555e22,
                "Mo": 6.402e22, "Ru": 7.210e22, "Pd": 6.791e22, "Sn": 3.697e22, "Pb": 3.296e22}


@dataclass
class Layer:
    comp: dict          # atom fractions, e.g. {"Au": 1.0} or {"Ta": 0.4, "O": 0.6}
    thickness_nm: float
    n_cm3: float        # total atomic density [atoms/cm^3]


# ---------------- physics ----------------
def kinematic_factor(M1, M2, theta_deg):
    """K = E1/E0 for elastic scattering (lab frame, M2 > M1)."""
    th = np.radians(theta_deg)
    root = np.sqrt(M2**2 - (M1 * np.sin(th))**2)
    return ((root + M1 * np.cos(th)) / (M1 + M2))**2


def screening_factor_lecuyer(E_eV, Z1, M1, Z2, M2):
    """Electron-screening factor of L'Ecuyer et al. (1979): sigma / sigma_Rutherford = 1 - 0.049 Z1 Z2^(4/3) / E_cm[keV].
    Valid for scattering angles 90-180 deg and only when E_cm is much larger than 0.049 Z1 Z2^(4/3) keV.
    E_cm = E_lab * M2 / (M1 + M2)."""
    E_cm_keV = E_eV * 1e-3 * M2 / (M1 + M2)
    return 1.0 - 0.049 * Z1 * Z2**(4.0 / 3.0) / E_cm_keV


def rutherford_cross_section(E_eV, Z1, M1, Z2, M2, theta_deg, screening=None):
    """Differential cross section dsigma/dOmega [cm^2/sr], lab frame.
    screening=None: pure Rutherford (default, unchanged).  screening="lecuyer": multiplied by the L'Ecuyer factor."""
    th = np.radians(theta_deg)
    s = np.sqrt(1.0 - ((M1 / M2) * np.sin(th))**2)
    a = (Z1 * Z2 * E2 / (4.0 * E_eV))**2                       # nm^2
    sigma = a * 4.0 / np.sin(th)**4 * (s + np.cos(th))**2 / s * 1e-14
    if screening is None:
        return sigma
    if screening == "lecuyer":
        if theta_deg < 90.0:
            raise ValueError("The L'Ecuyer screening factor is only valid for scattering angles of 90-180 deg")
        return sigma * screening_factor_lecuyer(E_eV, Z1, M1, Z2, M2)
    raise ValueError(f"unknown screening model: {screening!r}")


STOPPING_TABLES = {}   # symbol -> (E [eV] ascending, eps [eV cm^2/atom]); overrides Bethe when present


def set_stopping_table(symbol, E_keV, eps_eV_per_1e15):
    """Load tabulated He stopping data (e.g. from SRIM / NIST ASTAR) for one element.
    E_keV: He energies; eps_eV_per_1e15: stopping cross section in eV/(1e15 atoms/cm^2)."""
    E = np.asarray(E_keV, float) * 1e3
    eps = np.asarray(eps_eV_per_1e15, float) * 1e-15
    o = np.argsort(E)
    STOPPING_TABLES[symbol] = (E[o], eps[o])


def load_astar(symbol, path):
    """Read a table copied from NIST ASTAR (helium ions).
    Column 1 = kinetic energy [MeV], column 2 = electronic stopping power [MeV cm^2/g].
    Header / text lines are skipped. Converts to eV/(1e15 atoms/cm^2) with eps = (S/rho) * A / N_A."""
    E, S = [], []
    for line in open(path, encoding="utf-8", errors="ignore"):
        tok = line.replace(",", " ").split()
        try:
            e, s_ = float(tok[0]), float(tok[1])
        except (ValueError, IndexError):
            continue
        E.append(e)
        S.append(s_)
    if len(E) < 5:
        raise ValueError(f"{path}: found only {len(E)} numeric rows; paste the ASTAR table into the file")
    eps = np.array(S) * ELEMENTS[symbol][1] * 1.66054e-3        # 1e6 eV/MeV * 1e15 / N_A
    set_stopping_table(symbol, np.array(E) * 1e3, eps)


def load_astar_folder(folder="data"):
    """Load every <Symbol>_ASTAR.txt found in `folder` (next to this file). Returns the symbols loaded."""
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), folder)
    loaded = []
    for sym in ELEMENTS:
        p = os.path.join(base, f"{sym}_ASTAR.txt")
        if os.path.exists(p):
            load_astar(sym, p)
            loaded.append(sym)
    return loaded


def stopping_cross_section(E_eV, symbol, stopping_tables=None):
    """Electronic stopping cross section of He in one element [eV cm^2 / atom].
    Uses the loaded table if available (log-log interpolation); otherwise a simple Bethe
    formula WITHOUT shell corrections (reasonable for light elements near 1-3 MeV,
    unreliable for heavy elements -- replace with SRIM/ASTAR data)."""
    table = (stopping_tables or {}).get(symbol, STOPPING_TABLES.get(symbol))
    if table is not None:
        Et, et = table
        return np.exp(np.interp(np.log(E_eV), np.log(Et), np.log(et)))
    Z2, _, I = ELEMENTS[symbol]
    if I is None:
        raise ValueError(f"No stopping table or mean excitation energy is available for {symbol}")
    mv2 = 2.0 * E_eV * MEC2 / (M_HE * AMU)                      # m_e v^2 [eV]
    L = np.maximum(np.log(2.0 * mv2 / I), 0.1)
    return 4.0 * np.pi * E2**2 * Z_HE**2 * Z2 / mv2 * L * 1e-14


def _eps_mix(E, comp, stopping_tables):
    """Bragg additivity: weighted sum over atom fractions."""
    return sum(f * stopping_cross_section(E, s, stopping_tables) for s, f in comp.items())


# ---------------- simulator ----------------
def simulate(E0_keV=2000.0, theta_deg=170.0, layers=None, Q_uC=10.0, solid_angle_msr=5.0,
             alpha_deg=0.0, dz_nm=1.0, bin_keV=1.0, screening=None, *, stopping_tables=None):
    """Return dict with detected-energy axis [keV], counts per channel and diagnostics.
    screening: None (pure Rutherford, default) or "lecuyer".
    stopping_tables: optional per-call tables in the same units as STOPPING_TABLES.
    Geometry (IBM): alpha = incidence angle from surface normal, beta = 180 - theta - alpha = exit angle."""
    ions = Q_uC * 1e-6 / (Z_HE * QE)
    omega = solid_angle_msr * 1e-3
    cos_a = np.cos(np.radians(alpha_deg))
    cos_b = np.cos(np.radians(180.0 - theta_deg - alpha_deg))

    slabs = []                                                  # (dz [cm], N [cm^-3], comp)
    for L in layers:
        n = max(1, int(round(L.thickness_nm / dz_nm)))
        slabs += [(L.thickness_nm / n * 1e-7, L.n_cm3, L.comp)] * n
    n = len(slabs)

    def loss(E, s, cosf):                                       # energy lost crossing slab s (midpoint rule)
        dz, N, comp = slabs[s]
        d = _eps_mix(E, comp, stopping_tables) * N * dz / cosf
        return _eps_mix(np.maximum(E - 0.5 * d, E_MIN), comp, stopping_tables) * N * dz / cosf

    # incoming: energy of the ion at every slab boundary
    Eb = np.empty(n + 1)
    Eb[0] = E0_keV * 1e3
    for s in range(n):
        Eb[s + 1] = max(Eb[s] - loss(Eb[s], s, cos_a), E_MIN)

    # outgoing: detected energy for scattering at each boundary, for each element
    elements = sorted({sym for L in layers for sym in L.comp})
    Eout = {}
    for sym in elements:
        E = kinematic_factor(M_HE, ELEMENTS[sym][1], theta_deg) * Eb
        for s in range(n - 1, -1, -1):
            E[s + 1:] = np.maximum(E[s + 1:] - loss(E[s + 1:], s, cos_b), E_MIN)
        Eout[sym] = E

    # yield of each slab, spread uniformly over its detected-energy interval
    edges = np.arange(0.0, E0_keV + bin_keV, bin_keV) * 1e3
    spec = {sym: np.zeros(len(edges) - 1) for sym in elements}
    for i, (dz, N, comp) in enumerate(slabs):
        Ec = 0.5 * (Eb[i] + Eb[i + 1])
        for sym, f in comp.items():
            Z2, M2, _ = ELEMENTS[sym]
            c = ions * omega * rutherford_cross_section(Ec, Z_HE, M_HE, Z2, M2, theta_deg, screening=screening) * N * f * dz / cos_a
            lo, hi = Eout[sym][i + 1], Eout[sym][i]
            if hi > lo and lo > E_MIN:
                ov = np.clip(np.minimum(hi, edges[1:]) - np.maximum(lo, edges[:-1]), 0, None)
                spec[sym] += c * ov / (hi - lo)

    return {"E_keV": 0.5 * (edges[1:] + edges[:-1]) / 1e3,
            "counts": sum(spec.values()), "by_element": spec,
            "E_in_boundaries_eV": Eb, "E_out_boundaries_eV": Eout,
            "ions": ions, "omega_sr": omega, "cos_alpha": cos_a, "cos_beta": cos_b}
