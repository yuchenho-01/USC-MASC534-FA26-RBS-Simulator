"""
spectrum_io.py -- read RBS spectra for the inverse analysis (MASC 534, Member 2)

* load_spectrum    : one entry point for uploads. Detects the format and always returns energies in keV:
                     HZDR raw spectrum (calibration from its header), SIMNRA 5.x .nra (calibration from
                     its setup), two columns energy_keV/counts, or two columns channel/counts (then a
                     calibration must be given; the reader refuses to guess).
* load_spectrum_csv / save_spectrum_csv : two-column files (energy_keV, counts), e.g. the blind tests.
* read_hzdr_txt   : raw spectrum files of the HZDR Ion Beam Center (RODARE record 1858).
* read_simnra_nra : SIMNRA 5.x project files (.nra) from the same record -- experimental setup,
  the expert-fitted target (areal densities in 1e15 at/cm^2) and SIMNRA's simulated spectrum.
All readers accept a file path, raw text, or a file-like object (e.g. a Streamlit upload).

Real data: Nichterwitz, Duschek, Zehner, Oswald, Heller, Leistner, "Stabilization of nanoscale iron
films by self-terminated electrodeposition in sulfate electrolyte" (dataset), RODARE (2022),
https://doi.org/10.14278/rodare.1858, licensed CC BY 4.0.
"""
import math
import numpy as np


def _text(src):
    """Text of a path, a file-like object or a string that already holds the file contents."""
    if hasattr(src, "read"):
        if hasattr(src, "seek"):
            src.seek(0)
        t = src.read()
        return t.decode("latin-1") if isinstance(t, bytes) else t
    if isinstance(src, bytes):
        return src.decode("latin-1")
    if isinstance(src, str) and ("\n" in src or len(src) > 4096):
        return src
    return open(src, encoding="latin-1").read()


# ---------------- simple CSV ----------------
def save_spectrum_csv(path, E_keV, counts, header=""):
    """Write energy [keV] and counts as two comma-separated columns. `header` lines are prefixed with #."""
    with open(path, "w", encoding="utf-8") as f:
        for line in header.strip().splitlines():
            f.write(f"# {line}\n")
        f.write("energy_keV,counts\n")
        for e, c in zip(E_keV, counts):
            f.write(f"{e:.3f},{int(round(c))}\n")


def _two_columns(text):
    E, C = [], []
    for line in text.splitlines():
        if line.lstrip().startswith("#"):
            continue
        tok = line.replace(",", " ").replace(";", " ").replace("\t", " ").split()
        try:
            e, c = float(tok[0]), float(tok[1])
        except (ValueError, IndexError):
            continue
        E.append(e)
        C.append(c)
    if len(E) < 10:
        raise ValueError("found fewer than 10 numeric rows; expected two columns: energy_keV, counts")
    return np.array(E), np.array(C)


def load_spectrum_csv(path_or_buffer):
    """Read a two-column spectrum (energy in keV, counts). Comment lines (#) and a text header are skipped.
    Returns (E_keV, counts) arrays. Use load_spectrum() for files whose format is not known."""
    return _two_columns(_text(path_or_buffer))


# ---------------- HZDR raw spectrum (.txt) ----------------
def read_hzdr_txt(path, detector=1):
    """Raw HZDR spectrum. Header 'key: value' lines, then 'Data:' followed by 8 columns
    (channel, counts) for detectors D1..D4. D1 is the RBS detector used in the SIMNRA fits.
    Returns dict(header=..., channel=..., counts=...)."""
    header, ch, counts, in_data = {}, [], [], False
    col = 2 * (detector - 1)
    for line in _text(path).splitlines():
        line = line.rstrip("\r\n")
        if line.startswith("Data:"):
            in_data = True
            continue
        if not in_data:
            if ":" in line and not line.startswith("---"):
                k, v = line.split(":", 1)
                header[k.strip()] = v.strip()
            continue
        tok = line.split()
        if len(tok) >= col + 2:
            try:
                ch.append(int(tok[col]))
                counts.append(float(tok[col + 1]))
            except ValueError:
                pass
    return {"header": header, "channel": np.array(ch), "counts": np.array(counts)}


# ---------------- SIMNRA 5.x project (.nra) ----------------
def read_simnra_nra(path):
    """Parse the parts of a SIMNRA 5.x .nra file needed for validation.
    Returns dict with
      alpha, beta, theta [deg]; E0 [keV]; psr (particles x sr); keV_per_ch, offset_keV, quad (calibration
      E = offset + keV_per_ch*ch + quad*ch^2); fwhm_keV;
      layers: list of (areal density [1e15 at/cm^2], {element: atomic fraction});
      exp: (channel, counts) experimental spectrum; sim: (channel, counts) SIMNRA total simulation;
      sim_elements: {element: (channel, counts)}."""
    L = _text(path).replace("\r", "").split("\n")
    out = {}
    i = L.index("Setup")
    a, b, t = map(float, L[i + 1].split())
    out["alpha"], out["beta"], out["theta"] = (math.degrees(v) for v in (a, b, t))
    out["E0"], out["psr"] = map(float, L[i + 2].split())
    out["keV_per_ch"], out["offset_keV"], out["quad"] = map(float, L[i + 3].split())
    out["fwhm_keV"] = float(L[i + 4].split()[0])

    j = L.index("Target")
    n, k, layers = int(L[j + 1]), j + 2, []
    for _ in range(n):
        h = L[k].split()
        ne, thick = int(h[0]), float(h[1])
        k += 1
        comp = {}
        for _ in range(ne):
            e = L[k].split()
            if float(e[3]) > 0:
                comp[e[0]] = float(e[3])
            k += 1 + int(e[4])
        k += 1
        layers.append((thick, comp))
    out["layers"] = layers

    def block(start):
        m = int(L[start + 1])
        rows = [L[r].split() for r in range(start + 2, start + 2 + m)]
        rows = [r for r in rows if len(r) >= 2]
        return np.array([int(r[0]) for r in rows]), np.array([float(r[1]) for r in rows])

    # the experimental spectrum follows the cross-section list; its block starts with the sample name
    s = L.index("Simulated")
    c = [q for q in range(j, s) if L[q].startswith("Cross-sections in the spectrum")][0]
    ncs = int(L[c].split(":")[1])

    def is_number(tok):
        try:
            float(tok)
            return True
        except ValueError:
            return False

    # The experimental block is: sample name, number of rows m, then m rows "channel counts", ending right
    # before "Simulated". Located by that structure, so a sample name that is a number (e.g. "10") works.
    e_start = None
    for q in range(c + 1 + 3 * ncs, s - 1):
        try:
            m = int(L[q + 1].strip())
        except ValueError:
            continue
        end = q + 2 + m
        if m > 0 and end <= s and all(not L[r].strip() for r in range(end, s)) \
                and len(L[q + 2].split()) >= 2 and is_number(L[q + 2].split()[0]):
            e_start = q
            break
    out["sample"] = L[e_start].strip() if e_start is not None else ""
    out["exp"] = block(e_start) if e_start is not None else (np.array([]), np.array([]))
    out["sim"] = block(s)
    sim_el, q = {}, s + 2 + int(L[s + 1])
    while q < len(L) and L[q].strip() and not L[q].startswith("Detector Resolution"):
        name = L[q].strip()
        try:
            sim_el[name] = block(q)
        except (ValueError, IndexError):
            break
        q = q + 2 + int(L[q + 1])
    out["sim_elements"] = sim_el
    return out


# ---------------- one entry point for uploads ----------------
def hzdr_setup(header):
    """Measurement conditions from an HZDR header (beam energy, detector angle = scattering angle,
    sample tilt = incidence angle, detector resolution, calibration of detector D1)."""
    def val(prefix):
        return float(next(v for k, v in header.items() if k.startswith(prefix)))
    return {"E0_keV": val("Beam Energy"), "theta_deg": val("Delta-Position"), "alpha_deg": val("Theta-Position"),
            "fwhm_keV": val("Detector Resolution"), "keV_per_ch": val("Calib.-Factor D1"),
            "offset_keV": val("Offset D1")}


def load_spectrum(src, keV_per_ch=None, offset_keV=0.0):
    """Read an uploaded spectrum of unknown format and return
    dict(E_keV, counts, kind, meta, notes). Energies are always in keV.
      kind = 'hzdr'     HZDR raw file; energy = offset + gain*channel from its header (detector D1)
             'simnra'   SIMNRA 5.x .nra; experimental spectrum, calibration from its setup
             'energy'   two columns energy_keV, counts
             'channels' two columns channel, counts; needs keV_per_ch (and offset_keV)
    Raises ValueError with an explanation for anything else."""
    text = _text(src).replace("\r\n", "\n").replace("\r", "\n")    # Windows / old Mac line endings
    notes = []
    if "Data:" in text and "Calib.-Factor D1" in text:
        raw = read_hzdr_txt(text)
        meta = hzdr_setup(raw["header"])
        E = meta["offset_keV"] + meta["keV_per_ch"] * raw["channel"]
        notes.append(f"HZDR raw spectrum: detector D1, energy = {meta['offset_keV']:g} keV + "
                     f"{meta['keV_per_ch']:g} keV x channel (from the file header)")
        return {"E_keV": E, "counts": raw["counts"], "kind": "hzdr", "meta": meta, "notes": notes,
                "header": raw["header"]}
    lines = {line.strip() for line in text.split("\n")}
    if text.lstrip().startswith("SIMNRA") or ({"Setup", "Target", "Simulated"} <= lines):
        d = read_simnra_nra(text)
        ch, y = d["exp"]
        if ch.size == 0:
            raise ValueError("this SIMNRA file contains no experimental spectrum")
        E = d["offset_keV"] + d["keV_per_ch"] * ch + d["quad"] * ch ** 2
        meta = {"E0_keV": d["E0"], "theta_deg": d["theta"], "alpha_deg": d["alpha"], "fwhm_keV": d["fwhm_keV"],
                "keV_per_ch": d["keV_per_ch"], "offset_keV": d["offset_keV"], "psr": d["psr"]}
        notes.append("SIMNRA project: experimental spectrum with the calibration stored in the file")
        return {"E_keV": E, "counts": y, "kind": "simnra", "meta": meta, "notes": notes, "simnra": d}
    if text.lstrip().startswith("<"):
        raise ValueError("this looks like an XML file (e.g. SIMNRA 6/7 .xnra or IDF), which is not supported; "
                         "save the spectrum as two columns (energy_keV, counts) or as a SIMNRA 5.x .nra file")
    x, y = _two_columns(text)
    first_lines = "\n".join(text.splitlines()[:40]).lower()
    is_int = np.allclose(x, np.round(x)) and np.all(np.diff(x) == 1)
    says_energy = "kev" in first_lines or "energy" in first_lines
    if is_int and not says_energy:
        if keV_per_ch is None:
            raise ValueError("the first column looks like channel numbers (consecutive integers), not energies. "
                             "Enter the energy calibration (keV per channel and offset) to use this file.")
        notes.append(f"channel numbers converted with {offset_keV:g} keV + {keV_per_ch:g} keV x channel")
        return {"E_keV": offset_keV + keV_per_ch * x, "counts": y, "kind": "channels", "meta": {}, "notes": notes}
    if np.any(np.diff(x) <= 0):
        raise ValueError("the first column is not increasing; expected energy_keV, counts")
    steps = np.diff(x)
    if steps.max() > 1.05 * steps.min() + 1e-9:
        raise ValueError("the energy column is not evenly spaced; resample it to a uniform energy grid")
    return {"E_keV": x, "counts": y, "kind": "energy", "meta": {}, "notes": ["two columns: energy (keV), counts"]}

