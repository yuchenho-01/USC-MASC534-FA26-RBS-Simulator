"""
real_data.py -- analyse the HZDR RBS spectra (RODARE 1858) with the Member 2 inverse code and compare
with the values the HZDR authors obtained with SIMNRA.

Samples (standard vacuum RBS, 1.7 MeV 4He+, scattering angle 170 or 165 deg): electrodeposited Fe on
Au / Cr / SiO2 / Si(100); 43 of the 46 spectra have a thin iron-oxide cap.

What is taken from the authors' SIMNRA files: the layer sequence, and the oxide cap (composition
Fe0.4O0.6 and areal density 40e15 at/cm^2, which the authors used for every capped sample and which we
keep fixed; its Fe cannot be told apart from the Fe layer below it, so we compare *total* Fe).
What is fitted from the raw spectrum, starting from generic values: the areal densities of the Fe, Au,
Cr and SiO2 layers, the SiO2 composition, the dose (ions x sr, constrained by the Si substrate signal),
the energy calibration (offset and gain), the resolution and a flat background. Beam energy, angles and
the starting calibration come from the raw file header. SIMNRA's numbers are a reference analysis of
the same spectra, not an independent measurement of the true thickness.

Data: Nichterwitz et al., RODARE (2022), https://doi.org/10.14278/rodare.1858, CC BY 4.0.
"""
import numpy as np
import rbs_inverse as I
from spectrum_io import read_hzdr_txt, read_simnra_nra

WINDOW = (480.0, 1650.0)
START = {"Fe": 40.0, "Au": 80.0, "Cr": 20.0, "SiO2": 600.0, "x_O": 0.6, "psr": 2.0e11}


GENERIC_START = {"element": 50.0, "compound": 100.0}   # starting areal densities for layers not in START


def build_start_sample(ref_layers):
    """Same layer sequence as the reference file, generic starting values.
    HZDR stacks: Fe-O cap kept as in the file, SiO2 areal density and O fraction fitted, metal layers fitted
    from START values, Si substrate. Any other SIMNRA stack (e.g. an uploaded project): the last layer is
    the substrate, every other layer keeps the file's composition and gets its areal density fitted from a
    generic start (the coarse start search of the page makes the start uncritical).
    Returns (sample, free parameter names, {label: layer index})."""
    sample, free, idx = [], [], {}
    for k, (Nt, comp) in enumerate(ref_layers):
        i = len(sample)
        last = k == len(ref_layers) - 1
        tot = sum(comp.values()) or 1.0
        if set(comp) == {"Fe", "O"} and not last:   # thin oxide cap: kept as in the reference
            sample.append((dict(comp), Nt))
            idx["FeOx"] = i
        elif set(comp) == {"Si", "O"} and not last:
            sample.append(({"Si": 1 - START["x_O"], "O": START["x_O"]}, START["SiO2"]))
            free += [f"Nt:{i}", f"x:{i}:O"]
            idx["SiO2"] = i
        elif last:
            sample.append(({el: f / tot for el, f in comp.items()}, 8000.0))   # substrate, deep enough
            idx["Si" if set(comp) == {"Si"} else "substrate"] = i
        elif len(comp) == 1:
            (el,) = comp
            sample.append(({el: 1.0}, START.get(el, GENERIC_START["element"])))
            free.append(f"Nt:{i}")
            idx.setdefault(el, i)
        else:
            sample.append(({el: f / tot for el, f in comp.items()}, GENERIC_START["compound"]))
            free.append(f"Nt:{i}")
            idx.setdefault("".join(sorted(comp)), i)
    return sample, free + ["psr", "offset", "gain", "bkg", "fwhm"], idx


def area_check(fit, E, y, label_idx=None):
    """Area estimate of each element's total areal density with the fitted dose and calibration
    (see rbs_inverse.area_check). Kept for the scripts that call it from here."""
    return I.area_check(fit, E, y)


def fit_stack(E, counts, sample, setup, free, window=WINDOW, cap_factor=1.0):
    """Coarse energy alignment, then the Poisson fit of the layer stack. cap_factor scales the fixed
    oxide cap (sensitivity test). Returns the FitResult."""
    sample = [(c, Nt * cap_factor if set(c) == {"Fe", "O"} else Nt) for c, Nt in sample]
    off0 = I.align_energy(E, counts, sample, setup, window)
    return I.fit_spectrum(E, counts, sample, setup, free, window, offset=off0)


def analyse(txt_path, nra_path, fix_psr=False, cap_factor=1.0, fit_fwhm=True):
    """Fit one spectrum. Returns dict with our values/errors, the reference values and the fit.
    fit_fwhm=False keeps the resolution at the value in the file header (sensitivity study)."""
    raw = read_hzdr_txt(txt_path)
    ref = read_simnra_nra(nra_path)
    h = raw["header"]
    gain0, off0 = float(h["Calib.-Factor D1 (keV/ch)"]), float(h["Offset D1 (keV)"])   # header calibration
    E = off0 + gain0 * raw["channel"]
    hv = lambda prefix: float(next(v for k, v in h.items() if k.startswith(prefix)))
    setup = I.Setup(E0_keV=hv("Beam Energy"), theta_deg=hv("Delta-Position"), alpha_deg=hv("Theta-Position"),
                    psr=ref["psr"] if fix_psr else START["psr"], fwhm_keV=hv("Detector Resolution"))
    sample, free, idx = build_start_sample(ref["layers"])
    if fix_psr:
        free.remove("psr")
    if not fit_fwhm:
        free.remove("fwhm")
    fit = fit_stack(E, raw["counts"], sample, setup, free, WINDOW, cap_factor)
    out = {"sample": ref["sample"], "theta": setup.theta_deg, "fit": fit, "idx": idx, "ref_psr": ref["psr"],
           "E": E, "counts": raw["counts"], "success": fit.success, "n_counts": float(fit.counts.sum()),
           "warnings": I.fit_diagnostics(fit, max_chi2_red=30.0), "has_cap": "FeOx" in idx,
           "usable": I.usable(fit),
           "not_determined": [e["name"] for e in I.estimability(fit) if e["status"] != "ok"]}
    for label in ("Fe", "Au", "Cr", "SiO2"):
        if label in idx:
            i = idx[label]
            out[label] = (fit.value(f"Nt:{i}"), fit.error(f"Nt:{i}"))
            out["ref_" + label] = ref["layers"][i][0]
    # total Fe (metal layer + Fe in the oxide cap) and Au from the area check, and the references
    ar = area_check(fit, E, raw["counts"], idx)
    out["Au_area"] = ar.get("Au", np.nan)
    out["Fe_total_area"] = ar.get("Fe", np.nan)
    fe_tot = lambda layers: sum(Nt * c.get("Fe", 0.0) / sum(c.values()) for Nt, c in layers)
    out["Fe_total"] = sum(Nt * c.get("Fe", 0.0) / sum(c.values()) for c, Nt in fit.sample)
    out["ref_Fe_total"] = fe_tot(ref["layers"])
    out["fwhm_fit"] = fit.value("fwhm") if "fwhm" in fit.names else setup.fwhm_keV
    if "SiO2" in idx:
        i = idx["SiO2"]
        x, dx = fit.value(f"x:{i}:O"), fit.error(f"x:{i}:O")
        out["O_Si"] = (x / (1 - x), dx / (1 - x) ** 2)
        c = ref["layers"][i][1]
        out["ref_O_Si"] = c["O"] / c["Si"]
    return out
