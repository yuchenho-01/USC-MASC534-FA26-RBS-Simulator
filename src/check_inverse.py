"""check_inverse.py -- quick self-checks of the inverse analysis (Member 2). Runs in about two minutes;
exits with code 1 if any check fails. The Streamlit page has its own scripted test: check_page.py.
Each line prints the computed value, the expected value and PASS/FAIL."""
import numpy as np
import rbs_inverse as I
import rbs_sim as R
import sys
if hasattr(sys.stdout, "reconfigure"):          # a console that cannot show χ or θ (e.g. Windows cp1252)
    sys.stdout.reconfigure(errors="replace")     # prints "?" instead of stopping the checks

st = I.Setup(E0_keV=2000.0, theta_deg=170.0, psr=I.psr_from_charge(10, 5), fwhm_keV=15.0)
results = []


def check(name, value, expected, tol):
    ok = abs(value - expected) <= tol
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {value:.6g} (expected {expected:.6g} +/- {tol:g})")


# 1. kinematics inverted: edge energy -> mass
for el in ("O", "Si", "Fe", "Ag", "Au"):
    check(f"mass from K*E0 ({el})", float(I.mass_from_K(I.K(el, st), 170.0)), I.mass(el), 1e-6)

# 2. width method reproduces the slab-by-slab energy loss of rbs_sim
Nt = R.ATOM_DENSITY["Au"] * 50e-7 / 1e15
r = R.simulate(2000, 170, [R.Layer({"Au": 1.0}, 50, R.ATOM_DENSITY["Au"]), R.Layer({"Si": 1.0}, 300, 4.99e22)])
w_sim = (r["E_out_boundaries_eV"]["Au"][0] - r["E_out_boundaries_eV"]["Au"][50]) / 1e3
check("signal width of 50 nm Au vs rbs_sim [keV]", I.width_of_film(Nt, {"Au": 1.0}, st), w_sim, 0.05)
check("width inversion round trip [1e15/cm2]", I.areal_density_from_width(w_sim, {"Au": 1.0}, st), Nt, 0.2)

# 3. area method on the ideal rbs_sim yield
stp = I.Setup(psr=r["ions"] * r["omega_sr"])
check("area inversion on ideal yield [1e15/cm2]", I.areal_density_from_area(r["by_element"]["Au"].sum(), "Au", {"Au": 1.0}, stp), Nt, 0.1)

# 4. full fit on a noisy spectrum (with detector response) recovers the truth within 3 sigma
E = np.arange(300.0, 2100.0, 2.0)
truth = [({"Au": 1.0}, 118.0), ({"Si": 1.0}, 12000.0)]
y = I.synthetic_spectrum(truth, st, E, seed=7)
f = I.fit_spectrum(E, y, [({"Au": 1.0}, 90.0), ({"Si": 1.0}, 12000.0)], st, ["Nt:0", "offset", "fwhm"], (900, 2050))
check("fit Nt of 20 nm Au [1e15/cm2]", f.value("Nt:0"), 118.0, 3 * f.error("Nt:0"))
check("fit detector FWHM [keV]", f.value("fwhm"), 15.0, 3 * f.error("fwhm"))
check("fit reduced chi-square", f.chi2_red, 1.0, 0.2)

# 5. composition: atomic ratio of a thin Au0.3Ag0.7 film from areas
y2 = I.synthetic_spectrum([({"Au": 0.3, "Ag": 0.7}, 146.75), ({"Si": 1.0}, 12000.0)], st, E, seed=8)
A_au, A_ag = y2[(E > 1760) & (E < 2050)].sum(), y2[(E > 1300) & (E <= 1760)].sum()
ratio, err = I.atomic_ratio_from_areas(A_au, A_ag, "Au", "Ag", st)
check("Au/Ag atomic ratio from areas", ratio, 0.3 / 0.7, 3 * err)

# 6. identification: a 10 nm Fe film is identified as Fe only
y3 = I.synthetic_spectrum([({"Fe": 1.0}, R.ATOM_DENSITY["Fe"] * 10e-7 / 1e15), ({"Si": 1.0}, 12000.0)], st, E, seed=9)
E_s, _ = I.surface_edge(E, y3, (1350, 2050), 15.0)
ident = I.identify_element(E_s, st, I.COMMON_FILM_ELEMENTS)
check("Fe edge energy [keV]", E_s, I.K("Fe", st) * 2000, 3.0)
results.append([m[0] for m in ident["matches"]] == ["Fe"])
print(f"{'PASS' if results[-1] else 'FAIL'}  candidates for the Fe edge: {[m[0] for m in ident['matches']]}")

# 7. regression: area ratio only where the signal bands are separated (30 nm yes, 100 nm Au0.3Ag0.7 no)
for t, separated in ((30, True), (100, False)):
    smp = [({"Au": 0.3, "Ag": 0.7}, 5.87e22 * t * 1e-7 / 1e15), ({"Si": 1.0}, 12000.0)]
    yt = I.synthetic_spectrum(smp, st, E, seed=10 + t)
    ft = I.fit_spectrum(E, yt, [({"Au": 0.5, "Ag": 0.5}, smp[0][1] * 0.8), smp[1]], st, ["Nt:0", "x:0:Au", "offset"],
                        (900, 2050))
    split, leak = I.signal_overlap(ft.sample, ft.setup, E, 0, "Au", "Ag")
    results.append((leak < 0.01) == separated)
    print(f"{'PASS' if results[-1] else 'FAIL'}  {t} nm Au0.3Ag0.7: worst per-element overlap {100 * leak:.2f} % -> "
          f"area ratio {'allowed' if leak < 0.01 else 'not used'} (expected {'allowed' if separated else 'not used'})")
    check(f"{t} nm Au0.3Ag0.7: fitted Au fraction", ft.value("x:0:Au"), 0.3, max(3 * ft.error("x:0:Au"), 0.003))
    if leak < 0.01:
        A_a, A_b = yt[(E >= split) & (E < 2050)].sum(), yt[(E > 1300) & (E < split)].sum()
        rr, er = I.atomic_ratio_from_areas(A_a, A_b, "Au", "Ag", st)
        check(f"{t} nm Au0.3Ag0.7: Au fraction from areas", rr / (1 + rr), 0.3, 3 * er / (1 + rr) ** 2 + 0.002)

# 8. one stopping model for fit and curve: inside oxygen_phase('gas') the model reproduces the fit's own curve
smp = [({"Ti": 1 / 3, "O": 2 / 3}, 350.0), ({"Si": 1.0}, 12000.0)]
y4 = I.synthetic_spectrum(smp, st, E, seed=11)
with I.oxygen_phase("gas"):
    fg = I.fit_spectrum(E, y4, smp, st, ["Nt:0", "x:0:O", "offset"], (500, 2050))
    curve = I.model_spectrum(fg.sample, fg.setup, fg.E_keV + fg.value("offset"))
check("gas-phase fit: model curve = fit curve (max relative difference)", float(np.max(np.abs(curve - fg.model) / np.maximum(fg.model, 1))), 0.0, 1e-6)
check("oxygen stopping restored to solid after the block", float(I.OXYGEN_PHASE == "solid"), 1.0, 0)

# 9. robustness: a poor start (areal density 1/6 of the truth) is rescued by the coarse start search
smp = [({"Au": 0.3, "Ag": 0.7}, 587.0), ({"Si": 1.0}, 12000.0)]
y5 = I.synthetic_spectrum(smp, st, E, seed=12)
start = I.best_start(E, y5, [({"Au": 0.5, "Ag": 0.5}, 100.0), smp[1]], st, ["Nt:0", "x:0:Au", "offset"], (900, 2050))
f5 = I.fit_spectrum(E, y5, start, st, ["Nt:0", "x:0:Au", "offset"], (900, 2050))
check("poor start, 100 nm Au0.3Ag0.7: Au fraction", f5.value("x:0:Au"), 0.3, 0.005)
check("poor start, 100 nm Au0.3Ag0.7: areal density", f5.value("Nt:0"), 587.0, 6.0)

# 10. convergence is not estimability: a window without signal 'converges' but determines nothing; for a 2e15 Au
#     film with the dose free and no substrate in the window only dose x areal density is fixed
def flag(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f" ({detail})" if detail else ""))


fe = I.fit_spectrum(E, y, [({"Au": 1.0}, 90.0), ({"Si": 1.0}, 12000.0)], st, ["Nt:0", "offset"], (2060, 2098))
flag("window above E0: optimiser 'converged' but the areal density is reported as not determined",
     fe.success and not I.usable(fe), I.estimability(fe)[0]["reason"])
flag("20 nm Au fit of check 4: all parameters determined", I.usable(f)
     and all(e["status"] == "ok" for e in I.estimability(f)))
y6 = I.synthetic_spectrum([({"Au": 1.0}, 2.0), ({"Si": 1.0}, 12000.0)], st, E, seed=3)
f6 = I.fit_spectrum(E, y6, [({"Au": 1.0}, 3.0), ({"Si": 1.0}, 12000.0)], st, ["Nt:0", "psr", "offset"], (1750, 2050))
s6 = {e["name"]: e for e in I.estimability(f6)}
flag("2e15 Au, dose free, no substrate in the window: only the product dose x Nt is determined",
     s6["Nt:0"]["status"] == "none" and s6["psr"]["status"] == "none", s6["Nt:0"]["reason"])
f7 = I.fit_spectrum(E, y6, [({"Au": 1.0}, 3.0), ({"Si": 1.0}, 12000.0)], st, ["Nt:0", "psr", "offset"], (900, 2050))
flag("2e15 Au, dose free, substrate in the window: determined", I.usable(f7))
check("2e15 Au with the substrate: areal density", f7.value("Nt:0"), 2.0, 3 * f7.error("Nt:0"))

# 11. area ratio: each element checked on its own. 100 nm Au0.02Ag0.98: under 1 % of all counts cross the split,
#     but Au loses about 3 % of its own counts, so the area ratio is refused
for x_au, t, allowed in ((0.02, 30, True), (0.02, 100, False), (0.3, 100, False)):
    smp = [({"Au": x_au, "Ag": 1 - x_au}, 5.87e22 * t * 1e-7 / 1e15), ({"Si": 1.0}, 12000.0)]
    ov = I.overlap_check(smp, st, E, 0, "Au", "Ag")
    flag(f"{t} nm Au{x_au}Ag{1 - x_au:g}: area ratio {'allowed' if allowed else 'refused'}", ov["ok"] == allowed,
         f"Au lost {100 * ov['loss_a']:.2f} %, others in the Au window {100 * ov['cont_a']:.2f} %")

# 12. Member 2's stopping choices stay inside Member 2's calls and inside one thread
import threading
o_table = R.STOPPING_TABLES.get("O")
with I.oxygen_phase("gas"):
    I.model_spectrum([({"Si": 1 / 3, "O": 2 / 3}, 500.0), ({"Si": 1.0}, 12000.0)], st, E)
with I.scaled_stopping(1.3):
    I.width_of_film(100.0, {"Au": 1.0}, st)
flag("rbs_sim's own oxygen table untouched by Member 2's fits", R.STOPPING_TABLES.get("O") is o_table)
eps_rbs = float(R.stopping_cross_section(1.5e6, "O")) / 1e-15
with I.oxygen_phase("gas"):
    eps_gas = float(I.eps_mix(1500.0, {"O": 1.0}))
eps_sol = float(I.eps_mix(1500.0, {"O": 1.0}))
flag("gas phase = rbs_sim's table; solid phase is lower", abs(eps_gas - eps_rbs) < 1e-9 * eps_rbs and eps_sol < eps_gas,
     f"rbs_sim {eps_rbs:.3f}, gas {eps_gas:.3f}, solid {eps_sol:.3f} eV/1e15")
ref_sum = float(I.model_spectrum(truth, st, E).sum())
seen, stop = [], threading.Event()


def scaled_worker():
    with I.scaled_stopping(1.3), I.oxygen_phase("gas"):
        while not stop.is_set():
            I.model_spectrum(truth, st, E)


th = threading.Thread(target=scaled_worker)
th.start()
for _ in range(15):
    seen.append(float(I.model_spectrum(truth, st, E).sum()))
stop.set()
th.join()
flag("another thread's scaled stopping does not leak into this thread", all(v == ref_sum for v in seen),
     f"{len(seen)} evaluations while the other thread used stopping x 1.3")

# 13. uploads: SIMNRA .nra files as bytes with Windows line endings and numeric sample names; XML refused
import io
import os
import spectrum_io as SIO
root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "real_hzdr")
if os.path.isdir(root):
    from validate_real_data import find_pairs
    n_ok = n_all = 0
    for raw_p, nra_p in find_pairs(root):
        n_all += 1
        d = SIO.load_spectrum(io.BytesIO(open(nra_p, "rb").read()))
        hz = SIO.read_hzdr_txt(raw_p)["counts"]
        n_ok += d["kind"] == "simnra" and np.array_equal(d["counts"][:hz.size], hz[:d["counts"].size])
    flag("bundled SIMNRA .nra uploads read, counts equal to the raw files", n_all > 0 and n_ok == n_all, f"{n_ok}/{n_all}")
try:
    SIO.load_spectrum(io.BytesIO(b"<?xml version='1.0'?><simnra></simnra>"))
    flag("XML upload refused with a message", False)
except ValueError as ex:
    flag("XML upload refused with a message", "XML" in str(ex))

n_fail = len(results) - sum(results)
print(f"\n{sum(results)}/{len(results)} checks passed; detector model: {I.DETECTOR_SOURCE}")
raise SystemExit(1 if n_fail else 0)
