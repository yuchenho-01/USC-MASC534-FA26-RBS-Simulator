"""
check_artifacts.py -- self-checks of Member 2's artifact models (screening, roughness, intermixing) and of
their use in the fit. Exit code 1 if any check fails.   usage: python check_artifacts.py   (~2 min)
"""
import sys
from dataclasses import replace

import numpy as np

import rbs_inverse as I
import rbs_sim as R

results, skipped = [], []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"   [{detail}]" if detail else ""))


def skip(name, reason):
    skipped.append((name, reason))
    print(f"SKIP  {name}   [{reason}]")


st = I.Setup(E0_keV=1700.0, theta_deg=170.0, alpha_deg=0.0, psr=2.0e11, fwhm_keV=16.0)
E = np.arange(600.0, 1700.0, 1.5)

# ---------------------------------------------------------------- screening
Z, M, _ = R.ELEMENTS["Au"]
fl, fa = float(I.screening_factor(Z, M, 1700, 170, "lecuyer")), float(I.screening_factor(Z, M, 1700, 170, "andersen"))
check("screening: Au at 1.7 MeV is reduced by about 2 % (L'Ecuyer and Andersen agree near 180 deg)",
      0.975 < fl < 0.985 and abs(fl - fa) < 0.002, f"{fl:.4f} {fa:.4f}")
fs = float(I.screening_factor(*R.ELEMENTS["Si"][:2], 1700, 170, "andersen"))
check("screening: much smaller for Si (< 0.4 %)", 0.996 < fs < 1.0, f"{fs:.4f}")
SCREEN_CHECKS = ("screening: 'lecuyer' is the same formula as rbs_sim's own switch",
                 "screening: rbs_sim's own switch still works outside Member 2's block",
                 "screening: applying it in rbs_sim and in Member 2's block at once is refused")
if not hasattr(R, "screening_factor_lecuyer"):
    for _name in SCREEN_CHECKS:
        skip(_name, "this rbs_sim.py has no `screening` switch (added by Member 1 in Dec 2026; take rbs_sim.py from main)")
else:
    _smp = [({"Au": 1.0}, 30.0), ({"Si": 1.0}, 300.0)]
    _lay = I._to_layers(_smp, I._slab_counts(_smp))
    rv = float(R.screening_factor_lecuyer(1.7e6, R.Z_HE, R.M_HE, Z, M))
    check(SCREEN_CHECKS[0], abs(rv - fl) < 1e-12, f"{rv:.5f} {fl:.5f}")
    try:
        with I.screening("andersen"), I.m2_stopping():
            R.simulate(1700, 170, _lay, screening="lecuyer")
        double_refused = False
    except ValueError:
        double_refused = True
    alone = R.simulate(1700, 170, _lay, screening="lecuyer")["counts"].sum()
    check(SCREEN_CHECKS[1], alone > 0)
    check(SCREEN_CHECKS[2], double_refused)
bare = I.sigma("Au", 1700.0, st)
with I.screening("andersen"):
    scr = I.sigma("Au", 1700.0, st)
check("screening: applied to the cross section inside the block and removed after it",
      abs(scr / bare - fa) < 1e-9 and I.sigma("Au", 1700.0, st) == bare and R.rutherford_cross_section.__name__ ==
      "rutherford_cross_section", f"{scr / bare:.5f}")
s1 = [({"Au": 1.0}, 100.0), ({"Si": 1.0}, 6000.0)]
y0 = I.model_spectrum(s1, st, E)
with I.screening("andersen"):
    y1 = I.model_spectrum(s1, st, E)
m = E > 1450
check("screening: Au signal of a spectrum lowered by 2.0-2.2 %", 0.978 < y1[m].sum() / y0[m].sum() < 0.981,
      f"{y1[m].sum() / y0[m].sum():.4f}")

# ---------------------------------------------------------------- roughness
d, w = I.gamma_nodes(100.0, 0.3, 16)
check("roughness: Gamma nodes keep the mean areal density exactly", abs(np.sum(d * w) - 100.0) < 1e-9)
check("roughness: Gamma nodes have about the requested relative spread", 0.26 < np.std(d) / 100 < 0.31,
      f"{np.std(d) / 100:.3f}")
yr = I.model_spectrum(s1, replace(st, rough={0: 1e-6}), E)
check("roughness: sigma -> 0 gives the flat-layer spectrum", np.max(np.abs(yr - y0)) < 1e-6 * y0.max())
ratios, front = [], []
for rel in (0.3, 0.6, 1.0):
    y = I.model_spectrum(s1, replace(st, rough={0: rel}, rough_nodes=30), E)
    ratios.append(y[m].sum() / y0[m].sum())
    top = (E > 1575) & (E < 1590)
    front.append(y[top].mean() / y0[top].mean())
check("roughness: number of Au atoms kept (signal area within 1 %)", max(abs(np.array(ratios) - 1)) < 0.01,
      " ".join(f"{r:.4f}" for r in ratios))
check("roughness: high-energy edge unchanged at sigma/mean = 0.3, lowered at 1.0 (Mayer 2002: from ~0.6 on)",
      abs(front[0] - 1) < 0.005 and front[2] < 0.95, " ".join(f"{f:.3f}" for f in front))


def e_half_low(y):
    """energy where the low-energy edge of the Au signal falls to half of the plateau"""
    sel = (E > 1300) & (E < 1600)
    top = y[sel].max()
    i = np.nonzero(sel & (y > 0.5 * top))[0][0]
    return E[i - 1] + (0.5 * top - y[i - 1]) * (E[i] - E[i - 1]) / (y[i] - y[i - 1])


thick = [({"Au": 1.0}, 600.0), ({"Si": 1.0}, 6000.0)]          # resolved film (~100 nm)
eh = [e_half_low(I.model_spectrum(thick, replace(st, rough={0: rel}, rough_nodes=30), E)) for rel in (1e-6, 0.3, 0.5)]
width = I.width_of_film(600.0, {"Au": 1.0}, st)
check("roughness: half-height of the low-energy edge moves < 5 % of the film width up to sigma/mean = 0.5 "
      "(Mayer 2002: a robust thickness measure until ~0.6)",
      max(abs(np.array(eh) - eh[0])) < 0.05 * width, " ".join(f"{e:.1f}" for e in eh) + f" keV; width {width:.0f} keV")
try:
    I.model_spectrum(s1, replace(st, rough={1: 0.2}), E)
    check("roughness: the substrate is refused as the rough layer", False)
except ValueError:
    check("roughness: the substrate is refused as the rough layer", True)

# ---------------------------------------------------------------- intermixing
s3 = [({"Au": 1.0}, 100.0), ({"Cr": 1.0}, 30.0), ({"Si": 1.0}, 3000.0)]
ex, _ = I.intermix(s3, I._slab_counts(s3), {0: 8.0}, 8)
tot = lambda smp, el: sum(Nt * c.get(el, 0) / sum(c.values()) for c, Nt in smp)
check("intermixing: every element keeps its number of atoms",
      abs(tot(ex, "Au") - 100) < 1e-9 and abs(tot(ex, "Cr") - 30) < 1e-9 and abs(tot(ex, "Si") - 3000) < 1e-9)
fr = [c.get("Au", 0) for c, _ in ex[1:9]]
check("intermixing: Au fraction falls monotonically through the zone (erfc profile)",
      all(a > b for a, b in zip(fr, fr[1:])) and fr[0] > 0.95 and fr[-1] < 0.05, " ".join(f"{f:.2f}" for f in fr))
ex2, _ = I.intermix(s3, I._slab_counts(s3), {1: 100.0}, 8)
check("intermixing: zone limited to 95 % of a thin neighbour, atoms still kept",
      ex2[1][1] >= 0.05 * 30 - 1e-9 and abs(tot(ex2, "Cr") - 30) < 1e-9, f"Cr left pure {ex2[1][1]:.2f}")

# two intermixed interfaces sharing a thin layer: Au 60 / Cr 30 / Si 300 (1e15 at/cm2), s = 12 on both sides
# would need 2 x 2.5 x 12 = 60 of the 30 Cr; the joint limit of mix_cuts scales both zones to 95 % of the Cr
s5 = [({"Au": 1.0}, 60.0), ({"Cr": 1.0}, 30.0), ({"Si": 1.0}, 300.0)]
both, _ = I.intermix(s5, I._slab_counts(s5), {0: 12.0, 1: 12.0}, 8)
core = [Nt for c, Nt in both if c == {"Cr": 1.0}]
check("intermixing on both sides of a thin layer: its pure core keeps a non-negative areal density",
      len(core) == 1 and core[0] >= (1 - I.MIX_MAX_SHARE) * 30 - 1e-9, f"Cr core {core[0]:.2f}" if core else "no core")


def _simulator_inputs(sample, setup):
    """Areal densities per element in the layers that model_spectrum actually hands to rbs_sim.simulate."""
    seen, orig = [], R.simulate

    def spy(*a, **k):
        seen.append(a[2] if len(a) > 2 else k["layers"])
        return orig(*a, **k)
    R.simulate = spy
    try:
        I.model_spectrum(sample, setup, E)
    finally:
        R.simulate = orig
    tot_el = {}
    for L in seen[0]:
        for el, f in L.comp.items():
            tot_el[el] = tot_el.get(el, 0.0) + f * L.thickness_nm * 1e-7 * L.n_cm3 / 1e15
    return tot_el, len(seen)


got, n_calls = _simulator_inputs(s5, replace(st, mix={0: 12.0, 1: 12.0}))
check("intermixing on both sides: the simulator receives Cr 30, Au 60, Si 300 (no atoms created)",
      n_calls == 1 and all(abs(got[el] - v) < 1e-6 * v for el, v in (("Cr", 30.0), ("Au", 60.0), ("Si", 300.0))),
      " ".join(f"{el} {v:.4f}" for el, v in sorted(got.items())))
am = I.applied_mix(s5, {0: 12.0, 1: 12.0})
check("intermixing on both sides: applied widths are reported (input 12, applied 5.7 on each side)",
      all(abs(si - 12.0) < 1e-12 and abs(su - 0.95 * 30 / 2 / 2.5) < 1e-9 for si, su in am.values()),
      " ".join(f"mix:{i} {si:g}->{su:.3f}" for i, (si, su) in am.items()))
one, _ = I.intermix(s5, I._slab_counts(s5), {1: 4.0}, 8)
check("intermixing on one side: not affected by the joint limit (applied = input, core = 30 - 2.5 s)",
      I.applied_mix(s5, {1: 4.0}) == {1: (4.0, 4.0)} and abs([Nt for c, Nt in one if c == {"Cr": 1.0}][0] - 20.0) < 1e-9)
smax = [I.mix_s_max(s5, st, ["mix:0", "mix:1"], i) for i in (0, 1)]
check("fit bounds: two fitted widths on both sides of a layer cannot reach the joint limit together",
      I.MIX_ZONE * sum(smax) <= 0.8 * I.MIX_MAX_SHARE * 30 + 1e-9 and
      abs(I.mix_s_max(s5, st, ["mix:1"], 1) - 0.8 * 0.95 * 30 / 2.5) < 1e-12,
      f"s_max {smax[0]:.2f} + {smax[1]:.2f}; alone {I.mix_s_max(s5, st, ['mix:1'], 1):.2f}")

try:
    I.fit_spectrum(E, np.ones_like(E), s5, replace(st, mix={0: 12.0}), ["mix:1"], (700.0, 1650.0))
    no_room_msg = ""
except ValueError as e:
    no_room_msg = str(e)
check("fit bounds: a width with no room left stops with an explanation (fixed mix:0 = 12 uses up the Cr)",
      "'mix:1' cannot be fitted" in no_room_msg and "'mix:0'" in no_room_msg,
      f"mix:0 = 10 leaves s_max {I.mix_s_max(s5, replace(st, mix={0: 10.0}), ['mix:1'], 1):.2f}")
s20 = [({"Au": 1.0}, 60.0), ({"Cr": 1.0}, 20.0), ({"Si": 1.0}, 300.0)]
mw = I.mix_warnings(s20, replace(st, mix={0: 4.56, 1: 4.56}))
check("fit bounds come from the starting areal densities: if the fit lowers the Cr to 20, widths 4.56 -> 3.8, with a warning",
      all(abs(su - 3.8) < 1e-9 for _, su in I.applied_mix(s20, {0: 4.56, 1: 4.56}).values()) and len(mw) == 2,
      mw[0][:48] if mw else "no warning")

# ---------------------------------------------------------------- fits with the new parameters
truth = [({"Au": 1.0}, 100.0), ({"Si": 1.0}, 6000.0)]
y = I.synthetic_spectrum(truth, replace(st, rough={0: 0.3}), E, seed=1)
win = (900.0, 1650.0)
f_naive = I.fit_spectrum(E, y, truth, st, ["Nt:0", "psr", "fwhm"], win)
f_rough = I.fit_spectrum(E, y, truth, st, ["Nt:0", "psr", "fwhm", "rough:0"], win)
check("fit: roughness recovered (0.3) and areal density unbiased with the rough model",
      abs(f_rough.value("rough:0") - 0.3) < 0.02 and abs(f_rough.value("Nt:0") / 100 - 1) < 0.01,
      f"r={f_rough.value('rough:0'):.3f} Nt={f_rough.value('Nt:0'):.2f}")
check("fit: the flat model is biased and visibly worse on the rough spectrum",
      f_naive.value("Nt:0") > 103 and f_naive.chi2_red > 5 * f_rough.chi2_red,
      f"Nt={f_naive.value('Nt:0'):.1f} chi2r {f_naive.chi2_red:.1f} vs {f_rough.chi2_red:.2f}")
est = {e["name"]: e["status"] for e in I.estimability(f_rough)}
check("fit: roughness parameter reported as determined", est.get("rough:0") == "ok", str(est))
y = I.synthetic_spectrum(truth, replace(st, mix={0: 20.0}), E, seed=2)
f_mix = I.fit_spectrum(E, y, truth, st, ["Nt:0", "psr", "fwhm", "mix:0"], win)
check("fit: intermixing width recovered (20e15 at/cm2) within 15 %", abs(f_mix.value("mix:0") / 20 - 1) < 0.15,
      f"s={f_mix.value('mix:0'):.1f}")
y = I.synthetic_spectrum(truth, st, E, seed=3)
f0 = I.fit_spectrum(E, y, truth, st, ["Nt:0", "psr", "fwhm", "rough:0"], win)
est = {e["name"]: e["status"] for e in I.estimability(f0)}
check("fit: a flat film gives roughness near zero without a 'not determined' flag on Nt",
      f0.value("rough:0") < 0.1 and est["Nt:0"] == "ok", f"r={f0.value('rough:0'):.3f} {est}")

n_fail = len(results) - sum(results)
print(f"\n{sum(results)} passed, {n_fail} failed, {len(skipped)} skipped")
for reason in sorted({r for _, r in skipped}):
    print(f"skipped because {reason}")
sys.exit(1 if n_fail else 0)
