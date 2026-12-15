"""check_page.py -- scripted run of the Member 2 Streamlit page (app/pages/2_Thickness_and_Composition.py)
with Streamlit's AppTest, no browser needed. Exits with code 1 if any check fails.

    python check_page.py          # synthetic and blind-test flows (~2 min)
    python check_page.py --full   # also a bundled measured spectrum with the SIMNRA comparison (~5 min more)

Checks: the page runs without exceptions; a fit shows results; changing an input hides them until the next
fit, and restoring it shows them again; a window without signal is reported as 'not determined' instead of
a number; a dose error built into a synthetic spectrum moves the result by that amount; the layer presets
stay the same after a fit (which changes the calibration used in tab 1)."""
import os
import re
import sys

import numpy as np
from streamlit.testing.v1 import AppTest

PAGE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "app", "pages", "2_Thickness_and_Composition.py")
results = []
if hasattr(sys.stdout, "reconfigure"):          # a console that cannot show χ or θ (e.g. Windows cp1252)
    sys.stdout.reconfigure(errors="replace")     # prints "?" instead of stopping the checks


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


def widget(collection, label):
    hits = [w for w in collection if w.label == label]
    if not hits:
        raise KeyError(f"no widget labelled {label!r}; have {[w.label for w in collection]}")
    return hits[0]


def fit(at):
    widget(at.button, "Fit the spectrum").click().run()
    return at


def no_exception(at, name):
    check(f"{name}: page runs without an exception", not at.exception,
          "; ".join(str(e.value)[:200] for e in at.exception))


def has_results(at):
    return any("Areal densities from the full-spectrum fit" in m.value for m in at.markdown)


def layer_table(at):
    for df in at.dataframe:
        v = df.value
        if "Nt (1e15 at/cm²)" in v.columns and "status" in v.columns:
            return v
    return None


def warnings(at):
    return " | ".join(w.value for w in at.warning)


def new_app():
    at = AppTest.from_file(PAGE, default_timeout=900)
    at.run()
    return at


# ---------------------------------------------------------------- tabs 5-6: physical model and the figures
at = new_app()
no_exception(at, "default page")
labels = [t.label for t in at.tabs]
check("tabs 5-6 present", labels[4:6] == ["⑤ Physical model", "⑥ Measured-data results"], str(labels))
if len(at.tabs) >= 6:
    kinds5 = [getattr(c, "type", "") for c in at.tabs[4].children.values()]
    kinds6 = [type(getattr(c, "proto", None)).__name__ for c in at.tabs[5].children.values()]
    check("tab 5: core formulas rendered as LaTeX (5 blocks)", kinds5.count("latex") == 5, str(kinds5))
    fig = os.path.join(os.path.dirname(PAGE), "..", "..", "docs", "figures", "fig_m2_real_data.png")
    check("tab 6: the 46-spectra figure shown and present in docs/figures",
          kinds6.count("ImageList") == 1 and os.path.isfile(fig), str(kinds6))

# ---------------------------------------------------------------- synthetic film, dose known
at = new_app()
widget(at.sidebar.radio, "Source").set_value("Make a synthetic spectrum").run()
widget(at.sidebar.slider, "Thickness (nm)").set_value(20.0).run()
no_exception(at, "synthetic source")
fit(at)
no_exception(at, "synthetic fit")
check("synthetic fit: results shown", has_results(at))
tab = layer_table(at)
truth = 5.90e22 * 20e-7 / 1e15                       # Au atomic density x 20 nm
if tab is not None:
    nt, err = float(tab.iloc[0]["Nt (1e15 at/cm²)"]), float(tab.iloc[0]["± counting"])
    check("synthetic 20 nm Au: areal density within 3 sigma of the truth", abs(nt - truth) < 3 * err + 0.01 * truth,
          f"{nt:.2f} ± {err:.2f} vs {truth:.2f}")
    check("synthetic fit: status 'determined'", str(tab.iloc[0]["status"]).startswith("determined"), str(tab.iloc[0]["status"]))
metric = {m.label: m.value for m in at.metric}
check("synthetic fit: all parameters determined", metric.get("parameters determined") == "all", str(metric))

# change a fit input -> results hidden; restore -> shown again (for a synthetic spectrum, changing the beam or the
# dose entry makes a new spectrum, which drops the old result; the blind-test flow below checks the angle)
widget(at.number_input, "Fit window from (keV)").set_value(1000.0).run()
no_exception(at, "changed window")
check("changed window: old results hidden", not has_results(at))
check("changed window: warning names the change", "fit window" in warnings(at), warnings(at)[:200])
widget(at.number_input, "Fit window from (keV)").set_value(900.0).run()
check("window restored: results shown again without refitting", has_results(at))
widget(at.radio, "Oxygen stopping").set_value("gas").run()
check("changed oxygen stopping: old results hidden", not has_results(at) and "oxygen stopping" in warnings(at))
widget(at.radio, "Oxygen stopping").set_value("solid").run()

# window with no signal: nothing can be determined
widget(at.number_input, "to (keV)").set_value(2098.0).run()
widget(at.number_input, "Fit window from (keV)").set_value(2060.0).run()
fit(at)
no_exception(at, "empty-window fit")
tab = layer_table(at)
_nt = tab.iloc[0]["Nt (1e15 at/cm²)"] if tab is not None else 0.0     # the page prints a missing value as '—'
check("empty window: areal density not shown",
      tab is not None and (_nt is None or _nt == "—" or (isinstance(_nt, float) and np.isnan(_nt))), str(_nt))
check("empty window: error message shown", any("cannot be determined" in e.value for e in at.error),
      " | ".join(e.value[:120] for e in at.error))
check("empty window: metric says 'not'", "not" in str({m.label: m.value for m in at.metric}.get("parameters determined")))

# dose error built into the spectrum: the result moves by the same factor
at = new_app()
widget(at.sidebar.radio, "Source").set_value("Make a synthetic spectrum").run()
widget(at.sidebar.slider, "Thickness (nm)").set_value(20.0).run()
widget(at.sidebar.slider, "Dose error built into the spectrum (%)").set_value(5.0).run()
widget(at.checkbox, "Propagate stopping/dose errors by refitting").uncheck().run()
fit(at)
tab = layer_table(at)
if tab is not None:
    nt = float(tab.iloc[0]["Nt (1e15 at/cm²)"])
    # the area wants +5 %; the signal width (stopping power) pulls back, so the fit moves by most of the 5 %
    check("dose +5 % built in, dose assumed: areal density 2-6 % high", 0.02 < nt / truth - 1 < 0.06,
          f"{100 * (nt / truth - 1):+.1f} %")

# ---------------------------------------------------------------- blind test: presets stay after a fit
at = new_app()
widget(at.sidebar.radio, "Source").set_value("Blind test spectrum (synthetic)").run()
before = list(widget(at.selectbox, "Starting layer stack").options)
widget(at.checkbox, "Propagate stopping/dose errors by refitting").uncheck().run()
fit(at)
no_exception(at, "blind test fit")
after = list(widget(at.selectbox, "Starting layer stack").options)
check("blind test: layer presets unchanged by the fit", before == after, f"{before} -> {after}")
check("blind test: results still shown after the page redraw", has_results(at))
widget(at.sidebar.number_input, "Scattering angle θ (deg)").set_value(165.0).run()
check("blind test, changed angle: old results hidden", not has_results(at))
check("blind test, changed angle: warning names the change", "measurement conditions" in warnings(at), warnings(at)[:200])
check("blind test, changed angle: tab 1 back on the file calibration",
      any("Beam energy or angles changed" in c.value for c in at.caption))
widget(at.sidebar.number_input, "Scattering angle θ (deg)").set_value(170.0).run()
check("blind test, angle restored: results shown again", has_results(at))

# ---------------------------------------------------------------- blind test D: the substrate edge in tab 1
# the Si substrate lies under the Au-Ag film: read as a surface edge it looks like Al (reviewer note 1)
at = new_app()
widget(at.sidebar.radio, "Source").set_value("Blind test spectrum (synthetic)").run()
widget(at.selectbox, "File").set_value("blind_D.csv").run()
no_exception(at, "blind_D source")
note = " ".join(i.value for i in at.info if "looks like the substrate" in i.value)
edge_notes = " ".join(str(n) for n in at.dataframe[0].value["note"])
check("blind_D, tab 1: substrate edge explained (reads as Al; Si needs the energy loss of the film above)",
      "looks like the substrate" in note and "(Si)" in note and "substrate under the layers above" in edge_notes, note[:160])
# Edit the film row explicitly. Automatic edge matching may suggest a different heavy element.
stack_editor_key = at.data_editor[0].key
at.session_state[stack_editor_key] = {
    "edited_rows": {0: {"composition": "Au0.5Ag0.5", "fit fraction of": "Au"}},
    "added_rows": [],
    "deleted_rows": [],
}
widget(at.checkbox, "Propagate stopping/dose errors by refitting").uncheck().run()
fit(at)
no_exception(at, "blind_D fit")
result = at.session_state["m2_result"] if "m2_result" in at.session_state else None
sample = result["res"]["sample"] if result else []
check("blind_D fit used an Au–Ag film on Si",
      len(sample) == 2 and set(sample[0][0]) == {"Au", "Ag"} and sample[1][0] == {"Si": 1.0})
note = " ".join(i.value for i in at.info if "looks like the substrate" in i.value)
m_ = re.search(r"([+-]\d+\.\d) keV from the measured edge", note)
check("blind_D after the fit: the fitted film puts the Si substrate edge within 3 keV of the measured edge",
      m_ is not None and abs(float(m_.group(1))) < 3.0, note[-110:])

# ---------------------------------------------------------------- measured spectrum (slow)
if "--full" in sys.argv:
    at = new_app()
    no_exception(at, "measured source (default KL_83_1)")
    fit(at)
    no_exception(at, "measured fit")
    check("measured fit: results shown", has_results(at))
    metric = {m.label: m.value for m in at.metric}
    check("measured fit: optimiser converged and all parameters determined",
          metric.get("optimiser converged") == "yes" and metric.get("parameters determined") == "all", str(metric))
    frames = [df.value for df in at.dataframe]
    layer_cmp = [f for f in frames if "SIMNRA" in f.columns and "layer" in f.columns]
    totals = [f for f in frames if "SIMNRA" in f.columns and "element (all layers above the substrate)" in f.columns]
    check("measured fit: layer-by-layer SIMNRA comparison shown (same structure)", bool(layer_cmp))
    check("measured fit: element totals compared", bool(totals))
    # tab 1: the Si substrate edge has a lighter (O) edge below it, so it is not the lowest edge
    edges_tab = next(df.value for df in at.dataframe if "mass if at the surface (u)" in df.value.columns)
    sub = [i for i, n in enumerate(edges_tab["note"]) if str(n).startswith("substrate")]
    note = " ".join(i.value for i in at.info if "looks like the substrate" in i.value)
    m_ = re.search(r"([+-]\d+\.\d) keV from the measured edge", note)
    check("KL_83_1, tab 1: the Si substrate edge is found above a lighter edge and lands within 3 keV after the fit",
          len(sub) == 1 and sub[0] < len(edges_tab) - 1 and "Si substrate" in note
          and m_ is not None and abs(float(m_.group(1))) < 3.0, note[-110:])
    if totals:
        t = totals[0].set_index("element (all layers above the substrate)")
        d_au = float(t.loc["Au", "difference"].rstrip(" %"))
        check("KL_83_1: Au total within 2 % of SIMNRA", abs(d_au) < 2.0, f"{d_au:+.1f} %")
    # a stack that differs from the SIMNRA file: totals only
    widget(at.selectbox, "Starting layer stack").set_value("single film on Si: Au (pure)").run()
    check("different stack selected: old results hidden", not has_results(at))
    # tab 3 composition and the gas/solid refit on the original stack
    widget(at.selectbox, "Starting layer stack").set_value("from the SIMNRA file (layer order only)").run()
    check("SIMNRA stack restored: results shown again", has_results(at))
    hits = [b for b in at.button if b.label.startswith("Repeat the fit with gas-phase")]
    if hits:
        hits[0].click().run()
        no_exception(at, "gas-phase refit")
        frames = [df.value for df in at.dataframe]
        check("gas/solid comparison table shown", any("oxygen stopping" in f.columns for f in frames))

n_fail = len(results) - sum(results)
print(f"\n{sum(results)}/{len(results)} page checks passed")
raise SystemExit(1 if n_fail else 0)
