"""Demo: how E0, theta, thickness and composition change an RBS spectrum (Objective 1)."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rbs_sim import *

loaded = load_astar_folder()

def sample(t_nm, film={"Au": 1.0}, n_film=5.90e22):
    return [Layer(film, t_nm, n_film), Layer({"Si": 1.0}, 500, 4.99e22)]

fig, ax = plt.subplots(2, 2, figsize=(11, 8), sharey=False)

r = simulate(2000, 170, sample(50))
a = ax[0, 0]
a.plot(r["E_keV"], r["counts"], "k", lw=1.2, label="total")
a.plot(r["E_keV"], r["by_element"]["Au"], "C1", lw=0.9, label="Au")
a.plot(r["E_keV"], r["by_element"]["Si"], "C0", lw=0.9, label="Si")
for s, c in [("Au", "C1"), ("Si", "C0")]:
    a.axvline(float(kinematic_factor(M_HE, ELEMENTS[s][1], 170)) * 2000, color=c, ls=":", lw=0.8)
a.set_title("(a) 50 nm Au on Si, E0 = 2 MeV, theta = 170 deg"); a.legend()

a = ax[0, 1]
for t in (20, 50, 100):
    r = simulate(2000, 170, sample(t)); a.plot(r["E_keV"], r["counts"], label=f"Au {t} nm")
a.set_title("(b) film thickness: width and area grow"); a.legend()

a = ax[1, 0]
for E0 in (1500, 2000, 2500):
    r = simulate(E0, 170, sample(50)); a.plot(r["E_keV"], r["counts"], label=f"E0 = {E0} keV")
a.set_title("(c) beam energy: edges shift, yield ~ 1/E0^2"); a.legend()

a = ax[1, 1]
for th in (130, 150, 170):
    r = simulate(2000, th, sample(50)); a.plot(r["E_keV"], r["counts"], label=f"theta = {th} deg")
a.set_title("(d) scattering angle: K and cross section change"); a.legend()

for a in ax.ravel():
    a.set_xlabel("Detected energy (keV)"); a.set_ylabel("Counts / 1 keV channel"); a.set_xlim(500, 2600)
fig.suptitle("Ideal RBS spectra (stopping power: NIST ASTAR for " + ", ".join(loaded) + ")" if loaded else "Ideal RBS spectra (Bethe stopping placeholder; Au stopping not yet validated)", y=0.995)
fig.tight_layout(); fig.savefig("rbs_demo.png", dpi=150)
print("saved")
