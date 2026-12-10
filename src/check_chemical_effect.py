"""
check_chemical_effect.py -- compare the ASTAR-based gas/solid oxygen difference with Bauer et al. (1998)   (Yuchen / Member 1)

Bauer et al., Nucl. Instrum. Methods B 136-138, 103 (1998), define the chemical effect of an oxide as
    Delta_eps = eps_mix - eps_comp,   eps_mix = eps_Si + 2 * eps_O(gas)   (SiO2 = 1 Si + 2 O),   eps_comp = eps_SiO2
and find for He in SiO2 a maximum relative effect of about 8-9 % near 370 keV that decreases towards higher energy
(experimental uncertainty about +-5 %).
Here the same quantity is computed from the ASTAR tables used in artifact_oxygen_phase.py, so the two can be compared.

Run from the folder that contains rbs_sim.py and artifact_oxygen_phase.py (needs data/O, Si, SiO2 _ASTAR.txt):
    python3 check_chemical_effect.py
"""
import os
import numpy as np
import rbs_sim as R
import artifact_oxygen_phase as A

R.load_astar_folder()
E_MeV = np.array([0.3, 0.4, 0.5, 0.7, 1.0, 1.5, 2.0, 2.5])
E = E_MeV * 1e6

Es, S = A.read_astar(os.path.join(A.HERE, "data", "SiO2_ASTAR.txt"))
eps_comp = np.exp(np.interp(np.log(E_MeV), np.log(Es), np.log(S * A.M_SIO2 / A.NA * 1e6)))   # eV cm^2 / formula unit
eps_si = R.stopping_cross_section(E, "Si")
eps_og = R.stopping_cross_section(E, "O")                # ASTAR oxygen (gas)
eps_mix = eps_si + 2 * eps_og
d_eps = eps_mix - eps_comp
eps_os = (eps_comp - eps_si) / 2                          # 'solid' oxygen

u = 1e-15
print("He in SiO2: chemical effect from ASTAR tables   (units: eV / 1e15 atoms/cm2 per formula unit)")
print("%8s %10s %10s %10s %12s %18s %22s" % ("E (MeV)", "eps_Si", "eps_O,gas", "eps_SiO2", "Delta_eps", "Delta/eps_SiO2 (%)", "(O gas - O solid)/O gas (%)"))
for i, e in enumerate(E_MeV):
    print("%8.1f %10.2f %10.2f %10.2f %12.2f %18.1f %22.1f" % (
        e, eps_si[i] / u, eps_og[i] / u, eps_comp[i] / u, d_eps[i] / u, 100 * d_eps[i] / eps_comp[i], 100 * (eps_og[i] - eps_os[i]) / eps_og[i]))
print("\nBauer et al. (1998): maximum about 8-9 % of eps_SiO2 near 0.37 MeV, smaller at higher energy, uncertainty about +-5 %.")
