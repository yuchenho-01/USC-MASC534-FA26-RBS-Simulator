import numpy as np
from rbs_sim import *

bethe = {s: {E: float(stopping_cross_section(E*1e6, s))/1e-15 for E in (1.0, 2.0)} for s in ["Si", "Au"]}
loaded = load_astar_folder()
print("Stopping power source:", ("NIST ASTAR table for " + ", ".join(loaded) + " (others: Bethe placeholder)") if loaded else "Bethe placeholder only (no data/*_ASTAR.txt found)")
for s in loaded:
    for E in (1.0, 2.0):
        t = float(stopping_cross_section(E*1e6, s))/1e-15
        if s in bethe:
            print("  %s @ %.0f MeV: Bethe %.1f vs ASTAR %.1f eV/(1e15 at/cm2)  (Bethe/ASTAR = %.2f)" % (s, E, bethe[s][E], t, bethe[s][E]/t))

th=170.
print("K (He, 170deg):", {s: round(float(kinematic_factor(M_HE, ELEMENTS[s][1], th)),4) for s in ["C","Si","Cu","Au"]})
print("K forward (0deg) Si:", float(kinematic_factor(M_HE,28.086,0.0)))

# Rutherford vs heavy-target limit: 1.296*(Z1Z2/E_MeV)^2 / sin^4(theta/2)  [mb/sr]
E=2.0e6
s_code=float(rutherford_cross_section(E,2,M_HE,79,196.967,th))
s_ref=1.296*(2*79/2.0)**2/np.sin(np.radians(th/2))**4*1e-27
print("sigma Au 2MeV 170deg code %.4e ref %.4e cm2/sr  ratio %.4f"%(s_code,s_ref,s_code/s_ref))

for s in ["Si","Au"]:
    e=float(stopping_cross_section(2e6,s))
    print("eps_%s(2 MeV) = %.1f eV/(1e15 at/cm2)"%(s,e/1e-15))

# Au 50 nm on Si
t=50.; Nt=5.90e22*t*1e-7
r=simulate(2000,th,[Layer({"Au":1.0},t,5.90e22),Layer({"Si":1.0},500,4.99e22)],Q_uC=10,solid_angle_msr=5)
Eo=r["E_out_boundaries_eV"]["Au"]; Eb=r["E_in_boundaries_eV"]
nfilm=int(round(t/1.0))
width_sim=(Eo[0]-Eo[nfilm])/1e3
KAu=float(kinematic_factor(M_HE,196.967,th))
S0=KAu*float(stopping_cross_section(2e6,"Au"))/r["cos_alpha"]+float(stopping_cross_section(KAu*2e6,"Au"))/r["cos_beta"]
width_ana=S0*Nt/1e3
print("Au edge %.1f keV (K*E0 = %.1f)"%(Eo[0]/1e3, KAu*2000))
print("Au width: sim %.2f keV, surface-approx analytic %.2f keV"%(width_sim,width_ana))
Y_sim=r["by_element"]["Au"].sum()
Y_ana=r["ions"]*r["omega_sr"]*s_code*Nt
print("Au counts: sim %.4e  analytic(const sigma) %.4e  ratio %.4f"%(Y_sim,Y_ana,Y_sim/Y_ana))
iSi=np.argmax(r["by_element"]["Si"]>0)
print("Si leading edge in spectrum: %.1f keV (bare-Si K*E0 = %.1f)"%(r["E_keV"][np.nonzero(r["by_element"]["Si"])[0][-1]], float(kinematic_factor(M_HE,28.086,th))*2000))
print("max counts/ch Au %.0f  Si %.0f"%(r["by_element"]["Au"].max(), r["by_element"]["Si"].max()))
# convergence dz
r2=simulate(2000,th,[Layer({"Au":1.0},t,5.90e22),Layer({"Si":1.0},500,4.99e22)],dz_nm=0.5)
print("dz 1 vs 0.5 nm total counts ratio %.5f"%(r["counts"].sum()/r2["counts"].sum()))
