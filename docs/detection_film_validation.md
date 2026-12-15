# Detection-limit film validation

The Calculation tab uses a pure solid film on a Si blank. The new tables supply electronic stopping for ⁴He. The spectrum is still a Rutherford-model prediction. These checks assess the simulated spectra and Poisson calculation and do not establish experimental detection limits.

## Sources and units

- Al, Ge, W, Mo, Sn and Pb use the [NIST ASTAR text export](https://physics.nist.gov/PhysRefData/Star/Text/ASTAR-t.html), retaining He kinetic energy in MeV and electronic mass stopping power in MeV·cm²/g.
- Cr, Ni, Ta, V, Zn, Zr, Nb, Pd and Ru use one solid-target ⁴He series each from the [IAEA Stopping Power Database, 2026-09](https://www-nds.iaea.org/stopping/). Files list the reference ID and DOI and use keV and eV per 10¹⁵ atoms/cm². For Zr, the source energy in MeV was multiplied by 1000 and mass stopping in MeV/(mg/cm²) was multiplied by 1.660539067 times the target atomic mass recorded by IAEA. The two Ta points at 2829 keV were averaged.
- Added bulk atomic densities use [PubChem reference densities](https://pubchem.ncbi.nlm.nih.gov/ptable/density/) and elemental atomic weights, with CIAAW-style representative masses for Zn, Ru and Pb. Equivalent thickness assumes the bulk solid density.
- The detector window and incoming energy must be within the coverage of the IAEA table, including the contribution of the Gaussian detector response below the first channel. The experimental tables are passed only to the detection calculation. The inverse analysis for Case A still uses its Ti–Fe interpolation for Cr.

## Baseline calculations

Settings are 2 MeV He⁺, 170° scattering, normal incidence, 0.10 µC, 5 msr, 15 keV FWHM, 2 keV bins, 2 flat counts per channel, α = β = 0.05 and a search cap of 10¹⁷ atoms/cm². For each evaluated film the initial window is centered near the theoretical surface edge and extends by 30 keV below it and 22.5 keV above it before rounding. The six existing targets had identical simulated baseline results before and after the change. The film peaks were close to their kinematic edges, and each finite crossing reached 95% power with a false-positive probability at or below 5%.

| Film | Window (keV) | Surface edge (keV) | Detection limit (atoms/cm²) |
| --- | ---: | ---: | ---: |
| Ge | 1576.7–1629.2 | 1606.66 | 6.41e+15 |
| W | 1804.4–1856.9 | 1834.38 | 1.19e+15 |
| Mo | 1664.6–1717.1 | 1694.62 | 3.71e+15 |
| Sn | 1719.4–1771.9 | 1749.36 | 2.62e+15 |
| Pb | 1822.3–1874.8 | 1852.35 | 9.72e+14 |
| Cr | 1442.5–1495 | 1472.50 | 1.15e+16 |
| Ni | 1495–1547.5 | 1525.03 | 8.4e+15 |
| Ta | 1801.8–1854.3 | 1831.85 | 1.24e+15 |
| V | 1433.2–1485.7 | 1463.16 | 1.25e+16 |
| Zn | 1538–1590.5 | 1568.03 | 7.36e+15 |
| Zr | 1650.1–1702.6 | 1680.11 | 4.09e+15 |
| Nb | 1655.4–1707.9 | 1685.43 | 3.9e+15 |
| Pd | 1692.5–1745 | 1722.49 | 3.09e+15 |
| Ru | 1678.9–1731.4 | 1708.91 | 3.38e+15 |

Cr’s existing Ti–Fe interpolation was compared with 30 points from IAEA Mts2026 over 550–2000 keV. The signed deviation from the measurements was −9.58% to +6.53%, with a 4.87% median absolute deviation. The Detection Limit page uses the measurements directly. In the fixed Cr window, both stopping models give approximately 1.1463 × 10¹⁶ atoms/cm².

C (graphite) gave no crossing with the tested surface-edge window at 0.10 or 1.0 µC. N and O require a specified film host for the intended thin-film interpretation. Si is already the blank substrate. The selected Mn and Co series stop below the nominal 2 MeV, Hf has one experimental point in the database, and Ir has a gap between its 314 keV and 2 MeV measurements. These candidates remain outside the dropdown.


## Why Al was excluded from the dropdown

At the baseline settings, the Al surface edge is 1105.03 keV. It lies close to the Si surface edge, so the 1075–1127.5 keV Al window includes substantial counts from the Si blank. With 0.10 µC, the simulated detection probability does not reach 95% within the search range up to 10¹⁷ atoms/cm². At 1.0 µC, the same window reaches 95% at 5.60 × 10¹⁶ atoms/cm². The dropdown excludes Al because the baseline setup produces no detection limit in the tested range. The NIST ASTAR table remains available for spectrum modeling.
