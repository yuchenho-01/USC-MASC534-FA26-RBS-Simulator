# Real RBS spectra used for validation (HZDR, RODARE record 1858)

These 46 standard (vacuum) RBS measurements are a subset of the dataset

> M. Nichterwitz, K. Duschek, J. Zehner, S. Oswald, R. Heller, K. Leistner, *Stabilization of nanoscale
> iron films by self-terminated electrodeposition in sulfate electrolyte* (dataset), Rossendorf Data
> Repository (RODARE), 2022. https://doi.org/10.14278/rodare.1858

redistributed unchanged under its **Creative Commons Attribution 4.0 International (CC BY 4.0)**
licence. The related article is Electrochimica Acta (2022), https://doi.org/10.1016/j.electacta.2022.140170.

* `*.txt` (or files without extension, `KL_83_*`): raw spectra. Header with beam energy, detector angle,
  calibration and resolution; then 8 columns (channel, counts) for detectors D1–D4. D1 is the RBS detector.
* `*_RBS.nra`: the authors' SIMNRA 5.x project for that spectrum (setup, fitted target, simulation).

Samples: electrodeposited Fe (some with a thin iron-oxide cap) on Au / Cr / SiO₂ / Si(100);
1.7 MeV ⁴He⁺, scattering angle 170° (folder `18_06_11`: 165°). Liquid-cell measurements of the
original dataset are not included.

Only the folders and files needed by `src/validate_real_data.py` were kept; the folder names are the
original ones (measurement dates, yy_mm_dd).
