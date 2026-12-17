# H3+ Spectrum Generator

Model H3+ emission spectra in the browser for any temperature, column density and spectral resolving power.

**Live:** https://odonoghuespace.github.io/h3p-spectrum-generator/

## What it does

- Optically thin H3+ emission in local thermodynamic equilibrium (LTE), in W m⁻² sr⁻¹ µm⁻¹.
- Temperature (100–4990 K), column density (m⁻²) and resolving power R, each with a slider and a number box.
- Two line lists:
  - **h3ppy** (default): the Neale, Miller & Tennyson (1996) subset shipped with h3ppy, 1.28–6.7 µm. Partition function from Miller et al. (2013). Matches h3ppy to rounding error.
  - **MiZATeP**: the ExoMol MiZATeP list (Mizus et al. 2017; Bowesman et al. 2023), 0.5–10 µm, with the ExoMol partition function and cooling function. The 100,000 strongest lines are kept individually; every other transition is summed, per temperature, into a smooth background binned at R = 2000, so no emission is dropped. The 0.5–10 µm total matches the ExoMol cooling function to about 1%.
- Optional blackbody at the same temperature, at true scale or scaled to the H3+ peak.

Note on the two lists: h3ppy's upper-state energies are measured from the lowest allowed level, 64.12 cm⁻¹ above J = 0, while its partition function (Miller et al. 2013) and MiZATeP use J = 0. So for the same line, h3ppy mode is brighter than MiZATeP mode by about e^(92.25/T): 20% at 500 K, 10% at 1000 K. Line ratios, and so fitted temperatures, are unaffected.
- Pin up to three curves for comparison; linear or log axis; CSV and PNG export.

Line width follows h3ppy: σ = λ̄ / (R√(2π)), where λ̄ is the centre of the wavelength window.

## Credits

- Model: a JavaScript port of [h3ppy](https://github.com/henrikmelin/h3ppy) by Henrik Melin.
- Line list: Neale, L., Miller, S. & Tennyson, J. (1996), ApJ 464, 516, [doi:10.1086/177341](https://doi.org/10.1086/177341).
- Partition function and total emission: Miller, S., Stallard, T., Tennyson, J. & Melin, H. (2013), J. Phys. Chem. A 117, 9770, [doi:10.1021/jp312468b](https://doi.org/10.1021/jp312468b).
- Extended line list: Mizus, I. I. et al. (2017), MNRAS 468, 1717, [doi:10.1093/mnras/stx502](https://doi.org/10.1093/mnras/stx502); Bowesman, C. A. et al. (2023), MNRAS 519, 6333, [doi:10.1093/mnras/stad050](https://doi.org/10.1093/mnras/stad050); distributed by [ExoMol](https://www.exomol.com).

`tools/` holds the scripts that built `h3p-lines-mizatep.js` from the ExoMol files.

## Licence

GPL-3.0, following h3ppy (see `LICENSE`).
