# NVT Molecular dynamics

Molecular dynamics results at liquid-like densities along an isotherm of reduced temperature 0.85. Mean values and standard deviations of temperature, energy, pressure, and diffusion coefficient are reported.

This is similar to the results reported in the [NIST website](https://mmlapps.nist.gov/srs/LJ_PURE/md.htm), but using the NVT ensemble.

## Thermostat
The thermostat used was the Bussi-Donadio-Parrinello ([paper](https://doi.org/10.1063/1.2408420)) thermostat, which is a global stochastic velocity rescaling thermostat. The coupling parameter was set to $`100 \tau^{*}`$, with $`\tau^{*} = \sqrt{(m \sigma^{2} / \epsilon)}`$ the time unit.

## Results
| T        | rho   | U         | P         | D         |
|----------|-------|-----------|-----------|-----------|
| 0.850(1) | 0.776 | -5.511(1) | 0.0018(7) | 0.061(3)  |
| 0.849(1) | 0.78  | -5.538(1) | 0.0413(8) | 0.060(2)  |
| 0.850(1) | 0.82  | -5.794(2) | 0.5489(9) | 0.4746(9) |
| 0.849(1) | 0.84  | -5.914(2) | 0.8798(9) | 0.0362(9) |
