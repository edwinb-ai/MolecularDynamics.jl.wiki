NVT Molecular dynamics results at liquid-like densities along an isotherm of reduced temperature 0.85. Mean values and standard deviations of temperature, energy, pressure, and diffusion coefficient are reported.

This is similar to the results reported in the [NIST website](https://mmlapps.nist.gov/srs/LJ_PURE/md.htm), but using the NVT ensemble.

## Thermostat
The thermostat used was the Bussi-Donadio-Parrinello ([paper](https://doi.org/10.1063/1.2408420)) thermostat, which is a global stochastic velocity rescaling thermostat. The coupling parameter was set to $100 \tau^{*}$,  with  $\tau^{*} = \sqrt{(m \sigma^{2} / \epsilon)}$
