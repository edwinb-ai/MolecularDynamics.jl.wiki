# NVT Molecular dynamics

Molecular dynamics results at liquid-like densities along an isotherm of reduced temperature 0.85. Mean values and standard deviations of temperature, energy, pressure, and diffusion coefficient are reported.

This is similar to the results reported in the [NIST website](https://mmlapps.nist.gov/srs/LJ_PURE/md.htm), but using the NVT ensemble.

I am reporting these results because when I was writing `MolecularDynamics.jl`, I was testing against the data from NIST but couldn't reproduce the results for the pressure. So I decided to run the same analysis using LAMMPS and my own code. As you can see, almost all results are in statistical agreement with those from NIST except for the pressure.

## Thermostat
The thermostat used was the Bussi-Donadio-Parrinello ([paper](https://doi.org/10.1063/1.2408420)) thermostat, which is a global stochastic velocity rescaling thermostat. The coupling parameter was set to $`100 \tau^{*}`$, with $`\tau^{*} = \sqrt{(m \sigma^{2} / \epsilon)}`$ the time unit.

It is important that this thermostat is used to report the self-diffusion coefficient of the system, since it is one of the only thermostats that can provide the correct estimation of this dynamical quantity. According to the [literature](https://doi.org/10.1021/ct400109a), this thermostat can estimate dynamical quantities like the self-diffusion coefficient and the viscosity correctly and within statistical uncertainty of the results obtained using the NVE ensemble. It is important to **never use** thermostats like **velocity rescaling**, **Andersen**, or even **Berendsen**. Check the aforementioned paper for more details on this.

### Why sample the canonical ensemble?
Following the [NIST website](https://mmlapps.nist.gov/srs/LJ_PURE/md.htm), the results should have been obtained using the NVE ensemble. However, equilibrating the systems at the correct temperature proved to be complicated, due to the systems constantly moving to a different minima. The largest simulation was of $1 \times 10^{9} \tau^{*}$, and still the systems would not stay in the correct temperature, they would drift to another temperature during sampling of the NVE ensemble.

According to statistical mechanics, since all ensembles are equivalent, the ensemble used to estimate the quantity should not matter. However, good control of the temperature without affecting the trajectories of the particles is of critical importance.

For this reason, the Bussi-Donadio-Parrinello thermostat was chosen, since it does not affect the estimation of dynamical quantities.

## Simulation details
The Lennard-Jones potential is used with a cutoff radius of $3 \sigma$ and standard long range corrections are applied to the reported values of energy and pressure.

Two sets of simulations are reported in the following, one using `MolecularDynamics.jl` and one using [LAMMPS](https://www.lammps.org/).
For all simulations, the number of particles was fixed to $N=512$. The equilibration phase was $`1 \times 10^{6} \tau^{*}`$, and the sampling/production phase was $`1 \times 10^{7} \tau^{*}`$.

To obtain the thermodynamic results such as temperature, $`T^{*} = k_{B} T / \epsilon`$, energy, $`U^{*} = U / \epsilon`$, pressure, $`P^{*} = P \sigma^{3} / \epsilon`$, average values were sampled every $`1 \times 10^{3} \tau^{*}`$. To obtain the errors reported, the automated block averaging procedure of Jonsson was used ([paper](https://doi.org/10.1103/PhysRevE.98.043304) and [code](https://github.com/computative/block/tree/master/python)). This procedure is similar to standard block averaging, but it automatically chooses the size of the blocks using rigorous statistical arguments.

To obtain the self-diffusion coefficient average values were sampled every $`1 \times 10^{3} \tau^{*}`$, which then were averaged. This was done for a total number of 10 independent simulations, which change in the pseudo-random number generator seed. These averages are then averaged and the error is estimated as the standard deviation of the mean. Essentially, we are estimating a probability distribution of the mean for the self-diffusion coefficient. This practice is to ensure noise reduction in the estimation of the self-diffusion coefficient. Other estimations based on bootstrapping will also be reported.

## `MolecularDynamics.jl`
| $T^{*}$  | $\rho^{*}$   | $U^{*}$  | $P^{*}$ | $D^{*}$  |
|----------|-------|-----------|-----------|-----------|
| 0.850(2) | 0.776 | -5.511(2) | 0.0027(4) |   |
| 0.849(2) | 0.780 | -5.538(2) | 0.0416(2) |   |
| 0.850(2) | 0.820 | -5.794(2) | 0.5506(8) |  |
| 0.849(2) | 0.840 | -5.915(3) | 0.8804(3) |  |
| 0.849(2) | 0.860 | -6.029(3) | 1.2718(8)   |  |
| 0.850(2) | 0.900 | -6.235(3) | 2.2465(6)   |  |

## LAMMPS
| $T^{*}$  | $\rho^{*}$   | $U^{*}$  | $P^{*}$ | $D^{*}$  |
|----------|-------|-----------|-----------|-----------|
| 0.850(1) | 0.776 | -5.511(1) | 0.0018(7) | 0.061(3)  |
| 0.849(1) | 0.780 | -5.538(1) | 0.0413(8) | 0.060(2)  |
| 0.850(1) | 0.820 | -5.794(2) | 0.5489(9) | 0.4746(9) |
| 0.849(1) | 0.840 | -5.914(2) | 0.8798(9) | 0.0362(9) |
| 0.849(1) | 0.860 | -6.029(2) | 1.267(1)   | 0.0362(9) |
| 0.850(1) | 0.900 | -6.235(2) | 2.245(1)   | 0.0271(9) |