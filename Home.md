**MolecularDynamics.jl** is a Julia package for simulating particles with pair interactions in two and three dimensions.

- Canonical ($`NVT`$, Bussi–Donadio–Parrinello thermostat), microcanonical ($`NVE`$) and Brownian dynamics.
- Linear and exponential temperature ramps, for quenches and annealing.
- Lennard-Jones and pseudo hard-sphere potentials built in. You can also write your own as a plain Julia function, and switch any potential off smoothly before its cutoff.
- Energy minimization to the inherent structure with FIRE, conjugate gradient or steepest descent.
- Exact Hessians, normal modes and participation ratios at a minimum.
- Orthorhombic and triclinic boxes, Verlet neighbor lists, and parallel runs on Julia threads.

The [README](https://github.com/edwinb-ai/MolecularDynamics.jl#readme) has a complete example script. The pages below cover parts of the package in more depth.

## Pages

- [Interaction potential](Interaction-potential): the built-in potentials, and how to write your own.
- [Minimization](Minimization): relaxing a configuration to its local energy minimum.
- [Lennard-Jones results](Lennard%E2%80%90Jones-results): an $`NVT`$ benchmark along the isotherm $`T^* = 0.85`$, compared with NIST and LAMMPS.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/edwinb-ai/MolecularDynamics.jl")
```

Run scripts with several threads to use more cores, for example `julia -t 8 script.jl`.

The [CHANGELOG](https://github.com/edwinb-ai/MolecularDynamics.jl/blob/main/CHANGELOG.md) lists the changes in each version, with notes on upgrading.
