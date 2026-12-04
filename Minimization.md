Energy minimization takes a configuration to a local minimum of its potential energy, where every force vanishes. Starting from a thermal configuration, that minimum is its *inherent structure*: the bottom of the basin of the energy landscape the configuration belongs to. Inherent structures are the starting point for inherent-structure energies, for the Hessian and the vibrational modes at the minimum, and for statistics of basins.

`MolecularDynamics.jl` has three minimizers, all called through `minimize!`:

| Method | `method=` | Moves by | Use it for |
|---|---|---|---|
| Fast inertial relaxation engine | `:FIRE` (default) | damped molecular dynamics with an adaptive time step | a quick relaxation, when the exact basin does not matter |
| Conjugate gradient (Polak–Ribière) | `:CG` | line searches along conjugate directions | inherent structures; the fastest of the three |
| Steepest descent | `:SD` | line searches along the force | checking which basin a configuration belongs to |

## Using `minimize!`

```julia
(energy, converged) = minimize!(state, params, pathname, dimension; method=:CG, tol=1e-10)
```

`minimize!` changes `state` in place. On return, `state.positions` holds the minimized configuration, with its energy and forces evaluated there. It also appends the configuration to `pathname/minimized.xyz`, in extended XYZ format; the keyword `save_config` chooses another file name. Because the file is appended to, minimizing several configurations into the same directory collects them as the frames of one file.

It returns the total potential energy of the minimized configuration, which is the sum over pairs without long-range corrections (`energy / params.n_particles` is the energy per particle), and whether the minimization converged.

**Convergence.** All three methods stop when the root mean square force per degree of freedom drops below `tol`,

```math
F_{\rm rms} = \sqrt{\frac{\sum_i |\mathbf{F}_i|^2}{d\,(N - 1)}} < \mathrm{tol},
```

with $d$ the dimension and $N$ the number of particles. The default, `tol=1e-6`, is enough for energies. The Hessian and the low-frequency vibrational modes need a tightly converged minimum, `tol=1e-10` or below. The rounding error of the forces sets a floor that no method can go below: about $`10^{-14}`$ for a 3D Lennard-Jones crystal, and $`4 \times 10^{-13}`$ for the 2D configuration of the example below.

**When it does not converge**, the minimizer logs a warning with the reason and returns `converged = false`, leaving `state` at the last configuration it reached. FIRE stops after `max_steps` steps. Conjugate gradient and steepest descent stop after `max_steps` search directions, or earlier if a line search along the force itself finds no acceptable step, which happens when `tol` is below the floor.

**Progress** is logged every 100 iterations with `@info`, giving $`F_{\rm rms}`$ and the energy per particle. To silence it, raise the log level around the call:

```julia
using Logging
with_logger(ConsoleLogger(stderr, Logging.Warn)) do
    minimize!(state, params, pathname, dimension; method=:CG)
end
```

`minimize!` passes all other keyword arguments on to the chosen method. The methods can also be called directly, as `MolecularDynamics.fire_minimize!(state, params; kwargs...)`, `MolecularDynamics.cg_minimize!` and `MolecularDynamics.sd_minimize!`. They return the same values but write no file.

## FIRE

The fast inertial relaxation engine ([Bitzek et al., Phys. Rev. Lett. 97, 170201 (2006)](https://doi.org/10.1103/PhysRevLett.97.170201)) runs molecular dynamics in which the velocities are steered towards the force. While the system moves downhill, that is while the power $`P = \mathbf{F} \cdot \mathbf{v}`$ is positive, the time step grows and the steering weakens, so the system accelerates. As soon as it moves uphill, the velocities are set to zero, the time step shrinks and the steering is reset.

| Keyword | Default | Meaning |
|---|---|---|
| `max_steps` | `10000` | maximum number of steps, one force evaluation each |
| `tol` | `1e-6` | convergence tolerance on $`F_{\rm rms}`$ |
| `dt_initial`, `dt_max` | `0.01`, `0.1` | initial time step, which is also the smallest, and largest time step |
| `alpha0` | `0.1` | initial weight of the force in the steering of the velocities |
| `f_inc`, `f_dec` | `1.2`, `0.2` | factors by which the time step grows and shrinks |
| `Nmin` | `5` | number of downhill steps before the time step may grow |

The time steps have to suit the potential. The defaults work for Lennard-Jones, but steeper potentials need smaller ones. On the core-softened potential of the example below, FIRE with the default time steps diverges, while `dt_initial=0.001, dt_max=0.01` converges.

Because FIRE moves with inertia, it can coast over a low energy barrier into a neighbouring basin; see [Which minimum?](#which-minimum).

## Conjugate gradient

Each iteration of the conjugate gradient method chooses a search direction $`\mathbf{d}`$ and moves the configuration along it, to a step that satisfies the strong Wolfe conditions: the energy has decreased enough, and the slope along $`\mathbf{d}`$ has dropped below a tenth of its initial magnitude. The next direction mixes the new force with the previous direction,

```math
\mathbf{d} = \mathbf{F} + \beta\, \mathbf{d}_{\rm prev}, \qquad \beta = \max\left(0,\ \frac{\mathbf{F} \cdot (\mathbf{F} - \mathbf{F}_{\rm prev})}{\mathbf{F}_{\rm prev} \cdot \mathbf{F}_{\rm prev}}\right),
```

which is the Polak–Ribière formula with $`\beta`$ kept non-negative. Whenever $`\mathbf{d}`$ does not point downhill, or a line search fails, the method restarts along the force.

The line search starts with a Newton step, from the curvature measured along the previous direction, and refines it with secant steps on the slope, with at most 20 trials. Close to the minimum, energy differences fall below the rounding error of the energy and cannot be resolved. There the line search decides on the slope alone, which is what lets the method converge to `tol=1e-10` and beyond. A search direction costs about 1.7 force evaluations on average.

| Keyword | Default | Meaning |
|---|---|---|
| `max_steps` | `10000` | maximum number of search directions |
| `tol` | `1e-6` | convergence tolerance on $`F_{\rm rms}`$ |
| `max_displacement` | `0.1` | largest distance any particle may move in one iteration |

No particle moves farther than `max_displacement` in one line search, so a step can only cross a barrier within that distance. A smaller value keeps the minimizer closer to its starting basin, at the cost of more iterations.

## Steepest descent

`method=:SD` uses the same line search, with every search direction along the force ($`\beta = 0`$), and takes the same keyword arguments. It converges more slowly than conjugate gradient, by a factor of about 3 to 30 in the benchmark below, at about 2 force evaluations per direction. With a small `max_displacement`, however, its steps follow the path of steepest descent, $`\dot{\mathbf{x}} = \mathbf{F}`$, closely. That path defines which basin a configuration belongs to, which makes steepest descent with short steps the reference to check the other methods against.

## Which minimum?

A thermal configuration sits on the slope of a basin of the energy landscape. The basin of attraction of a minimum is the set of configurations from which the path of steepest descent leads to it, and a minimizer that strays from that path can end in a neighbouring minimum.

- FIRE has inertia, so it can coast over a low barrier into the next basin.
- Conjugate gradient and steepest descent have none. Each step moves downhill along a line, and no particle moves farther than `max_displacement`, so only a barrier within that reach can be crossed.

On a thermal 2D configuration of the core-softened potential of the example below ($`N = 1024`$, $`\rho = 0.94`$, quenched to $`T = 0.16`$), minimized to `tol=1e-10`:

- steepest descent and conjugate gradient, each with `max_displacement` of 0.1, 0.01 and 0.002, all end in the same minimum, with positions that agree to about $`10^{-10}`$ up to a uniform translation;
- FIRE, with `dt_initial=0.001, dt_max=0.01`, ends in a different minimum, lower in energy by $`9 \times 10^{-4}`$ relative, with particles up to $`0.39 \sigma`$ away.

This is a single configuration, so it says nothing about how often it happens, but it shows that FIRE does not always find the inherent structure. For inherent structures, use `method=:CG`, and check a few configurations against `method=:SD` with a small `max_displacement`, as the example does. Two minimizations that end in the same minimum agree in energy to rounding error; different minima almost never do.

## Performance

Force evaluations and wall time to reach `tol=1e-10`, from the same starting configuration, on one thread of an AMD Ryzen AI 7 350 (best of five runs):

| Configuration | FIRE | CG | SD |
|---|---|---|---|
| 3D Lennard-Jones FCC crystal, $`N = 108`$, jittered | 270 / 3.3 ms | 52 / 0.7 ms | 138 / 1.7 ms |
| 2D Lennard-Jones triangular crystal, $`N = 80`$, jittered | 306 / 1.6 ms | 114 / 0.6 ms | 661 / 3.6 ms |
| 2D thermal core-softened configuration, $`N = 1024`$ | 2659 / 361 ms* | 603 / 84 ms | 16687 / 2308 ms |

\* With `dt_initial=0.001, dt_max=0.01`; the default time steps diverge.

Conjugate gradient needs 3 to 5 times fewer force evaluations than FIRE. Steepest descent takes 3 to 6 times as many as conjugate gradient on the crystals, but 28 times as many on the thermal configuration, whose energy landscape has both stiff and soft directions.

## Example

The script below prepares a thermal configuration of a core-softened potential in 2D, minimizes it with conjugate gradient, and checks the result against steepest descent with short steps from the same configuration. With `julia -t 8 example.jl` it takes about 10 seconds and prints something like

```
CG: U/N = 3.5563703321 (converged: true)
SD: U/N = 3.5563703321, relative difference 2.5e-16
```

The energies change from run to run, because the quench on several threads is not reproducible bit for bit; in both of our runs the two methods agreed to rounding error. From here, `hessian(state, params)` gives the Hessian at the minimum, as described in the [README](https://github.com/edwinb-ai/MolecularDynamics.jl#vibrational-modes).

```julia
# Inherent structure of a thermal 2D configuration of a core-softened potential: quench
# with molecular dynamics, minimize with conjugate gradient, and check the basin with
# steepest descent from the same configuration.
using MolecularDynamics
using Random
using Printf
import MolecularDynamics: Potential, evaluate

struct PseudoSS <: Potential end

function evaluate(::PseudoSS, r::Real, sigma1::Real, sigma2::Real)
    (k, delta) = (10.0, 1.35)
    uij = (sigma1 / r)^14 + 0.5 - 0.5 * tanh(k * (r - delta))
    fij = 14.0 * (sigma1 / r)^14 / r + 0.5 * k * sech(k * (r - delta))^2
    return uij, fij
end

function main()
    (n_particles, density, ktemp, dt, dimension) = (1024, 0.94, 0.16, 0.01, 2)
    # Smoothed, so that the energy and its first two derivatives are continuous at r_cut
    potential = Smoothed(PseudoSS(); r_on=1.8, r_cut=2.0)
    params = Parameters(density, n_particles, dt, potential)
    pathname = mkpath("pss_minimization")
    rng = Xoshiro(2024)

    # A thermal configuration: quench from T = 1 to 0.16, then equilibrate
    state = initialize_state(params, pathname; dimension, cutoff=2.0, random_init=true, rng)
    ramp = ExponentialRamp(1.0, ktemp, 20_000)
    T_initial = initial_temperature_for_velocities(ramp)
    state.velocities = initialize_velocities(T_initial, rng, n_particles, dimension)
    run_simulation!(state, params, NVT(ramp, 100dt), 40_000, 10_000, pathname)

    # Steepest descent with short steps, from the same configuration, is the reference
    reference = deepcopy(state)
    (E_cg, converged) = minimize!(state, params, pathname, dimension; method=:CG, tol=1e-10)
    (E_sd, _) = minimize!(
        reference,
        params,
        pathname,
        dimension;
        method=:SD,
        tol=1e-10,
        max_displacement=0.002,
        max_steps=100_000,
        save_config="minimized_sd.xyz",
    )
    difference = abs(E_cg - E_sd) / abs(E_sd)
    @printf("CG: U/N = %.10f (converged: %s)\n", E_cg / n_particles, converged)
    @printf("SD: U/N = %.10f, relative difference %.1e\n", E_sd / n_particles, difference)
    return nothing
end

main()
```
