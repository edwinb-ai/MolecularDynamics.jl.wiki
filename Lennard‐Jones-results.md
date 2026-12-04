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
These values come from the [script at the end of this page](#reproducing-the-moleculardynamicsjl-table), run with `MolecularDynamics.jl` v0.10.0. Unlike the runs described above, each row averages 10 independent runs. Each run has $`200 \tau^{*}`$ of equilibration and $`1000 \tau^{*}`$ of production, with a time step of $`0.005 \tau^{*}`$ and a thermostat time constant of $`0.5 \tau^{*}`$ (100 time steps). The uncertainties are standard errors of the mean over the 10 runs. $`D^{*}`$ is the slope of the mean-square displacement between $`10 \tau^{*}`$ and $`100 \tau^{*}`$, divided by 6. Fitting between $`5 \tau^{*}`$ and $`50 \tau^{*}`$, or between $`20 \tau^{*}`$ and $`100 \tau^{*}`$, changes it by at most 0.0002.

| $T^{*}$  | $\rho^{*}$   | $U^{*}$  | $P^{*}$ | $D^{*}$  |
|----------|-------|-----------|-----------|-----------|
| 0.8504(4) | 0.776 | -5.5113(5) | 0.004(3) | 0.0616(2) |
| 0.8504(4) | 0.780 | -5.5377(7) | 0.045(3) | 0.0605(3) |
| 0.8503(5) | 0.820 | -5.7935(5) | 0.553(3) | 0.0474(2) |
| 0.8502(5) | 0.840 | -5.9138(6) | 0.884(3) | 0.0416(2) |
| 0.8504(5) | 0.860 | -6.0282(5) | 1.272(3) | 0.0364(2) |
| 0.8503(4) | 0.900 | -6.2347(6) | 2.249(3) | 0.0269(2) |

## LAMMPS
| $T^{*}$  | $\rho^{*}$   | $U^{*}$  | $P^{*}$ | $D^{*}$  |
|----------|-------|-----------|-----------|-----------|
| 0.850(1) | 0.776 | -5.511(1) | 0.0018(7) | 0.061(3)  |
| 0.849(1) | 0.780 | -5.538(1) | 0.0413(8) | 0.060(2)  |
| 0.850(1) | 0.820 | -5.794(2) | 0.5489(9) | 0.4746(9) |
| 0.849(1) | 0.840 | -5.914(2) | 0.8798(9) | 0.0362(9) |
| 0.849(1) | 0.860 | -6.029(2) | 1.267(1)   | 0.0362(9) |
| 0.850(1) | 0.900 | -6.235(2) | 2.245(1)   | 0.0271(9) |

## Reproducing the `MolecularDynamics.jl` table

The script below runs the 60 simulations of the `MolecularDynamics.jl` table, 8 at a time, and prints its rows. It takes about 10 minutes on 8 cores. Each run is single-threaded and seeded, so repeating the script on the same setup gives the same numbers. Another CPU or Julia version can change the trajectories, but the results only within their uncertainties.

```julia
# Lennard-Jones liquid along the isotherm T* = 0.85: temperature, energy, pressure and
# self-diffusion coefficient with MolecularDynamics.jl, printed as the table of this page.
#
# Setup:  ] add https://github.com/edwinb-ai/MolecularDynamics.jl#v0.10.0 StaticArrays
# Run:    julia lj_isotherm.jl
using Distributed
# One single-threaded process per run, so that each run is reproducible from its seed
addprocs(8; exeflags=["--project=$(Base.active_project())", "--threads=1"])

@everywhere begin
    using MolecularDynamics, StaticArrays, Random, Statistics, Printf, Logging
    disable_logging(Logging.Info)

    const T_STAR = 0.85
    const DT = 0.005
    const EQUILIBRATION = 40_000    # steps, 200 τ
    const PRODUCTION = 200_000      # steps, 1000 τ
    const EVERY = 100               # steps between frames of the production trajectory
    const FIT = (10.0, 100.0)       # time window of the linear fit to the MSD

    "NVT run of 512 particles melted from a simple cubic lattice, written to `dir`."
    function run_md(density, seed, dir)
        n = 8^3
        L = cbrt(n / density)
        a = L / 8
        lattice = [SVector(i, j, k) .* a .+ a / 2 for i in 0:7 for j in 0:7 for k in 0:7]
        params = Parameters(density, n, DT, LennardJones(; r_cut=3.0, tail_correction=true))
        thermostat = NVT(T_STAR, 100DT)
        rng = Xoshiro(seed)
        state = initialize_state(
            params, dir; positions=lattice, unitcell=L, diameters=ones(n), cutoff=3.0, rng
        )
        T_initial = initial_temperature_for_velocities(T_STAR)
        state.velocities = initialize_velocities(T_initial, rng, n, 3)
        run_simulation!(state, params, thermostat, EQUILIBRATION, EQUILIBRATION, dir)
        names = (traj_name="production.lammpstrj", thermo_name="production.txt")
        run_simulation!(state, params, thermostat, PRODUCTION, EVERY, dir; names...)
        return nothing
    end

    "Means of T, U and P over the production of one run, and D from its MSD."
    function measure(density, seed)
        return mktempdir() do dir
            run_md(density, seed, dir)
            rows = filter(!startswith("#"), readlines(joinpath(dir, "production.txt")))
            (U, T, P) = (mean(parse(Float64, split(r)[k]) for r in rows) for k in 2:4)
            frames = read_unwrapped(joinpath(dir, "production.lammpstrj"))
            m = msd(frames, round(Int, FIT[2] / (EVERY * DT)))
            return (T, U, P, diffusion_coefficient(m, EVERY * DT))
        end
    end

    "Unwrapped coordinates (xu yu zu) of each frame of a LAMMPS dump, as N×3 matrices."
    function read_unwrapped(path)
        lines = readlines(path)
        n = parse(Int, lines[4])    # each frame is 9 header lines and n atom lines
        xyz(line) = parse.(Float64, split(line)[7:9])
        frame(s) = stack(xyz.(lines[(s + 9):(s + 8 + n)]); dims=1)
        return frame.(1:(n + 9):length(lines))
    end

    "Mean-square displacement after 0, 1, …, max_lag frames, over all time origins."
    function msd(frames, max_lag)
        X = [F .- mean(F; dims=1) for F in frames]    # without the centre of mass motion
        Δ²(k, lag) = sum(abs2, X[k + lag] - X[k]) / size(X[k], 1)
        return [mean(Δ²(k, lag) for k in 1:(length(X) - lag)) for lag in 0:max_lag]
    end

    "D from the slope of the MSD `m`, sampled every `Δt`, inside the time window `FIT`."
    function diffusion_coefficient(m, Δt)
        t = (0:(length(m) - 1)) .* Δt
        fit = findall(τ -> FIT[1] <= τ <= FIT[2], t)
        return cov(t[fit], m[fit]) / var(t[fit]) / 6
    end
end

"`x` with the uncertainty `dx` in units of its last digit, as in 0.0612(4)."
function paren(x, dx)
    d = max(0, -floor(Int, log10(dx)))
    u = round(Int, dx * 10.0^d)
    return u < 10 ? @sprintf("%.*f(%d)", d, x, u) : @sprintf("%.*f(1)", d - 1, x)
end

sem(x) = std(x) / sqrt(length(x))    # standard error of the mean

# Ten independent runs per density
densities = (0.776, 0.780, 0.820, 0.840, 0.860, 0.900)
runs = pmap(job -> measure(job...), [(ρ, seed) for seed in 1:10, ρ in densities])
println("| T* | ρ* | U* | P* | D* |\n|---|---|---|---|---|")
for (ρ, column) in zip(densities, eachcol(runs))
    (T, U, P, D) = (paren(mean(x), sem(x)) for x in eachrow(stack(column)))
    @printf("| %s | %.3f | %s | %s | %s |\n", T, ρ, U, P, D)
end
```
