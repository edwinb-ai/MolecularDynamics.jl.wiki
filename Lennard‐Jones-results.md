# NVT Molecular dynamics

Molecular dynamics results at liquid-like densities along an isotherm of reduced temperature 0.85. Mean values and standard errors of temperature, energy, pressure, and diffusion coefficient are reported.

This is similar to the results reported in the [NIST website](https://mmlapps.nist.gov/srs/LJ_PURE/md.htm), but using the NVT ensemble. Results with an NVE production are also reported, for a one-to-one comparison with NIST.

I am reporting these results because when I was writing `MolecularDynamics.jl`, I was testing against the data from NIST but couldn't reproduce the results for the pressure. So I decided to run the same analysis using LAMMPS and my own code. As you can see, almost all results are in statistical agreement with those from NIST except for the pressure.

Both codes do agree, in pressure as well as in energy, with the NVT Monte Carlo results that NIST reports for the same model ([NIST website](https://mmlapps.nist.gov/srs/LJ_PURE/mc.htm), $N=500$) at five of these densities. At $`\rho^{*} = 0.900`$, for example, $`P^{*}`$ is 2.249(3) with `MolecularDynamics.jl`, 2.245(1) with LAMMPS and 2.231(27) from the NIST Monte Carlo, but 2.544(6) in the NIST molecular dynamics table. The discrepancy therefore seems to lie in the NIST molecular dynamics pressures, not in either code.

## Thermostat
The thermostat used was the Bussi-Donadio-Parrinello ([paper](https://doi.org/10.1063/1.2408420)) thermostat, which is a global stochastic velocity rescaling thermostat. The time constant of the thermostat was set to $`0.5 \tau^{*}`$ (100 time steps), with $`\tau^{*} = \sqrt{(m \sigma^{2} / \epsilon)}`$ the time unit.

It is important that this thermostat is used to report the self-diffusion coefficient of the system, since it is one of the only thermostats that can provide the correct estimation of this dynamical quantity. According to the [literature](https://doi.org/10.1021/ct400109a), this thermostat can estimate dynamical quantities like the self-diffusion coefficient and the viscosity correctly and within statistical uncertainty of the results obtained using the NVE ensemble. It is important to **never use** thermostats like **velocity rescaling**, **Andersen**, or even **Berendsen**. Check the aforementioned paper for more details on this.

### Why sample the canonical ensemble?
Following the [NIST website](https://mmlapps.nist.gov/srs/LJ_PURE/md.htm), the results should have been obtained using the NVE ensemble. However, equilibrating the systems at the correct temperature proved to be complicated, due to the systems constantly moving to a different minima. The largest simulation was of $1 \times 10^{9} \tau^{*}$, and still the systems would not stay in the correct temperature, they would drift to another temperature during sampling of the NVE ensemble.

According to statistical mechanics, since all ensembles are equivalent, the ensemble used to estimate the quantity should not matter. However, good control of the temperature without affecting the trajectories of the particles is of critical importance.

For this reason, the Bussi-Donadio-Parrinello thermostat was chosen, since it does not affect the estimation of dynamical quantities.

The NVE results below confirm this. With both codes, an NVE production started from the same equilibrated states gives values of $`D^{*}`$ within 0.0007 of the NVT production, less than twice the combined statistical uncertainty. The NVE temperatures scatter between 0.844 and 0.862, because each run keeps the total energy it starts with, which fluctuates with the potential energy at the start.

## Simulation details
The Lennard-Jones potential is truncated, without shifting, at a cutoff radius of $3 \sigma$, and standard long range corrections are applied to the reported values of energy and pressure.

Two sets of simulations are reported in the following, one using `MolecularDynamics.jl` (v0.10.0) and one using [LAMMPS](https://www.lammps.org/) (30 Mar 2026), both produced by the [script at the end of this page](#reproducing-the-tables).
For all simulations, the number of particles was fixed to $N=512$, starting from a simple cubic lattice, and the time step to $`0.005 \tau^{*}`$. Each run has an NVT equilibration of $`200 \tau^{*}`$ followed by a production of $`1000 \tau^{*}`$, either NVT or NVE. The NVE production starts from the end of the equilibration, with the velocities rescaled to $`T^{*} = 0.85`$.

Temperature, $`T^{*} = k_{B} T / \epsilon`$, energy per particle, $`U^{*} = U / \epsilon`$, and pressure, $`P^{*} = P \sigma^{3} / \epsilon`$, are averaged over the production, sampled every $`0.5 \tau^{*}`$. The self-diffusion coefficient $`D^{*}`$ is the slope of the mean-square displacement between $`10 \tau^{*}`$ and $`100 \tau^{*}`$, divided by 6. The mean-square displacement is averaged over all time origins of a trajectory saved every $`0.5 \tau^{*}`$, without the motion of the centre of mass. For the `MolecularDynamics.jl` NVT runs, fitting between $`5 \tau^{*}`$ and $`50 \tau^{*}`$, or between $`20 \tau^{*}`$ and $`100 \tau^{*}`$, changes $`D^{*}`$ by at most 0.0002.

Each row averages 10 independent simulations, which differ in the seed of the pseudo-random number generator, and the uncertainties are standard errors of the mean over them.

## `MolecularDynamics.jl`
### NVT
| $T^{*}$  | $\rho^{*}$   | $U^{*}$  | $P^{*}$ | $D^{*}$  |
|----------|-------|-----------|-----------|-----------|
| 0.8504(4) | 0.776 | -5.5113(5) | 0.004(3) | 0.0616(2) |
| 0.8504(4) | 0.780 | -5.5377(7) | 0.045(3) | 0.0605(3) |
| 0.8503(5) | 0.820 | -5.7935(5) | 0.553(3) | 0.0474(2) |
| 0.8502(5) | 0.840 | -5.9138(6) | 0.884(3) | 0.0416(2) |
| 0.8504(5) | 0.860 | -6.0282(5) | 1.272(3) | 0.0364(2) |
| 0.8503(4) | 0.900 | -6.2347(6) | 2.249(3) | 0.0269(2) |

### NVE
| $T^{*}$  | $\rho^{*}$   | $U^{*}$  | $P^{*}$ | $D^{*}$  |
|----------|-------|-----------|-----------|-----------|
| 0.853(2) | 0.776 | -5.510(2) | 0.01(1) | 0.0616(2) |
| 0.862(3) | 0.780 | -5.527(3) | 0.10(2) | 0.0612(3) |
| 0.851(4) | 0.820 | -5.793(4) | 0.55(2) | 0.0479(3) |
| 0.850(3) | 0.840 | -5.914(3) | 0.88(2) | 0.0418(3) |
| 0.851(2) | 0.860 | -6.028(3) | 1.27(2) | 0.0364(3) |
| 0.856(6) | 0.900 | -6.228(8) | 2.29(5) | 0.0271(5) |

## LAMMPS
### NVT
| $T^{*}$  | $\rho^{*}$   | $U^{*}$  | $P^{*}$ | $D^{*}$  |
|----------|-------|-----------|-----------|-----------|
| 0.8502(2) | 0.776 | -5.5117(3) | 0.001(1) | 0.0615(2) |
| 0.8500(2) | 0.780 | -5.5375(3) | 0.044(2) | 0.0604(3) |
| 0.8499(2) | 0.820 | -5.7935(4) | 0.550(2) | 0.0477(2) |
| 0.8501(3) | 0.840 | -5.9144(2) | 0.879(1) | 0.0419(2) |
| 0.8502(2) | 0.860 | -6.0288(3) | 1.268(2) | 0.0362(2) |
| 0.8501(2) | 0.900 | -6.2353(2) | 2.245(1) | 0.0265(1) |

### NVE
| $T^{*}$  | $\rho^{*}$   | $U^{*}$  | $P^{*}$ | $D^{*}$  |
|----------|-------|-----------|-----------|-----------|
| 0.844(6) | 0.776 | -5.517(5) | -0.03(3) | 0.0613(7) |
| 0.848(5) | 0.780 | -5.540(4) | 0.03(2) | 0.0600(5) |
| 0.850(4) | 0.820 | -5.793(4) | 0.55(2) | 0.0474(4) |
| 0.852(5) | 0.840 | -5.912(5) | 0.89(3) | 0.0419(3) |
| 0.847(5) | 0.860 | -6.032(5) | 1.25(3) | 0.0367(3) |
| 0.849(5) | 0.900 | -6.236(6) | 2.24(4) | 0.0268(3) |

## NIST
NVE results quoted from the [NIST website](https://mmlapps.nist.gov/srs/LJ_PURE/md.htm), to compare one-to-one with the NVE tables above. NIST used $N=500$, a time step of $`0.005 \tau^{*}`$, an equilibration longer than $`50 \tau^{*}`$ and a production of $`100 \tau^{*}`$. They estimate $`D^{*}`$ from 10 independent realizations of the mean-square displacement, with an uncertainty of order 1 or 2 in the last digit.

| $T^{*}$  | $\rho^{*}$   | $U^{*}$  | $P^{*}$ | $D^{*}$  |
|----------|-------|-----------|-----------|-----------|
| 0.851(1) | 0.776 | -5.517(1) | 0.030(6) | 0.061 |
| 0.853(1) | 0.780 | -5.533(1) | 0.072(5) | 0.063 |
| 0.852(1) | 0.820 | -5.803(1) | 0.573(5) | 0.048 |
| 0.851(1) | 0.840 | -5.909(1) | 0.910(6) | 0.042 |
| 0.849(1) | 0.860 | -6.027(1) | 1.282(5) | 0.035 |
| 0.851(1) | 0.900 | -6.234(1) | 2.544(6) | 0.027 |

## Reproducing the tables

The script below runs the 240 simulations of the four tables above, 8 at a time, and prints the tables. It takes about 40 minutes on 8 cores. Each run is single-threaded and seeded, so repeating the script on the same setup gives the same numbers. Another CPU, or another version of Julia or LAMMPS, can change the trajectories, but the results only within their uncertainties.

```julia
# Lennard-Jones liquid along the isotherm T* = 0.85: temperature, energy, pressure and
# self-diffusion coefficient with MolecularDynamics.jl and LAMMPS, printed as the tables
# of this page.
#
# Setup:  ] add https://github.com/edwinb-ai/MolecularDynamics.jl#v0.10.0 StaticArrays
#         LAMMPS as `lmp` on the PATH, with the EXTRA-FIX package for `fix temp/csvr`
# Run:    julia lj_isotherm.jl
using Distributed
# One single-threaded process per run, so that each run is reproducible from its seed
addprocs(8; exeflags=["--project=$(Base.active_project())", "--threads=1"])

@everywhere begin
    using MolecularDynamics, StaticArrays, Random, Statistics, Printf, Logging
    disable_logging(Logging.Info)

    const T_STAR = 0.85
    const DT = 0.005
    const TAU = 100DT               # time constant of the thermostat
    const EQUILIBRATION = 40_000    # steps, 200 τ
    const PRODUCTION = 200_000      # steps, 1000 τ
    const EVERY = 100               # steps between frames of the production trajectory
    const FIT = (10.0, 100.0)       # time window of the linear fit to the MSD

    """
    NVT equilibration of 512 particles melted from a simple cubic lattice, then an NVT or
    an NVE (`production = :nve`) production, written to `dir`.
    """
    function run_md(density, seed, production, dir)
        n = 8^3
        L = cbrt(n / density)
        a = L / 8
        lattice = [SVector(i, j, k) .* a .+ a / 2 for i in 0:7 for j in 0:7 for k in 0:7]
        params = Parameters(density, n, DT, LennardJones(; r_cut=3.0, tail_correction=true))
        thermostat = NVT(T_STAR, TAU)
        rng = Xoshiro(seed)
        state = initialize_state(
            params, dir; positions=lattice, unitcell=L, diameters=ones(n), cutoff=3.0, rng
        )
        T_initial = initial_temperature_for_velocities(T_STAR)
        state.velocities = initialize_velocities(T_initial, rng, n, 3)
        run_simulation!(state, params, thermostat, EQUILIBRATION, EQUILIBRATION, dir)
        if production == :nve    # start the NVE run at exactly T_STAR
            T = sum(v -> sum(abs2, v), state.velocities) / (3 * (n - 1))
            state.velocities .*= sqrt(T_STAR / T)
        end
        ensemble = production == :nve ? NVE() : thermostat
        names = (traj_name="production.lammpstrj", thermo_name="production.txt")
        run_simulation!(state, params, ensemble, PRODUCTION, EVERY, dir; names...)
        return nothing
    end

    "The same run with LAMMPS, which writes the same two files."
    function run_lammps(density, seed, production, dir)
        nve = production == :nve ? "unfix thermostat\nvelocity all scale $T_STAR" : ""
        input = """
            units lj
            atom_style atomic
            lattice sc $density
            region box block 0 8 0 8 0 8
            create_box 1 box
            create_atoms 1 box
            mass 1 1.0
            pair_style lj/cut 3.0
            pair_coeff 1 1 1.0 1.0
            pair_modify tail yes
            neighbor 0.3 bin
            neigh_modify every 1 delay 0 check yes
            timestep $DT
            velocity all create $T_STAR $seed dist gaussian mom yes
            fix integrate all nve
            fix thermostat all temp/csvr $T_STAR $T_STAR $TAU $seed
            run $EQUILIBRATION
            $nve
            variable U equal c_thermo_pe/atoms
            fix thermo all ave/time $EVERY 1 $EVERY v_U c_thermo_temp c_thermo_press &
                file production.txt
            dump trajectory all custom $EVERY production.lammpstrj id type xu yu zu
            dump_modify trajectory sort id
            run $PRODUCTION
            """
        write(joinpath(dir, "in.lammps"), input)
        run(Cmd(`lmp -in in.lammps -screen none`; dir))
        return nothing
    end

    "Means of T, U and P over the production of one run, and D from its MSD."
    function measure(engine, production, density, seed)
        return mktempdir() do dir
            engine(density, seed, production, dir)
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
        header = split(lines[9])[3:end]    # column names after "ITEM: ATOMS"
        columns = [findfirst(==(c), header) for c in ("xu", "yu", "zu")]
        xyz(line) = parse.(Float64, split(line)[columns])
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

# Ten independent runs per density and case, all at once
cases = [
    ("MolecularDynamics.jl, NVT", run_md, :nvt),
    ("MolecularDynamics.jl, NVE", run_md, :nve),
    ("LAMMPS, NVT", run_lammps, :nvt),
    ("LAMMPS, NVE", run_lammps, :nve),
]
densities = (0.776, 0.780, 0.820, 0.840, 0.860, 0.900)
jobs = [(e, p, ρ, seed) for seed in 1:10, ρ in densities, (_, e, p) in cases]
runs = pmap(job -> measure(job...), jobs)
for (c, (title, _, _)) in enumerate(cases)
    println("\n$title\n\n| T* | ρ* | U* | P* | D* |\n|---|---|---|---|---|")
    for (ρ, column) in zip(densities, eachcol(runs[:, :, c]))
        (T, U, P, D) = (paren(mean(x), sem(x)) for x in eachrow(stack(column)))
        @printf("| %s | %.3f | %s | %s | %s |\n", T, ρ, U, P, D)
    end
end
```
