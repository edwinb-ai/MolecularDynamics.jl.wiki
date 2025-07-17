The interaction potential represents how particles interact with each other. In `MolecularDynamics.jl` you can choose from predetermined interaction potentials or you can also implement your own.

## Pre-defined potentials

The pre-defined potentials are the following:

- Lennard-Jones, including truncated and shifted.
- Pseudo hard-sphere, which is a Mie cut-and-shifted version with exponents 50-49.

## User-defined potentials

User-defined potentials are the preferred choice, since the user can create their own implementation, and since the code will use the definition of the interaction potential itself, no performance is lost by creating interpolation tables, as is common in general purpose molecular dynamics codes like LAMMPS or HooMD-blue.

There are two main parts to implement, the `Potential` type and the `evaluate` function.

### The `Potential` type

In `Julia`, types can form hierarchies, which are useful for multiple dispatch, which is the paradigm of having functions with the same name but executing different code depending on the type of the arguments. In particular, `MolecularDynamics.jl` has an abstract type called `Potential` from which all computations of the energy and the force are obtained. To implement a new potential, the script must `import` the potential type, and the new type should be a sub-type of this abstract type.

As an example, we will implement a pseudo square-shoulder potential as follows.

```julia
import MolecularDynamics: Potential

struct PseudoSquareShoulder{F<:Function} <: MoleculaDynamics.Potential
    potf::F
end
```

In this snippet, we have defined a new type `PseudoSquareShoulder` that has a single field, `potf`, which will hold the implementation of the actual potential. And to understand what the potential should implement, we go on to the `evaluate` method.

### The `evaluate` method

Internally, `MolecularDynamics.jl` computes energies and forces by enforcing multiple dispatch on the `evaluate` method that has the following generic signature.

```julia
function evaluate(pot::Potential, r::Real, sigma1::Float64, sigma2::Float64; kwargs...)
    return error("evaluate not implemented for potential type: $(typeof(pot))")
end
```

The first argument is the argument `pot` of type `Potential`, so all sub-types of `Potential` must implement this interface. The next argument, `r`, is the distance between particles. As of this time, `MolecularDynamics.jl` can only handle pairwise interactions, and that is the reason the next two arguments represent the diameter of the two particles that will interact, `sigma1` and `sigma2`. These arguments must be passed in exactly this order, but if your system is monodisperse with only one type of particle, you can safely use just one of them, or include a safeguard making sure both diameters are the same.

However, one fundamental and very important thing is that the `evaluate` method must always return **two values**, and always in the **same order**. The **first** will be considered the evaluation of the interaction potential, which will be used for computing the **energy** of the system. The **second** will be considered the negative of the gradient of the potential, which will be used for computing the **forces** of the system.

As for the keyword arguments, the first two must **always** appear, which correspond to the diameter of each of the two particles that will interact, given that the interaction potential is only pairwise, so at each moment only two particles will interact with each other and the energy and force will be computed for them.

In our example, the `evaluate` method look as follows.

```julia
function MolecularDynamics.evaluate(
    pot::PseudoSquareShoulder, r::Float64; sigma1::Float64, sigma2::Float64
)
    # These are parameters specific for our interaction potential
    k = 10.0
    delta = 1.35
    return pot.potf(r, sigma1; k=k, delta=delta)
end
```

The `evaluate` method in our example return the field `potf` that we defined before, but no implementation is provided, so we do that next.

```julia
function pss_potential(r, sigma; k=0.0, delta=0.0)
    # This is the potential energy for the polydisperse potential
    term_1 = (sigma / r)^14
    term_2 = tanh(k * (r - delta))
    uij = term_1 + (0.5 - term_2 * 0.5)

    # This is the force evaluation, the virial is computed in the `MolecularDynamics.jl` code
    term1 = -14.0 * (sigma / r)^15
    term2 = -k * sech(k * (r - delta))^2
    fij = term1 + term2 * 0.5
    # The force has to be negative
    fij *= -1.0

    # Always return this pair of values, in this order
    return uij, fij
end

PseudoSquareShoulder() = PseudoSquareShoulder(pss_potential)
```

### Full example

Here is the full example.

```julia
import MolecularDynamics: Potential, evaluate

struct PseudoSquareShoulder{F<:Function} <: MoleculaDynamics.Potential
    potf::F
end

function pss_potential(r, sigma; k=0.0, delta=0.0)
    # This is the potential energy for the polydisperse potential
    term_1 = (sigma / r)^14
    term_2 = tanh(k * (r - delta))
    uij = term_1 + (0.5 - term_2 * 0.5)

    # This is the force evaluation, the virial is computed in the `MolecularDynamics.jl` code
    term1 = -14.0 * (sigma / r)^15
    term2 = -k * sech(k * (r - delta))^2
    fij = term1 + term2 * 0.5
    # The force has to be negative
    fij *= -1.0

    # Always return this pair of values, in this order
    return uij, fij
end

PseudoSquareShoulder() = PseudoSquareShoulder(pss_potential)

function MolecularDynamics.evaluate(
    pot::PseudoSquareShoulder, r::Float64; sigma1::Float64, sigma2::Float64
)
    # These are parameters specific for our interaction potential
    k = 10.0
    delta = 1.35
    return pot.potf(r, sigma1; k=k, delta=delta)
end
```

When `MolecularDynamics.jl` uses this interaction potential, everything will work as expected since we are overloading the `evaluate` method.

### A word on automatic differentiation

Since the only thing we need is to implement `evaluate`, we can use automatic differentiation to obtain the gradient of the interaction potential, as long as we wrap everything inside a function, and return the two values as specified. Here is the example of it.

```julia
using ForwardDiff: derivative
import MolecularDynamics: Potential, evaluate

struct PseudoSS{F<:Function} <: MolecularDynamics.Potential
    potf::F
end

function pss_energy(r; sigma=1.0, k=0.0, delta=0.0)
    # This is the potential energy for the polydisperse potential
    term_1 = (sigma / r)^14
    term_2 = tanh(k * (r - delta))
    uij = term_1 + (0.5 - term_2 * 0.5)

    return uij
end

function pss_force(r; sigma=1.0, k=0.0, delta=0.0)
    force = derivative(x -> pss_energy(x; sigma=sigma, k=k, delta=delta), r)

    return -1.0 * force
end
  

function pss_potential(r; sigma=1.0, k=0.0, delta=0.0)
    energy = pss_energy(r; sigma=sigma, k=k, delta=delta)
    force = pss_force(r; sigma=sigma, k=k, delta=delta)

    return energy, force
end

PseudoSS() = PseudoSS(pss_potential)

function MolecularDynamics.evaluate(
    pot::PseudoSS, r::Float64; sigma1::Float64, sigma2::Float64
)
    # These are parameters specific for our interaction potential
    k = 10.0
    delta = 1.35
    return pot.potf(r; sigma=sigma1, k=k, delta=delta)
end
```