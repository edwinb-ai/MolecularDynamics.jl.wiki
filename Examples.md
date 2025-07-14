# Basics

## Interaction potential

The interaction potential represents how particles interact with each other. In `MolecularDynamics.jl` you can choose from predetermined interaction potentials or you can also implement your own.

### Pre-defined potentials

The pre-defined potentials are the following:

- Lennard-Jones, including truncated and shifted.
- Pseudo hard-sphere, which is a Mie cut-and-shifted version with exponents 50-49.

### User-defined potentials

User-defined potentials are the preferred choice, since the user can create their own implementation, and since the code will use the definition of the interaction potential itself, no performance is lost by creating interpolation tables, as is common in general purpose molecular dynamics codes like LAMMPS or HooMD-blue.

There are two main parts to implement, the `Potential` type and the `evaluate` function.