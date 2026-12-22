# ------------------------------------------------------------------------------
# Enumerated types
# ------------------------------------------------------------------------------

module Kernel

"""
Kernel shape functions

# Shape:

  - `CubicSpline`:   cubic spline shape function
  - `QuinticSpline`: quintic spline shape function

# Example:

```@jldoctest
Kernel.Shape

# output
Enum Pulvis.Kernel.Shape:
CubicSpline = 0
QuinticSpline = 1
```
"""
@enum Shape CubicSpline QuinticSpline

end # Kernel


module EquationOfState

"""
Equation of state

# Type:

  - `GenTait`:  general tait
  - `IdealGas`: ideal gas law

# Example:

```@jldoctest
EquationOfState.Type

# output
Enum Pulvis.EquationOfState.Type:
GenTait = 0
IdealGas = 1
```
"""
@enum Type GenTait IdealGas

end # EquationOfState


module MomentumFormulation

"""
Momentum formulations

# Type:

  - `Monagahn`: Monagahn
  - `Adami`:    Adami

# Example:

```@jldoctest
MomentumFormulation.Type

# output
Enum Pulvis.MomentumFormulation.Type:
Monagahn = 0
Adami = 1
```
"""
@enum Type Monagahn Adami

end # MomentumFormulation


module TransportVelocityFormulation

"""
Transport velocity formulation

# Type:

  - `No`:          No transport velocity formulation
  - `Standard`:    Standard formulation
  - `Generalized`: Generalized formulation

# Example:

```@jldoctest
TransportVelocityFormulation.Type

# output
Enum Pulvis.TransportVelocityFormulation.Type:
No = 0
Standard = 1
Generalized = 2
```
"""
@enum Type No Standard Generalized

end # TransportVelocityFormulation


module InteractionModel

"""
Interaction model

# Type:

  - `SPH`: Smoothed particle hydrodynamics
  - `PD`:  Peridynamics
  - `DEM`: Discrete element method

# Example:

```@jldoctest
InteractionModel.Type

# output
Enum Pulvis.InteractionModel.Type:
SPH = 0
PD = 1
DEM = 2
```
"""
@enum Type SPH PD DEM

end # InteractionModel


module TimeIntegrator

"""
Time integrator

# Type:

  - `SemiImplicitEuler`: semi-implicit Euler
  - `VelocityVerlet`:    velocity Verlet

# Example:

```@jldoctest
TimeIntegrator.Type

# output
Enum Pulvis.TimeIntegrator.Type:
SemiImplicitEuler = 0
VelocityVerlet = 1
```
"""
@enum Type SemiImplicitEuler VelocityVerlet

end # TimeIntegrator
