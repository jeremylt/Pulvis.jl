# ------------------------------------------------------------------------------
# Time integrators
# ------------------------------------------------------------------------------

# source files
include("TimeIntegrators/SemiImplicitEuler.jl")
include("TimeIntegrators/VelocityVerlet.jl")

"""
```julia
settimeintegrator(integratortype)
```

Set the time integrator

# Arguments:

  - `integratortype::TimeIntegrator.Type`: time integrator to use

# Returns:

  - nothing

# Example:

```jldoctest
# set time integrator
Pulvis.settimeintegrator(TimeIntegrator.SemiImplictEuler)

# verify
@assert Pulvis.preinteractionroutine! == Pulvis.preinteractionroutine_semiimpliciteuler!;

# set time integrator
Pulvis.settimeintegrator(TimeIntegrator.VelocityVerlet)

# verify
@assert Pulvis.preinteractionroutine! == Pulvis.preinteractionroutine_velocityverlet!;

# output

```
"""
function settimeintegrator(integratortype::TimeIntegrator.Type)
    if integratortype == TimeIntegrator.SemiImplicitEuler
        global preinteractionroutine! = preinteractionroutine_semiimplicteuler!
        global postinteractionroutine! = postinteractionroutine_semiimplicteuler!
    elseif integratortype == TimeIntegrator.VelocityVerlet
        global preinteractionroutine! = preinteractionroutine_velocityverlet!
        global postinteractionroutine! = postinteractionroutine_velocityverlet!
    end
    return nothing
end

# Default time integrator - semi-implicit Euler
settimeintegrator(TimeIntegrator.SemiImplicitEuler)
