# ------------------------------------------------------------------------------
# Time integrators
# ------------------------------------------------------------------------------

# source files
include("TImeIntegrators/SemiImplicitEuler.jl")
include("TImeIntegrators/VelocityVerlet.jl")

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
Pulvis.settimeintegrator(TimeIntegrator.SemiImplicitEuler)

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
        global preinteractionroutine! = preinteractionroutine_semiimpliciteuler!
        global postinteractionroutine! = postinteractionroutine_semiimpliciteuler!
    elseif integratortype == TimeIntegrator.VelocityVerlet
        global preinteractionroutine! = preinteractionroutine_velocityverlet!
        global postinteractionroutine! = postinteractionroutine_velocityverlet!
    end
    return nothing
end

# Default time integrator - semi-implicit Euler
settimeintegrator(TimeIntegrator.SemiImplicitEuler)
