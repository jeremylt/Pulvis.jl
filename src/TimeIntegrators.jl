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
function settimeintegrator(timeintegrator::TimeIntegrator.Type)
    if timeintegrator == TimeIntegrator.SemiImplicitEuler
        global preinteractionroutine! = preinteractionroutine_semiimpliciteuler!
        global postinteractionroutine! = postinteractionroutine_semiimpliciteuler!
    elseif timeintegrator == TimeIntegrator.VelocityVerlet
        global preinteractionroutine! = preinteractionroutine_velocityverlet!
        global postinteractionroutine! = postinteractionroutine_velocityverlet!
    end
    (; kernelshape, equationofstate, momentumformulation, interactionmodel, usedevice) =
        settings
    global settings = PulvisSettings(
        kernelshape,
        equationofstate,
        momentumformulation,
        interactionmodel,
        timeintegrator,
        usedevice,
    )
    return nothing
end
