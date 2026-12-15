# ------------------------------------------------------------------------------
# Time integrators
# ------------------------------------------------------------------------------

# source files
include("TimeIntegrators/SemiImplicitEuler.jl")
include("TimeIntegrators/VelocityVerlet.jl")

# dispatch based upon time integrator
@inline function setuptimeintegrator!(timeintegrator::TimeIntegrator.Type, statedata::Dict)
    if timeintegrator == TimeIntegrator.SemiImplicitEuler
        return setuptimeintegrator_semiimpliciteuler!(statedata)
    else
        return setuptimeintegrator_velocityverlet!(statedata)
    end
end

function preinteractionroutine!(
    timeintegrator::TimeIntegrator.Type,
    timeinfo::TimeInfo,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    if timeintegrator == TimeIntegrator.SemiImplicitEuler
        return preinteractionroutine_semiimpliciteuler!(
            timeinfo,
            typeinfo,
            stateinfo,
            statedata,
        )
    else
        return preinteractionroutine_velocityverlet!(
            timeinfo,
            typeinfo,
            stateinfo,
            statedata,
        )
    end
end

@inline function postinteractionroutine!(
    timeintegrator::TimeIntegrator.Type,
    timeinfo::TimeInfo,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    if timeintegrator == TimeIntegrator.SemiImplicitEuler
        return postinteractionroutine_semiimpliciteuler!(
            timeinfo,
            typeinfo,
            stateinfo,
            statedata,
        )
    else
        return postinteractionroutine_velocityverlet!(
            timeinfo,
            typeinfo,
            stateinfo,
            statedata,
        )
    end
end
