# ------------------------------------------------------------------------------
# Time integrator - Semi-implicit Euler
# ------------------------------------------------------------------------------

"""
```julia
setuptimeintegrator!(timeintegrator, statedata)
```

Time stepper setup

# Arguments:

  - `timeintegrator::TimeIntegrator.Type`: time integrator type
  - `statedata::Dict`:                     input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function setuptimeintegrator_semiimpliciteuler!(statedata::Dict)
    hasmodifiedvelocity =
        findfirst(name -> name == "modified velocity", keys(statedata)) != nothing
    hasmodifiedacceleration =
        findfirst(name -> name == "modified acceleration", keys(statedata)) != nothing
    if hasmodifiedvelocity || hasmodifiedacceleration
        error(
            "Semi-implicit Euler does not support modified velocity and modified acceleration; please use Velocity Verlet",
        )
    end
    return nothing
end

"""
```julia
preinteractionroutine!(timeintegrator, timeinfo, typeinfo, stateinfo, statedata)
```

Time stepper pre particle interaction activities, including advancing the position

# Arguments:

  - `timeintegrator::TimeIntegrator.Type`: time integrator type
  - `timeinfo::TimeInfo`:                  time object
  - `typeinfo::Array{TypeInfo}`:           input/output array of particle type information
  - `stateinfo::Array{StateInfo}`:         input array of particle state information
  - `statedata::Dict`:                     input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function preinteractionroutine_semiimpliciteuler!(
    timeinfo::TimeInfo,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    hasangularvelocity = findfirst(s -> s.name == "angular velocity", stateinfo) != nothing
    hasangularacceleration =
        findfirst(s -> s.name == "angular acceleration", stateinfo) != nothing

    for typeid ∈ 1:length(typeinfo)
        if typeinfo[typeid].name == "boundary phase" ||
           typeinfo[typeid].name == "rigid phase"
            continue
        end

        # update velocity and position, then clear acceleration
        statedata["velocity"][typeid] .+= timeinfo.dt .* statedata["acceleration"][typeid]
        statedata["position"][typeid] .+= timeinfo.dt .* statedata["velocity"][typeid]
        statedata["acceleration"][typeid] .= 0.0

        # update angular velocity and acceleration
        if hasangularvelocity && hasangularacceleration
            if !isempty(statedata["angular velocity"][typeid]) &&
               !isempty(statedata["angular acceleration"][typeid])
                statedata["angular velocity"][typeid] .+=
                    timeinfo.dt .* statedata["angular acceleration"][typeid]
                statedata["angular acceleration"][typeid] .= 0.0
            end
        end
    end
    return nothing
end

"""
```julia
postinteractionroutine!(timeintegrator, timeinfo, typeinfo, stateinfo, statedata)
```

Time stepper post particle interaction activities

# Arguments:

  - `timeintegrator::TimeIntegrator.Type`: time integrator type
  - `timeinfo::TimeInfo`:                  time object
  - `typeinfo::Array{TypeInfo}`:           input/output array of particle type information
  - `stateinfo::Array{StateInfo}`:         input array of particle state information
  - `statedata::Dict`:                     input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function postinteractionroutine_semiimpliciteuler!(
    timeinfo::TimeInfo,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    return nothing
end
