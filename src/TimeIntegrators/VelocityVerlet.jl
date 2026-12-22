# ------------------------------------------------------------------------------
# Time integrator - Velocity Verlet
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
function setuptimeintegrator_velocityverlet!(statedata::Dict)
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
function preinteractionroutine_velocityverlet!(
    timeinfo::TimeInfo,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    hasangularvelocity = findfirst(s -> s.name == "angular velocity", stateinfo) != nothing
    hasangularacceleration =
        findfirst(s -> s.name == "angular acceleration", stateinfo) != nothing
    hasmodifiedvelocity =
        findfirst(s -> s.name == "modified velocity", stateinfo) != nothing
    hasmodifiedacceleration =
        findfirst(s -> s.name == "modified acceleration", stateinfo) != nothing

    for typeid ∈ 1:length(typeinfo)
        if typeinfo[typeid].name == "boundary phase" ||
           typeinfo[typeid].name == "rigid phase"
            continue
        end

        # update velocity and position, then clear acceleration
        statedata["velocity"][typeid] .+=
            (timeinfo.dt / 2.0) .* statedata["acceleration"][typeid]
        statedata["acceleration"][typeid] .= 0.0

        # update angular velocity and acceleration
        if hasangularvelocity && hasangularacceleration
            if !isempty(statedata["angular velocity"][typeid]) &&
               !isempty(statedata["angular acceleration"][typeid])
                statedata["angular velocity"][typeid] .+=
                    (timeinfo.dt / 2.0) .* statedata["angular acceleration"][typeid]
                statedata["angular acceleration"][typeid] .= 0.0
            end
        end

        # update position
        if hasmodifiedvelocity &&
           hasmodifiedacceleration &&
           !isempty(statedata["modified velocity"][typeid]) &&
           !isempty(statedata["modified acceleration"][typeid])
            statedata["modified velocity"][typeid] .= statedata["velocity"][typeid]
            statedata["modified velocity"][typeid] .+=
                (timeinfo.dt / 2.0) .* statedata["modified acceleration"][typeid]
            statedata["modified acceleration"][typeid] .= 0.0
            statedata["position"][typeid] .+=
                timeinfo.dt .* statedata["modified velocity"][typeid]
        else
            statedata["position"][typeid] .+= timeinfo.dt .* statedata["velocity"][typeid]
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
function postinteractionroutine_velocityverlet!(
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

        # update velocity
        statedata["velocity"][typeid] .+=
            (timeinfo.dt / 2.0) .* statedata["acceleration"][typeid]
        statedata["acceleration"][typeid] .= 0.0

        # update angular velocity and acceleration
        if hasangularvelocity && hasangularacceleration
            if !isempty(statedata["angular velocity"][typeid]) &&
               !isempty(statedata["angular acceleration"][typeid])
                statedata["angular velocity"][typeid] .+=
                    (timeinfo.dt / 2.0) .* statedata["angular acceleration"][typeid]
            end
        end
    end
    return nothing
end
