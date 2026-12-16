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

    for i ∈ 1:length(typeinfo)
        if typeinfo[i].name == "boundary phase" || typeinfo[i].name == "rigid phase"
            continue
        end

        # update velocity and position, then clear acceleration
        statedata["velocity"][i] .+= (timeinfo.dt / 2.0) * statedata["acceleration"][i]
        statedata["acceleration"][i] .= 0.0

        # update angular velocity and acceleration
        if hasangularvelocity && hasangularacceleration
            if length(statedata["angular velocity"][i]) > 0 &&
               length(statedata["angular acceleration"][i]) > 0
                statedata["angular velocity"][i] .+=
                    (timeinfo.dt / 2.0) * statedata["angular acceleration"][i]
                statedata["angular acceleration"][i] .= 0.0
            end
        end

        # update position
        if hasmodifiedvelocity &&
           hasmodifiedacceleration &&
           length(statedata["modified velocity"][i]) > 0 &&
           length(statedata["modified acceleration"][i]) > 0
            statedata["modified velocity"][i] .= statedata["velocity"][i]
            statedata["modified acceleration"][i] .+=
                (timeinfo.dt / 2.0) * statedata["modified acceleration"][i]
            statedata["modified acceleration"][i] .= 0.0
            statedata["position"][i] .+= timeinfo.dt * statedata["modified velocity"][i]
        else
            statedata["position"][i] .+= timeinfo.dt * statedata["velocity"][i]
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

    for i ∈ 1:length(typeinfo)
        if typeinfo[i].name == "boundary phase" || typeinfo[i].name == "rigid phase"
            continue
        end

        # update velocity
        statedata["velocity"][i] .+= (timeinfo.dt / 2.0) * statedata["acceleration"][i]
        statedata["acceleration"][i] .= 0.0

        # update angular velocity and acceleration
        if hasangularvelocity && hasangularacceleration
            if length(statedata["angular velocity"][i]) > 0 &&
               length(statedata["angular acceleration"][i]) > 0
                statedata["angular velocity"][i] .+=
                    (timeinfo.dt / 2.0) * statedata["angular acceleration"][i]
            end
        end
    end
    return nothing
end
