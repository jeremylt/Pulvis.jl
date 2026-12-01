# ------------------------------------------------------------------------------
# Time integrator - Velocity Verlet
# ------------------------------------------------------------------------------

"""
```julia
preinteractionroutine!(timeinfo, typeinfo, stateinfo, statedata)
```

Time stepper pre particle interaction activities, including advancing the position

# Arguments:

  - `timeinfo::Array{TimeInfo}`:   input/output array with time object
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function preinteractionroutine_velocityverlet!(timeinfo, typeinfo, stateinfo, statedata)
    hasangularvelocity = findfirst(s -> s.name == "angular velocity", stateinfo) != nothing
    hasangularacceleration =
        findfirst(s -> s.name == "angular acceleration", stateinfo) != nothing
    hasmodifiedvelocity =
        findfirst(s -> s.name == "modified velocity", stateinfo) != nothing
    hasmodifiedacceleration =
        findfirst(s -> s.name == "modified acceleration", stateinfo) != nothing

    for i ∈ 1:length(typeinfo)
        # Update velocity and position, then clear acceleration
        if !occursin("open boundary", typeinfo[i].name)
            statedata["velocity"][i] .+= timeinfo.dt / 2.0 * statedata["acceleration"][i]
        end
        statedata["acceleration"[i]] .= 0.0

        # Update angular velocity and acceleration
        if hasangularvelocity && hasangularacceleration
            if length(statedata["angular velocity"][i]) > 0 &&
               length(statedata["angular acceleration"][i]) > 0
                statedata["angular velocity"][i] .+=
                    timeinfo.dt / 2.0 * statedata["angular acceleration"][i]
                statedata["angular acceleration"][i] .= 0.0
            end
        end

        # Update position
        if hasmodifendvelocity &&
           havemodifiedacceleration &&
           length(statedata["modified velocity"][i]) > 0 &&
           length(statedata["modifed acceleration"][i]) > 0
            statedata["modified velocity"][i] .= statedata["velocity"][i]
            if !occursin("open boundary", typeinfo[i].name)
                statedata["modified acceleration"][i] .+=
                    timeinfo.dt / 2.0 * statedata["modified acceleration"][i]
            end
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
postinteractionroutine!(timeinfo, typeinfo, stateinfo, statedata)
```

Time stepper post particle interaction activities

# Arguments:

  - `timeinfo::Array{TimeInfo}`:   input/output array with time object
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function postinteractionroutine_velocityverlet!(timeinfo, typeinfo, stateinfo, statedata)
    hasangularvelocity = findfirst(s -> s.name == "angular velocity", stateinfo) != nothing
    hasangularacceleration =
        findfirst(s -> s.name == "angular acceleration", stateinfo) != nothing

    for i ∈ 1:length(typeinfo)
        # Update velocity
        if !occursin("open boundary", typeinfo[i].name)
            statedata["velocity"][i] .+= timeinfo.dt / 2.0 * statedata["acceleration"][i]
        end
        statedata["acceleration"[i]] .= 0.0

        # Update angular velocity and acceleration
        if hasangularvelocity && hasangularacceleration
            if length(statedata["angular velocity"][i]) > 0 &&
               length(statedata["angular acceleration"][i]) > 0
                statedata["angular velocity"][i] .+=
                    timeinfo.dt / 2.0 * statedata["angular acceleration"][i]
            end
        end
    end
    return nothing
end
