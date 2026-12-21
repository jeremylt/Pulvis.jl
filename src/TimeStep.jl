# ------------------------------------------------------------------------------
# Time step hooks
# ------------------------------------------------------------------------------

"""
```julia
pulvistimeloop!(
    settings,
    particleids,
    typeids,
    neighborindexes,
    bininfo,
    typeinfo,
    materialdata,
    stateinfo,
    statedata,
)
```

Evaluate time step; compute density, convert density to pressure, then various forces, acceleration, etc from density and pressure

# Arguments:

  - `settings::PulvisSettings`:    Pulvis object
  - `particleids::Array{Int}`:     input/output array of local particle ids by type
  - `typeids::Array{Int}`:         input/output array of particle type ids
  - `neighborindexes::Array{Int}`: input/output array of neighbor particle global indexes
  - `bininfo::BinInfo`:            info about background bin layout
  - `timeinfo::Array{TimeInfo}`:   input/output array with time object
  - `boundarydata::Dict`:          input/output dictionary of open boundary parameters and functions
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `materialdata::Dict`:          input/output dictionary of material parameter arrays
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function timeloop!(
    settings::PulvisSettings,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    bininfo::BinInfo,
    timeinfo::AbstractArray{TimeInfo},
    boundarydata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    while timeinfo[1].current < timeinfo[1].final
        # counter and print header
        preparetimestep!(timeinfo, bininfo, statedata)

        # pre time step routines
        preevaluatetimestep!(
            settings.interactionmodel,
            bininfo,
            timeinfo[1],
            boundarydata,
            typeinfo,
            stateinfo,
            statedata,
            particleids,
            typeids,
            neighborindexes,
        )

        # evaluate the physics - the heavy call
        integratetimestep!(
            settings,
            timeinfo[1],
            particleids,
            typeids,
            neighborindexes,
            typeinfo,
            materialdata,
            stateinfo,
            statedata,
        )

        # post time step routines
        postevaluatetimestep!(
            settings.interactionmodel,
            boundarydata,
            timeinfo[1],
            typeinfo,
            stateinfo,
            statedata,
        )

        # write output and restart
        # writeoutput!(typeinfo, stateinfo, statedata) # TODO
        # writerestart() # TODO
    end
    return nothing
end

"""
```julia
preparetimestep(timeinfo, bininfo, statedata)
```

Update current time and step number for current time step

# Arguments:

  - `timeinfo::Array{TimeInfo}`: input/output array with time object
  - `bininfo::BinInfo`:          info about background bin layout
  - `statedata::Dict`:           input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function preparetimestep!(
    timeinfo::AbstractArray{TimeInfo},
    bininfo::BinInfo,
    statedata::Dict,
)
    # check for rebuild
    v_max = max(timeinfo[1].v_max, maximum(norm.(statedata["velocity"], Inf)))
    stepssincepairlistrebuild = timeinfo[1].stepssincepairlistrebuild
    checkedphasechange = timeinfo[1].checkphasechange
    if stepssincepairlistrebuild == -1 || checkedphasechange
        stepssincepairlistrebuild = 0
        v_max = 0.0
    else
        stepssincepairlistrebuild += 1
    end
    checkphasechange = true
    if stepssincepairlistrebuild == -1 ||
       stepssincepairlistrebuild == timeinfo[1].maxstepsbeforerebuild ||
       bininfo.width < (stepssincepairlistrebuild + 1) * (v_max * timeinfo[1].dt / 2.0)
        checkphasechange = true
    else
        checkphasechange = false
    end

    # compute new time, dt
    newtime = timeinfo[1].current + timeinfo[1].dt
    newdt = timeinfo[1].dt
    if timeinfo[1].current + timeinfo[1].dt > timeinfo[1].final
        newdt = timeinfo[1].final - timeinfo[1].current
        newtime = timeinfo[1].final
    end

    # rebuild time object
    timeinfo[1] = TimeInfo(
        newtime,
        newdt,
        timeinfo[1].final,
        timeinfo[1].step + 1,
        stepssincepairlistrebuild,
        timeinfo[1].maxstepsbeforerebuild,
        v_max,
        checkphasechange,
    )
    return nothing
end

"""
```julia
integratetimestep!(
    settings,
    timeinfo,
    particleids,
    typeids,
    neighborindexes,
    typeinfo,
    materialdata,
    stateinfo,
    statedata,
)
```

Integrate the time step, using the selected interaction model and performing any pre/post routines required by the timestepper

# Arguments:

  - `settings::PulvisSettings`:    Pulvis object
  - `timeinfo::TimeInfo`:          time object
  - `particleids::Array{Int}`:     input array of local particle ids by type
  - `typeids::Array{Int}`:         input array of particle type ids
  - `neighborindexes::Array{Int}`: input array of neighbor particle global indexes
  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `materialdata::Dict`:          input/output dictionary of material parameter arrays
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function integratetimestep!(
    settings::PulvisSettings,
    timeinfo::TimeInfo,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    # timestepper pre step routine
    preinteractionroutine!(
        settings.timeintegrator,
        timeinfo,
        typeinfo,
        stateinfo,
        statedata,
    )

    # note - updateconnectivitiy method from 4C omitted here because this code is MPI local or run without MPI

    # interaction model
    evaluatetimestep!(
        settings.interactionmodel,
        settings.kernelshape,
        settings.dimension,
        settings.equationofstate,
        settings.momentumformulation,
        settings.transportvelocityformulation,
        particleids,
        typeids,
        neighborindexes,
        typeinfo,
        materialdata,
        stateinfo,
        statedata,
    )

    # timestepper post step routine
    postinteractionroutine!(
        settings.timeintegrator,
        timeinfo,
        typeinfo,
        stateinfo,
        statedata,
    )
    return nothing
end
