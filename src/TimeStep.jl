# ------------------------------------------------------------------------------
# Time step hooks
# ------------------------------------------------------------------------------

"""
```julia
pulvistimeloop!(
    particleids,
    typeids,
    neighborindexes,
    dimension,
    bininfo,
    typeinfo,
    materialdata,
    stateinfo,
    statedata,
)
```

Evaluate time step; compute density, convert density to pressure, then various forces, acceleration, etc from density and pressure

# Arguments:

  - `particleids::Array{Int}`:     input/output array of local particle ids by type
  - `typeids::Array{Int}`:         input/output array of particle type ids
  - `neighborindexes::Array{Int}`: input/output array of neighbor particle global indexes
  - `dimension::Int`:              spatial dimension of problem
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
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    dimension::Int,
    bininfo::BinInfo,
    timeinfo::AbstractArray{TimeInfo},
    boundarydata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    while timeinfo[1].current < timeinfo[1].final
        # Counter and print header
        preparetimestep!(timeinfo)

        # Pre time step routines
        preevaluatetimestep!(
            bininfo,
            timeinfo[1].current,
            boundarydata,
            typeinfo,
            stateinfo,
            statedata,
            particleids,
            typeids,
            neighborindexes,
        )

        # Evaluate the physics - the heavy call
        integratetimestep!(
            timeinfo[1],
            particleids,
            typeids,
            neighborindexes,
            dimension,
            typeinfo,
            materialdata,
            stateinfo,
            statedata,
        )

        # Post time step routines
        postevaluatetimestep!(boundarydata, typeinfo, stateinfo, statedata)

        # Write output and restart
        # writeoutput!(typeinfo, stateinfo, statedata) # TODO
        # writerestart() # TODO
    end
    return nothing
end

"""
```julia
preparetimestep(timeinfo)
```

Update current time and step number for current time step

# Arguments:

  - `timeinfo::Array{TimeInfo}`: input/output array with time object

# Returns:

  - nothing
"""
function preparetimestep!(timeinfo::AbstractArray{TimeInfo})
    timeinfo[1] = TimeInfo(
        timeinfo[1].step + 1,
        timeinfo[1].current + timeinfo[1].dt,
        timeinfo[1].dt,
        timeinfo[1].final,
    )
    return nothing
end

"""
```julia
integratetimestep!(
    timeinfo,
    particleids,
    typeids,
    neighborindexes,
    dimension,
    typeinfo,
    materialdata,
    stateinfo,
    statedata,
)
```

Integrate the time step, using the selected interaction model and performing any pre/post routines required by the timestepper

# Arguments:

  - `timeinfo::Array{TimeInfo}`:   input/output array with time object
  - `particleids::Array{Int}`:     input array of local particle ids by type
  - `typeids::Array{Int}`:         input array of particle type ids
  - `neighborindexes::Array{Int}`: input array of neighbor particle global indexes
  - `dimension::Int`:              spatial dimension of problem
  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `materialdata::Dict`:          input/output dictionary of material parameter arrays
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function integratetimestep!(
    timeinfo::TimeInfo,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    dimension::Int,
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    # Timestepper pre step routine
    preinteractionroutine!(timeinfo, typeinfo, stateinfo, statedata)

    # Note - updateconnectivitiy method from 4C omitted here because this code is MPI local or run without MPI

    # Interaction model
    evaluatetimestep!(
        particleids,
        typeids,
        neighborindexes,
        dimension,
        typeinfo,
        materialdata,
        stateinfo,
        statedata,
    )

    # Timestepper post step routine
    postinteractionroutine!(timeinfo, typeinfo, stateinfo, statedata)
    return nothing
end
