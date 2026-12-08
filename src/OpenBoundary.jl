# ------------------------------------------------------------------------------
# Open boundary conditions
# ------------------------------------------------------------------------------

"""
```julia
boundarydefault!(r, t, comp)
```

Default boundary function

# Arguments:

  - `r::PulvisScalar`:    position
  - `t::PulvisScalar`:    current solver time
  - `comp::PulvisScalar`: component id

# Returns:

  - 0
"""
function boundaryfunction_default(r, t, comp)
    return 0
end

"""
```julia
prescribeopenboundarystates_neumann!(time, functions, boundaryid, r, p)
```

Set values of boundary particles based upon prescribed boundary functions

# Arguments:

  - `time::PulvisScalar`:     current solver time
  - `functions::Array`:       input array of boundary functions
  - `boundaryid::Array{Int}`: input array of particle boundary ids
  - `r::Array{PulvisScalar}`: input array of particle positions
  - `p::Array{PulvisScalar}`: output array of particle pressures

# Returns:

  - nothing
"""
function prescribeopenboundarystates_neumann!(
    time::PulvisScalar,
    functions::Array,
    boundaryid::Array{Int},
    r::Array{PulvisScalar},
    p::Array{PulvisScalar},
)
    numparticles = length(boundaryid)

    for particleid_i ∈ 1:numparticles
        boundaryid_i = boundaryid[particleid_i]
        r_i = view(r, ((particleid_i-1)*3+1):(particleid_i*3))

        p[particleid_i] .= functions[boundaryid_i](r_i, time, 0)
    end
    return nothing
end

"""
```julia
prescribeopenboundarystates_dirichlet!(time, functions, normals, boundaryid, r, v)
```

Set values of boundary particles based upon prescribed boundary functions

# Arguments:

  - `time::PulvisScalar`:                  current solver time
  - `functions::Array`:                    input array of boundary functions
  - `normals::Array{Array{PulvisScalar}}`: input array of boundary normals
  - `boundaryid::Array{Int}`:              input array of particle boundary ids
  - `r::Array{PulvisScalar}`:              input array of particle positions
  - `v::Array{PulvisScalar}`:              output array of particle velocities

# Returns:

  - nothing
"""
function prescribeopenboundarystates_dirichlet!(
    time::PulvisScalar,
    functions::Array,
    normals::Array{Array{PulvisScalar}},
    boundaryid::Array{Int},
    r::Array{PulvisScalar},
    v::Array{PulvisScalar},
)
    numparticles = length(boundaryid)

    for particleid_i ∈ 1:numparticles
        boundaryid_i = boundaryid[particleid_i]
        r_i = view(r, ((particleid_i-1)*3+1):(particleid_i*3))

        v[((particleid_i-1)*3+1):(particleid_i*3)] .=
            -functions[boundaryid_i](r_i, time, 0) * normals[boundaryid_i]
    end
    return nothing
end

"""
```julia
prescribeopenboundarystates!(time, boundarydata, typeinfo, boundaryid, r, v)
```

Set values of boundary particles based upon prescribed boundary functions

# Arguments:

  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `time::PulvisScalar`:          current solver time
  - `boundarydata::Dict`:          input/output dictionary of open boundary parameters and functions
  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `boundaryid::Array{Int}`:      input arrays of particle boundary ids by particle type and id
  - `r::Array{PulvisScalar}`:      input arrays of particle positions by particle type and id
  - `v::Array{PulvisScalar}`:      output arrays of particle velocities by particle type and id
  - `p::Array{PulvisScalar}`:      output arrays of particle pressures by particle type and id

# Returns:

  - nothing
"""
function prescribeopenboundarystates!(
    time::PulvisScalar,
    boundarydata::Dict,
    typeinfo::Array{TypeInfo},
    boundaryid::StateData,
    r::StateData,
    v::StateData,
    p::StateData,
)
    # Boundary data
    functions = boundarydata["functions"]
    normals = boundarydata["normals"]

    # Neumann
    boundaryindex = findfirst(t -> t.name == "open boundary, Neumann phase", typeinfo)
    if boundaryindex != nothing
        prescribeopenboundarystates_neumann!(
            time,
            functions,
            boundaryid[boundaryindex],
            r[boundaryindex],
            p[boundaryindex],
        )
    end

    # Dirichlet
    boundaryindex = findfirst(t -> t.name == "open boundary, Dirichlet phase", typeinfo)
    if boundaryindex != nothing
        prescribeopenboundarystates_dirichlet!(
            time,
            functions,
            normals,
            boundaryid[boundaryindex],
            r[boundaryindex],
            v[boundaryindex],
        )
    end
    return nothing
end

"""
```julia
checkopenboundaryphasechange!(
    maxinteractiondistance,
    boundarydata,
    typeinfo,
    stateinfo,
    statedata,
)
```

Check for open boundary phase changes

# Arguments:

  - `boundarydata::Dict`:          input/output dictionary of open boundary parameters and functions
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function checkopenboundaryphasechange!(
    boundarydata::Dict,
    typeinfo::Array{TypeInfo},
    stateinfo::Array{StateInfo},
    statedata::Dict,
)
    # Parameters
    neumanncount = boundarydata["number of Neumann boundaries"]
    normals = boundarydata["normals"]
    planepoints = boundarydata["plane points"]
    maxinteractiondistance = boundarydata["max interaction distance"]
    initialparticlespacing = boundarydata["initial particle spacing"]
    numparticlesperdirection = Int(round(maxinteractiondistance / initialparticlespacing))
    toleranceopenboundarytofluid = 0.1 * initialparticlespacing

    # Particles to move and remove
    particlestomovetodirichletboundary::Vector{Int} = []
    particlestomovetoneumannboundary::Vector{Int} = []

    # Fluid particles to move
    fluidtypeindex = findfirst(t -> t.name == "fluid, phase 1", typeinfo)
    if fluidtypeindex != nothing
        r = getparticlestatedata(statedata, "position")[fluidtypeindex]
        numparticles = typeinfo[fluidtypeindex].numparticles
        numboundaries = length(normals)

        for particleid_i ∈ 1:numparticles
            for boundaryid_j ∈ 1:numboundaries
                distancefromplane =
                    normals[boundaryid_j] ⋅ (r_i .- planepoints[boundaryid_j])
                if distancefromplane > 0.0
                    if boundaryid_j > neumanncount
                        push!(particlestomovetodirichletboundary, particleid_i)
                    else
                        push!(particlestomovetoneumannboundary, particleid_i)
                    end
                end
            end
        end
    end

    # Boundary particles to move
    for boundaryname ∈ ["open boundary, Neumann phase", "Open boundary, Dirichlet phase"]
        particlestomovetofluid::Vector{Int} = []
        particlestoremoveboundary::Vector{Int} = []

        boundarytypeindex = findfirst(t -> t.name == boundaryname, typeinfo)
        if boundarytypeindex != nothing
            boundaryid = getparticlestatedata(statedata, "boundary id")[boundarytypeindex]
            r = getparticlestatedata(statedata, "position")[boundarytypeindex]

            numparticles = typeinfo[boundarytypeindex].numparticles
            for particleid_i ∈ 1:numparticles
                boundaryid_i = boundaryid[particleid_i]
                r_i = view(r, ((particleid_i-1)*3+1):(particleid_i*3))

                distancefromplane =
                    normals[boundaryid_i] ⋅ (r_i .- planepoints[boundaryid_i])
                if distancefromplane < -toleranceopenboundarytofluid
                    # Change over to fluid phase
                    push!(particlestomovetofluid, particleid_i)
                    r_i .+=
                        numparticlesperdirection *
                        initialparticlespacing *
                        normals[boundaryid_i]
                elseif distancefromplane > maxinteractiondistance
                    push!(particlestoremoveboundary, particleid_i)
                end
            end
        end

        # Move boundary particles
        copyparticles!(
            boundaryname,
            "fluid, phase 1",
            particlestomovetofluid,
            particlestoremoveboundary,
            typeinfo,
            stateinfo,
            statedata,
        )
        removeparticles!(
            boundaryname,
            particlestoremoveboundary,
            typeinfo,
            stateinfo,
            statedata,
        )
    end

    # Move fluid particles
    particlestoremovefluid::Vector{Int} = []
    copyparticles!(
        "fluid, phase 1",
        "open boundary, Neumann phase",
        particlestomovetoneumannboundary,
        particlestoremovefluid,
        typeinfo,
        stateinfo,
        statedata,
    )
    copyparticles!(
        "fluid, phase 1",
        "open boundary, Dirichlet phase",
        particlestomovetodirichletboundary,
        particlestoremovefluid,
        typeinfo,
        stateinfo,
        statedata,
    )
    removeparticles!(
        "fluid, phase 1",
        particlestoremovefluid,
        typeinfo,
        stateinfo,
        statedata,
    )
    return nothing
end
