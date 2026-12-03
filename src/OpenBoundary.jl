# ------------------------------------------------------------------------------
# Open boundary conditions
# ------------------------------------------------------------------------------

boundaryfunctions_neumann = []
boundarynormal_neumann::Array{Array{PulvisScalar}} = [[]]
boundaryplanepoints_neumann::Array{Array{PulvisScalar}} = [[]]
boundaryfunctions_dirichlet = []
boundarynormal_dirichlet::Array{Array{PulvisScalar}} = [[]]
boundaryplanepoints_dirichlet::Array{Array{PulvisScalar}} = [[]]

"""
```julia
prescribeopenboundarystates_neumann!(time, dimension, boundaryid, r, v)
```

Set values of boundary particles based upon prescribed boundary functions

# Arguments:

  - `time::PulvisScalar`:     current solver time
  - `dimension::Int`:         spatial dimension of problem
  - `boundaryid::Array{Int}`: input array of particle boundary ids
  - `r::Array{PulvisScalar}`: input array of particle positions
  - `p::Array{PulvisScalar}`: output array of particle pressures

# Returns:

  - nothing
"""
function prescribeopenboundarystates_neumann!(
    time::PulvisScalar,
    dimension::Int,
    boundaryid::Array{Int},
    r::Array{PulvisScalar},
    v::Array{PulvisScalar},
)
    numparticles = length(boundaryid)

    for particleid_i ∈ 1:numparticles
        boundaryid_i = boundaryid[particleid_i]
        r_i = view(r, ((particleid_i-1)*dimension+1):(particleid_i*dimension))

        p[particleid_i] .= boundaryfunctions_neumann[boundaryid_i](r_i, time, 0)
    end
    return nothing
end

"""
```julia
prescribeopenboundarystates_dirichlet!(time, dimension, boundaryid, r, v)
```

Set values of boundary particles based upon prescribed boundary functions

# Arguments:

  - `time::PulvisScalar`:     current solver time
  - `dimension::Int`:         spatial dimension of problem
  - `boundaryid::Array{Int}`: input array of particle boundary ids
  - `r::Array{PulvisScalar}`: input array of particle positions
  - `v::Array{PulvisScalar}`: output array of particle velocities

# Returns:

  - nothing
"""
function prescribeopenboundarystates_dirichlet!(
    time::PulvisScalar,
    dimension::Int,
    boundaryid::Array{Int},
    r::Array{PulvisScalar},
    v::Array{PulvisScalar},
)
    numparticles = length(boundaryid)

    for particleid_i ∈ 1:numparticles
        boundaryid_i = boundaryid[particleid_i]
        r_i = view(r, ((particleid_i-1)*dimension+1):(particleid_i*dimension))

        v[((particleid_i-1)*dimension+1):(particleid_i*dimension)] .=
            -boundaryfunctions_dirichlet[boundaryid_i](r_i, time, 0) *
            boundarynormal_dirichlet[boundaryid_i]
    end
    return nothing
end

"""
```julia
prescribeopenboundarystates!(time, dimension, boundaryid, r, v)
```

Set values of boundary particles based upon prescribed boundary functions

# Arguments:

  - `typeinfo::Array{TypeInfo}`: input array of particle type information
  - `time::PulvisScalar`:        current solver time
  - `dimension::Int`:            spatial dimension of problem
  - `boundaryid::Array{Int}`:    input arrays of particle boundary ids by particle type and id
  - `r::Array{PulvisScalar}`:    input arrays of particle positions by particle type and id
  - `v::Array{PulvisScalar}`:    output arrays of particle velocities by particle type and id
  - `p::Array{PulvisScalar}`:    output arrays of particle pressures by particle type and id

# Returns:

  - nothing
"""
function prescribeopenboundarystates!(
    time::PulvisScalar,
    dimension::Int,
    boundaryid::StateInfo,
    r::StateInfo,
    v::StateInfo,
    p::StateInfo,
)
    # Neumann
    boundaryindex = findfirst(t -> t.name == "open boundary, Neumann phase", typeinfo)
    if typeinfo != nothing
        prescribeopenboundarystates_neumann!(
            time,
            dimension,
            boundaryid[boundaryindex],
            r[boundaryindex],
            p[boundaryindex],
        )
    end

    # Dirichlet
    boundaryindex = findfirst(t -> t.name == "open boundary, Dirichlet phase", typeinfo)
    if typeinfo != nothing
        prescribeopenboundarystates_dirichlet!(
            time,
            dimension,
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
    dimension,
    typeinfo,
    stateinfo,
    statedata,
)
```

Set values of boundary particles based upon prescribed boundary functions

# Arguments:

  - `maxinteractiondistance::PulvisScalar`: max distance between particles for interaction
  - `dimension::Int`:                       spatial dimension of problem
  - `typeinfo::Array{TypeInfo}`:            input/output array of particle type information
  - `stateinfo::Array{StateInfo}`:          input array of particle state information
  - `statedata::Dict`:                      input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function checkopenboundaryphasechange!(
    maxinteractiondistance::PulvisScalar,
    dimension::Int,
    typeinfo::Array{TypeInfo},
    stateinfo::Array{StateInfo},
    statedata::Dict,
)
    # Parameters
    numparticlesperdirection = Int(round(maxinteractiondistance ./ initialparticlespacing))
    toleranceopenboundarytofluid = 0.1 * initialparticlespacing

    # Particles to move and remove
    particlestomovetodirichletboundary::Vector{Int} = []
    particlestomovetoneumannboundary::Vector{Int} = []

    # Fluid particles to move
    fluidtypeindex = findfirst(t -> t.name == "fluid, phase 1", typeinfo)
    if fluidtypeindex != nothing
        r = getparticlestatedata(statedata, "position")[fluidtypeindex]
        numparticles = typeinfo[fluidtypeindex].numparticles
        numboundaries_neumann = length(boundarynormals_neumann)
        numboundaries_dirichlet = length(boundarynormals_dirichlet)

        for particleid_i ∈ 1:numparticles
            for boundaryid_j ∈ 1:numboundaries_neumann
                distancefromplane =
                    boundarynormal_neumann[boundaryid_j] ⋅
                    (r_i .- boundaryplanepoints_neumann[boundaryid_j])
                if distancefromplane > 0.0
                    push!(particlestomovetoneumannboundary, particleid_i)
                end
            end
            for boundaryid_j ∈ 1:numboundaries_dirichlet
                distancefromplane =
                    boundarynormal_dirichlet[boundaryid_j] ⋅
                    (r_i .- boundaryplanepoints_dirichlet[boundaryid_j])
                if distancefromplane > 0.0
                    push!(particlestomovetodirichletboundary, particleid_i)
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
            boundarynormal =
                boundaryname =
                    "open boundary, Neumann phase" ? boundarynormal_neumann :
                    boundarynormal_dirichlet
            planepoints =
                boundaryname =
                    "open boundary, Neumann phase" ? planepoints_neumann :
                    planepoints_dirichlet
            boundaryid = getparticlestatedata(statedata, "boundary id")[boundarytypeindex]
            r = getparticlestatedata(statedata, "position")[boundarytypeindex]

            numparticles = typeinfo[boundarytypeindex].numparticles
            for particleid_i ∈ 1:numparticles
                boundaryid_i = boundaryid[particleid_i]
                r_i = view(r, ((particleid_i-1)*dimension+1):(particleid_i*dimension))

                distancefromplane =
                    boundarynormal[boundaryid_i] ⋅ (r_i .- planepoints[boundaryid_i])
                if distancefromplane < -toleranceopenboundarytofluid[boundaryid_i]
                    # Change over to fluid phase
                    push!(particlestomovetofluid, particleid_i)
                    r_i .+=
                        numparticlesperdirection[boundaryid_i] *
                        boundaryinitialparticlespacing[boundaryid_id] *
                        boundarynormal[boundaryid_i]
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
