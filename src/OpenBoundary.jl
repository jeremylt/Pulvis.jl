# ------------------------------------------------------------------------------
# Open boundary conditions
# ------------------------------------------------------------------------------

"""
```julia
boundaryfunction_default!(r, t, comp)
```

Default boundary function

# Arguments:

  - `r::Array{PulvisScalar}`: position
  - `t::PulvisScalar`:        current solver time
  - `comp::Int`:              component id

# Returns:

  - 0
"""
function boundaryfunction_default(
    r::AbstractArray{PulvisScalar},
    t::PulvisScalar,
    comp::Int,
)
    return 0
end

"""
```julia
prescribeopenboundarystates_neumann!(time, functions, numparticles, boundaryid, r, p)
```

Set values of boundary particles based upon prescribed boundary functions

# Arguments:

  - `time::PulvisScalar`:     current solver time
  - `functions::Array`:       input array of boundary functions
  - `numparticles::Int`:      number of Neumann boundary particles
  - `boundaryid::Array{Int}`: input array of particle boundary ids
  - `r::Array{PulvisScalar}`: input array of particle positions
  - `p::Array{PulvisScalar}`: output array of particle pressures

# Returns:

  - nothing
"""
function prescribeopenboundarystates_neumann!(
    time::PulvisScalar,
    functions::Array,
    numparticles::Int,
    boundaryid::AbstractArray{Int},
    r::AbstractArray{PulvisScalar},
    p::AbstractArray{PulvisScalar},
)
    @threads for particleid_i ∈ 1:numparticles
        boundaryid_i = boundaryid[particleid_i]
        r_i = view(r, ((particleid_i - 1) * 3 + 1):(particleid_i * 3))

        p[particleid_i] = functions[boundaryid_i](r_i, time, 0)
    end
    return nothing
end

"""
```julia
prescribeopenboundarystates_dirichlet!(
    time,
    functions,
    normals,
    numparticles,
    boundaryid,
    r,
    v,
)
```

Set values of boundary particles based upon prescribed boundary functions

# Arguments:

  - `time::PulvisScalar`:     current solver time
  - `functions::Array`:       input array of boundary functions
  - `normals::Array`:         input array of boundary normals
  - `numparticles::Int`:      number of Neumann boundary particles
  - `boundaryid::Array{Int}`: input array of particle boundary ids
  - `r::Array{PulvisScalar}`: input array of particle positions
  - `v::Array{PulvisScalar}`: output array of particle velocities

# Returns:

  - nothing
"""
function prescribeopenboundarystates_dirichlet!(
    time::PulvisScalar,
    functions::Array,
    normals::Array,
    numparticles::Int,
    boundaryid::AbstractArray{Int},
    r::AbstractArray{PulvisScalar},
    v::AbstractArray{PulvisScalar},
)
    @threads for particleid_i ∈ 1:numparticles
        boundaryid_i = boundaryid[particleid_i]
        r_i = view(r, ((particleid_i - 1) * 3 + 1):(particleid_i * 3))

        v[((particleid_i - 1) * 3 + 1):(particleid_i * 3)] .=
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
    typeinfo::AbstractArray{TypeInfo},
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
            typeinfo[boundaryindex].numparticles,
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
            typeinfo[boundaryindex].numparticles,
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
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    # parameters
    neumanncount = boundarydata["number of Neumann boundaries"]
    normals = boundarydata["normals"]
    planepoints = boundarydata["plane points"]
    maxinteractiondistance = boundarydata["max interaction distance"]
    initialparticlespacing = boundarydata["initial particle spacing"]
    numparticlesperdirection = Int(round(maxinteractiondistance / initialparticlespacing))
    toleranceopenboundarytofluid = 0.1 * initialparticlespacing

    # state data
    r = getparticlestatedata(statedata, "position")
    boundaryid = getparticlestatedata(statedata, "boundary id")

    # particles to move and remove
    particlestomovetodirichletboundary::Vector{Int} = []
    particlestomovetoneumannboundary::Vector{Int} = []

    # fluid particles to move
    fluidtypeindex = typeinfo[1].name == "fluid, phase 1" ? 1 : nothing
    if fluidtypeindex != nothing
        numparticles = typeinfo[fluidtypeindex].numparticles
        numboundaries = length(normals)

        for particleid_i ∈ 1:numparticles
            for boundaryid_j ∈ 1:numboundaries
                r_i =
                    view(r[fluidtypeindex], ((particleid_i - 1) * 3 + 1):(particleid_i * 3))
                distancefromplane =
                    normals[boundaryid_j][1] * (r_i[1] - planepoints[boundaryid_j][1]) +
                    normals[boundaryid_j][2] * (r_i[2] - planepoints[boundaryid_j][2]) +
                    normals[boundaryid_j][3] * (r_i[3] - planepoints[boundaryid_j][3])
                if distancefromplane > 0.0
                    # TODO - mark boundary id to support multiple open boundaries of a type
                    if boundaryid_j <= neumanncount
                        push!(particlestomovetoneumannboundary, particleid_i)
                    else
                        push!(particlestomovetodirichletboundary, particleid_i)
                    end
                    break
                else
                    continue
                end
            end
        end
    end

    # boundary particles to move
    for boundaryname ∈ ["open boundary, Neumann phase", "open boundary, Dirichlet phase"]
        particlestomovetofluid::Vector{Int} = []
        particlestoremoveboundary::Vector{Int} = []

        boundarytypeindex = findfirst(t -> t.name == boundaryname, typeinfo)
        if boundarytypeindex != nothing
            numparticles = typeinfo[boundarytypeindex].numparticles

            for particleid_i ∈ 1:numparticles
                boundaryid_i = boundaryid[boundarytypeindex][particleid_i]
                r_i = view(
                    r[boundarytypeindex],
                    ((particleid_i - 1) * 3 + 1):(particleid_i * 3),
                )
                distancefromplane =
                    normals[boundaryid_i][1] * (r_i[1] - planepoints[boundaryid_i][1]) +
                    normals[boundaryid_i][2] * (r_i[2] - planepoints[boundaryid_i][2]) +
                    normals[boundaryid_i][3] * (r_i[3] - planepoints[boundaryid_i][3])
                if distancefromplane < -toleranceopenboundarytofluid
                    # change over to fluid phase
                    push!(particlestomovetofluid, particleid_i)
                    r_i .+=
                        numparticlesperdirection *
                        initialparticlespacing *
                        normals[boundaryid_i]
                elseif distancefromplane > maxinteractiondistance
                    push!(particlestoremoveboundary, particleid_i)
                end
            end

            # move boundary particles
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
    end

    # move fluid particles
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
