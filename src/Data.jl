# ------------------------------------------------------------------------------
# Particle data
# ------------------------------------------------------------------------------

"""
```julia
addparticletype!(name, typeinfo)
```

Add a particle type name

# Arguments:

  - `name::String`:              name of new particle type
  - `numparticles::Int`:         number of particles by type
  - `typeinfo::Array{TypeInfo}`: input/output array of particle type information

# Returns:

  - nothing

# Example:

```jldoctest
# setup
typeinfo::Array{TypeInfo} = []

# add new type
Pulvis.addparticletype!("foo", 3, typeinfo)

# verify
@assert typeinfo[1].name == "foo"
@assert typeinfo[1].numparticles == 3

# add second type
Pulvis.addparticletype!("bar", 4, typeinfo)

# verify
@assert typeinfo[2].name == "bar"
@assert typeinfo[2].numparticles == 4

# output

```
"""
function addparticletype!(
    name::String,
    numparticles::Int,
    typeinfo::AbstractArray{TypeInfo},
)
    if findfirst(t -> t.name == name, typeinfo) != nothing
        error("Types must have unique names")
    end
    push!(typeinfo, TypeInfo(name, numparticles))
    return nothing
end

"""
```julia
addparticlestate!(name, dimension, type, stateinfo)
```

Add a particle state name and dimension

# Arguments:

  - `name::String`:                name of new particle state
  - `dimension::Int`:              dimension of new particle state
  - `type::Type`:                  type of new particle state
  - `stateinfo::Array{StateInfo}`: input/output array of particle state information

# Returns:

  - nothing

# Example:

```jldoctest
# setup
stateinfo::Array{StateInfo} = []

# add new state
Pulvis.addparticlestate!("baz", 2, PulvisScalar, stateinfo)

# verify
@assert stateinfo[1].name == "baz"
@assert stateinfo[1].dimension == 2
@assert stateinfo[1].type == PulvisScalar

# add second state
Pulvis.addparticlestate!("quux", 3, Int, stateinfo)

# verify
@assert stateinfo[2].name == "quux"
@assert stateinfo[2].dimension == 3
@assert stateinfo[2].type == Int

# output

```
"""
function addparticlestate!(
    name::String,
    dimension::Int,
    type::Type,
    stateinfo::AbstractArray{StateInfo},
)
    if findfirst(s -> s.name == name, stateinfo) != nothing
        error("States must have unique names")
    end
    push!(stateinfo, StateInfo(name, dimension, type))
    return nothing
end

"""
```julia
addparticlestatedata!(typename, typeinfo, statenames, stateinfo, statedata, initialize)
```

Add new particle state arrays for particle type

# Arguments:

  - `typename::String`:            name of particle type to add state data for
  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `statenames::Array{String}`:   input array of names of particle states to add
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays
  - `initialize::Bool`:            flag to initialize state data array, default `true`

# Returns:

  - nothing

# Example:

```jldoctest
# setup
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()

# add new types
Pulvis.addparticletype!("foo", 3, typeinfo)
Pulvis.addparticletype!("bar", 4, typeinfo)

# add new states
Pulvis.addparticlestate!("baz", 2, PulvisScalar, stateinfo)
Pulvis.addparticlestate!("quux", 3, Int, stateinfo)

# add particle state data
# -- add state for second type, allocate memory
Pulvis.addparticlestatedata!("bar", typeinfo, ["baz"], stateinfo, statedata, true)

# verify
@assert length(statedata["baz"]) == 2
# -- note array created for first type but no memory allocated
@assert length(statedata["baz"][1]) == 0
@assert length(statedata["baz"][2]) == 8

# -- add states for first type, don't allocate memory
Pulvis.addparticlestatedata!("foo", typeinfo, ["baz", "quux"], stateinfo, statedata, false)

# verify
@assert length(statedata["baz"]) == 2
@assert length(statedata["baz"][1]) == 0
@assert length(statedata["quux"]) == 2
@assert length(statedata["quux"][1]) == 0
@assert length(statedata["quux"][2]) == 0

# output

```
"""
function addparticlestatedata!(
    typename::String,
    typeinfo::AbstractArray{TypeInfo},
    statenames::AbstractArray{String},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
    initialize::Bool = true,
)
    typelength = length(typeinfo)
    typeindex = findfirst(t -> t.name == typename, typeinfo)
    if typeindex == nothing
        error("Type not known")
    end

    # loop over state names for the type
    for statename ∈ statenames
        hasstate = haskey(statedata, statename)
        statelength = hasstate ? length(statedata[statename]) : 0
        stateindex = findfirst(s -> s.name == statename, stateinfo)
        if stateindex == nothing
            error("State not known")
        end
        statetype = stateinfo[stateindex].type

        # expand data for specific state for current type, as needed
        if typelength > statelength
            newstatedata = []
            resize!(newstatedata, typelength)

            # copy current pointers
            if statelength > 0
                newstatedata[1:statelength] .= statedata[statename]
            end
            # add new empty vectors
            for j ∈ (statelength + 1):typelength
                newstatedata[j] = PulvisVector{statetype}()
            end
            # and copy to execution space
            statedata[statename] = adapt(
                PulvisVector,
                StateData{typelength, PulvisVector{statetype}}(newstatedata),
            )
        end
        # allocate vector only if requested
        if initialize
            resize!(
                statedata[statename][typeindex],
                typeinfo[typeindex].numparticles * stateinfo[stateindex].dimension,
            )
            statedata[statename][typeindex] .= 0
        end
    end
    return nothing
end

"""
```julia
getparticlestatedata(statedata, statename)
```

Get the state data for a specific state

# Arguments:

  - `statedata::Dict`:   input dictionary of particle state data arrays
  - `statename::String`: name of the state data to retrieve

# Returns:

  - `StateData` for the requested state

# Example:

```jldoctest
# setup
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()

# add first type
Pulvis.addparticletype!("foo", 3, typeinfo)

# add new states
Pulvis.addparticlestate!("baz", 2, PulvisScalar, stateinfo)
Pulvis.addparticlestate!("quux", 3, Int, stateinfo)

# add particle state data
# -- add states for first type, don't allocate memory
Pulvis.addparticlestatedata!("foo", typeinfo, ["baz", "quux"], stateinfo, statedata, false)

# add new type
Pulvis.addparticletype!("bar", 4, typeinfo)

# add more particle state data
# -- add state for second type, allocate memory
Pulvis.addparticlestatedata!("bar", typeinfo, ["baz"], stateinfo, statedata, true)

# verify
@assert length(statedata["baz"]) == 2
@assert length(statedata["quux"]) == 1

# get state data
baz = Pulvis.getparticlestatedata(statedata, "baz")
quux = Pulvis.getparticlestatedata(statedata, "quux")
nix = Pulvis.getparticlestatedata(statedata, "nix")

# verify
@assert length(baz) == 2
@assert length(baz[1]) == 0
@assert length(baz[2]) == 8
@assert length(quux) == 1
@assert length(quux[1]) == 0
@assert length(nix) == 0

# output

```
"""
function getparticlestatedata(statedata::Dict, statename::String)
    if haskey(statedata, statename)
        return statedata[statename]
    else
        return StateData{0, PulvisVector{PulvisScalar}}()
    end
end

"""
```julia
squareparticlestatedata!(typeinfo, stateinfo, statedata)
```

Ensure all state data arrays have the same length

# Arguments:

  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing

# Example:

```jldoctest
# setup
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()

# add first type
Pulvis.addparticletype!("foo", 3, typeinfo)

# add new states
Pulvis.addparticlestate!("baz", 2, PulvisScalar, stateinfo)
Pulvis.addparticlestate!("quux", 3, Int, stateinfo)

# add particle state data
# -- add states for first type, don't allocate memory
Pulvis.addparticlestatedata!("foo", typeinfo, ["baz", "quux"], stateinfo, statedata, false)

# add new type
Pulvis.addparticletype!("bar", 4, typeinfo)

# add more particle state data
# -- add state for second type, allocate memory
Pulvis.addparticlestatedata!("bar", typeinfo, ["baz"], stateinfo, statedata, true)

# verify
@assert length(statedata["baz"]) == 2
@assert length(statedata["quux"]) == 1

# square off state arrays
Pulvis.squareparticlestatedata!(typeinfo, stateinfo, statedata)

# verify
@assert length(statedata["baz"]) == 2
@assert length(statedata["quux"]) == 2

# output

```
"""
function squareparticlestatedata!(
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    typelength = length(typeinfo)

    # check all states
    for stateid ∈ 1:length(stateinfo)
        statename = stateinfo[stateid].name
        statetype = stateinfo[stateid].type
        hasstate = haskey(statedata, statename)
        statelength = hasstate ? length(statedata[statename]) : 0

        # square off if the state is missing some types
        if typelength > statelength
            newstatedata = []
            resize!(newstatedata, typelength)

            # copy current pointers
            newstatedata[1:statelength] .= statedata[statename]
            # add new empty vectors
            for j ∈ (statelength + 1):typelength
                newstatedata[j] = PulvisVector{statetype}()
            end
            # and copy to execution space
            statedata[statename] = adapt(
                PulvisVector,
                StateData{typelength, PulvisVector{statetype}}(newstatedata),
            )
        end
    end
    return nothing
end

"""
```julia
addparticles!(typename, numparticles, newdata, typeinfo, stateinfo, statedata)
```

Add new particle state arrays for particle type

# Arguments:

  - `typename::String`:            name of particle type to add particles for
  - `numparticles::Int`:           number of new particles to add
  - `newdata::Dict`:               input dictionary of new particle state data arrays
  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing

# Example:

```jldoctest
# setup
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()

# add particle types
Pulvis.addparticletype!("foo", 3, typeinfo)
Pulvis.addparticletype!("bar", 4, typeinfo)

# add particle states
Pulvis.addparticlestate!("baz", 2, PulvisScalar, stateinfo)
Pulvis.addparticlestate!("quux", 3, Int, stateinfo)

# add particle state data
Pulvis.addparticlestatedata!("foo", typeinfo, ["baz", "quux"], stateinfo, statedata, true)
Pulvis.addparticlestatedata!("bar", typeinfo, ["baz"], stateinfo, statedata, true)

# square off state arrays
Pulvis.squareparticlestatedata!(typeinfo, stateinfo, statedata)

# verify
@assert typeinfo[1].numparticles == 3
@assert length(statedata["baz"][1]) == 6
@assert length(statedata["quux"][1]) == 9

# add particles
newdata = Dict()
newdata["baz"] = 1:2
newdata["quux"] = 1:3
Pulvis.addparticles!("foo", 1, newdata, typeinfo, stateinfo, statedata)

# verify
@assert typeinfo[1].numparticles == 4
@assert length(statedata["baz"][1]) == 8
@assert Vector(statedata["baz"][1])[(end - 1):end] ≈ newdata["baz"]
@assert length(statedata["quux"][1]) == 12
@assert Vector(statedata["quux"][1])[(end - 2):end] ≈ newdata["quux"]

# verify
@assert typeinfo[2].numparticles == 4
@assert length(statedata["baz"][2]) == 8
@assert length(statedata["quux"][2]) == 0

# add more particles
newdata = Dict()
newdata["baz"] = 1:4
Pulvis.addparticles!("bar", 2, newdata, typeinfo, stateinfo, statedata)

# verify
@assert typeinfo[2].numparticles == 6
@assert length(statedata["baz"][2]) == 12
@assert Vector(statedata["baz"][2])[(end - 3):end] ≈ newdata["baz"]
@assert length(statedata["quux"][2]) == 0

# output

```
"""
function addparticles!(
    typename::String,
    numparticles::Int,
    newdata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    typelength = length(typeinfo)
    typeindex = findfirst(t -> t.name == typename, typeinfo)
    if typeindex == nothing
        error("Type not known")
    end

    # loop over all states
    for stateid ∈ 1:length(stateinfo)
        # sanity check
        statename = stateinfo[stateid].name
        statedimension = stateinfo[stateid].dimension
        statetype = stateinfo[stateid].type
        if haskey(newdata, statename) &&
           (length(newdata[statename]) != numparticles * statedimension)
            error("Incorrect number of entries for state $statename")
        end

        # skip if state isn't in data to add
        if !haskey(newdata, statename)
            continue
        end

        # Check if enough space is already allocated
        if !isempty(newdata[statename])
            # add the target particles in the target type
            if length(statedata[statename][typeindex]) <
               ((typeinfo[typeindex].numparticles + numparticles) * statedimension)
                resize!(
                    statedata[statename][typeindex],
                    (typeinfo[typeindex].numparticles + numparticles) * statedimension,
                )
            end
            newstatedata = adapt(PulvisVector{statetype}, newdata[statename])
            statedata[statename][typeindex][(typeinfo[typeindex].numparticles * statedimension + 1):((typeinfo[typeindex].numparticles + numparticles) * statedimension)] .=
                newstatedata
        end
    end
    # finally increase particle count
    typeinfo[typeindex] =
        TypeInfo(typename, typeinfo[typeindex].numparticles + numparticles)
    return nothing
end

"""
```julia
removeparticles!(typename, particleidstoremove, typeinfo, stateinfo, statedata)
```

Remove particles by local id numbers

# Arguments:

  - `typename::String`:                name of particle type to remove particles for
  - `particleidstoremove::Array{Int}`: input array of particle local id numbers for particles to remove
  - `typeinfo::Array{TypeInfo}`:       input array of particle type information
  - `stateinfo::Array{StateInfo}`:     input array of particle state information
  - `statedata::Dict`:                 input/output dictionary of particle state data arrays

# Returns:

  - nothing

# Example:

```jldoctest
# setup
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()

# add particle types
Pulvis.addparticletype!("foo", 3, typeinfo)
Pulvis.addparticletype!("bar", 4, typeinfo)

# add particle states
Pulvis.addparticlestate!("baz", 2, PulvisScalar, stateinfo)
Pulvis.addparticlestate!("quux", 3, Int, stateinfo)

# add particle state data
Pulvis.addparticlestatedata!("foo", typeinfo, ["baz", "quux"], stateinfo, statedata, true)
Pulvis.addparticlestatedata!("bar", typeinfo, ["baz"], stateinfo, statedata, true)

# square off state arrays
Pulvis.squareparticlestatedata!(typeinfo, stateinfo, statedata)

# set state values that are easy to track
statedata["baz"][1] .= 1:6
statedata["baz"][2] .= 1:8
statedata["quux"][1] .= 11:19

# verify
@assert typeinfo[1].numparticles == 3
# note that allocated lengths should not decrease
@assert length(statedata["baz"][1]) == 6
@assert length(statedata["quux"][1]) == 9

# remove particles
Pulvis.removeparticles!("foo", [1, 3], typeinfo, stateinfo, statedata)

# verify
@assert typeinfo[1].numparticles == 1
# note that allocated lengths should not decrease
@assert length(statedata["baz"][1]) == 6
@assert statedata["baz"][1][1:2] == 3:4
@assert length(statedata["quux"][1]) == 9
@assert statedata["quux"][1][1:3] == 14:16

# verify
@assert typeinfo[2].numparticles == 4
# note that allocated lengths should not decrease
@assert length(statedata["baz"][2]) == 8
@assert length(statedata["quux"][2]) == 0

# remove more particles
Pulvis.removeparticles!("bar", [2, 3], typeinfo, stateinfo, statedata)

# verify
@assert typeinfo[2].numparticles == 2
# note that allocated lengths should not decrease
@assert length(statedata["baz"][2]) == 8
@assert statedata["baz"][2][1:4] == [1.0, 2.0, 7.0, 8.0]
@assert length(statedata["quux"][2]) == 0

# output

```
"""
function removeparticles!(
    typename::String,
    particleidstoremove::AbstractArray{Int},
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    if length(particleidstoremove) == 0
        return nothing
    end

    typelength = length(typeinfo)
    typeindex = findfirst(t -> t.name == typename, typeinfo)
    if typeindex == nothing
        error("Type not known")
    end

    # indices to keep
    numparticles = typeinfo[typeindex].numparticles
    numparticlesremaining = numparticles - length(particleidstoremove)
    particleidstoremoveset = Set(particleidstoremove)
    particleidsremaining = [
        particleid for particleid ∈ 1:numparticles if !(particleid ∈ particleidstoremoveset)
    ]
    indices = Dict{Int, Vector{Int}}()
    for stateid ∈ 1:length(stateinfo)
        statedimension = stateinfo[stateid].dimension
        if !haskey(indices, statedimension)
            indices[statedimension] = [
                (i - 1) * statedimension + component for i ∈ particleidsremaining for
                component ∈ 1:statedimension
            ]
        end
    end

    # loop over all states
    for stateid ∈ 1:length(stateinfo)
        # setup
        statename = stateinfo[stateid].name
        statedimension = stateinfo[stateid].dimension

        # drop the target particles in the target type
        if !isempty(statedata[statename][typeindex])
            statedata[statename][typeindex][1:(numparticlesremaining * statedimension)] .=
                statedata[statename][typeindex][indices[statedimension]]
        end
    end

    # finally decrease particle count
    typeinfo[typeindex] = TypeInfo(typeinfo[typeindex].name, numparticlesremaining)

    # cleanup
    empty!(particleidstoremove)
    return nothing
end

"""
```julia
copyparticles!(
    typenamesource,
    typenamedestination,
    particleidstocopy,
    particleidstoremove,
    typeinfo,
    stateinfo,
    particledata,
)
```

Copy particles from one type to another by local id numbers in the source type

# Arguments:

  - `typenamesource::String`:          name of particle type to move particles from
  - `typenamedestination::String`:     name of particle type to move particles to
  - `particleidstocopy::Array{Int}`:   input array of particle source local id numbers for particles to copy
  - `particleidstoremove::Array{Int}`: input/output array of particle local id numbers for particles to remove
  - `typeinfo::Array{TypeInfo}`:       input array of particle type information
  - `stateinfo::Array{StateInfo}`:     input array of particle state information
  - `statedata::Dict`:                 input/output dictionary of particle state data arrays

# Returns:

  - nothing

# Example:

```jldoctest
# setup
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()

# add particle types
Pulvis.addparticletype!("foo", 3, typeinfo)
Pulvis.addparticletype!("bar", 4, typeinfo)

# add particle states
Pulvis.addparticlestate!("baz", 2, PulvisScalar, stateinfo)
Pulvis.addparticlestate!("quux", 3, Int, stateinfo)

# add particle state data
Pulvis.addparticlestatedata!("foo", typeinfo, ["baz", "quux"], stateinfo, statedata, true)
Pulvis.addparticlestatedata!("bar", typeinfo, ["baz", "quux"], stateinfo, statedata, true)

# verify
@assert typeinfo[1].numparticles == 3
# note that allocated lengths should not decrease
@assert length(statedata["baz"][1]) == 6
@assert length(statedata["quux"][1]) == 9

# verify
@assert typeinfo[2].numparticles == 4
# note that allocated lengths should not decrease
@assert length(statedata["baz"][2]) == 8
@assert length(statedata["quux"][2]) == 12

# set state values that are easy to track
statedata["baz"][1] .= 1:6
statedata["quux"][1] .= 11:19
statedata["baz"][2] .= -(1:8)
statedata["quux"][2] .= -(1:12)

# move particles
particlestomove::Vector{Int} = [1, 3]
particlestoremove::Vector{Int} = []
Pulvis.copyparticles!(
    "foo",
    "bar",
    particlestomove,
    particlestoremove,
    typeinfo,
    stateinfo,
    statedata,
)

# verify
@assert particlestomove == []
@assert particlestoremove == [1, 3]

# verify
@assert typeinfo[1].numparticles == 3
# note that allocated lengths should not decrease
@assert length(statedata["baz"][1]) == 6
@assert length(statedata["quux"][1]) == 9

# verify
@assert typeinfo[2].numparticles == 6
# note that allocated lengths should increase
@assert length(statedata["baz"][2]) == 12
@assert Vector(statedata["baz"][2])[1:8] == -(1:8)
@assert Vector(statedata["baz"][2])[9:end] == [1, 2, 5, 6]
@assert length(statedata["quux"][2]) == 18
@assert Vector(statedata["quux"][2])[1:12] == -(1:12)
@assert Vector(statedata["quux"][2])[13:end] == [11, 12, 13, 17, 18, 19]

# remove particles
Pulvis.removeparticles!("foo", particlestoremove, typeinfo, stateinfo, statedata)

# verify
@assert particlestoremove == []

# verify
@assert typeinfo[1].numparticles == 1
# note that allocated lengths should not decrease
@assert length(statedata["baz"][1]) == 6
@assert statedata["baz"][1][1:2] == 3:4
@assert length(statedata["quux"][1]) == 9
@assert statedata["quux"][1][1:3] == 14:16

# verify
@assert typeinfo[2].numparticles == 6
# note that allocated lengths should not decrease
@assert length(statedata["baz"][2]) == 12
@assert Vector(statedata["baz"][2])[1:8] == -(1:8)
@assert Vector(statedata["baz"][2])[9:end] == [1, 2, 5, 6]
@assert length(statedata["quux"][2]) == 18
@assert Vector(statedata["quux"][2])[1:12] == -(1:12)
@assert Vector(statedata["quux"][2])[13:end] == [11, 12, 13, 17, 18, 19]

# output

```
"""
function copyparticles!(
    typenamesource::String,
    typenamedestination::String,
    particleidstocopy::AbstractArray{Int},
    particleidstoremove::AbstractArray{Int},
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    if length(particleidstocopy) == 0
        return nothing
    end

    typelength = length(typeinfo)
    typeindexsource = findfirst(t -> t.name == typenamesource, typeinfo)
    if typeindexsource == nothing
        error("Source type not known")
    end
    typeindexdestination = findfirst(t -> t.name == typenamedestination, typeinfo)
    if typeindexdestination == nothing
        error("Destination type not known")
    end

    # indices to copy
    indices = Dict()
    for stateid ∈ 1:length(stateinfo)
        statedimension = stateinfo[stateid].dimension
        if !haskey(indices, statedimension)
            indices[statedimension] = [
                (i - 1) * statedimension + component for i ∈ particleidstocopy for
                component ∈ 1:statedimension
            ]
        end
    end

    # loop over all states
    numparticlesdestination = typeinfo[typeindexdestination].numparticles
    numparticlestocopy = length(particleidstocopy)
    numparticlesaftercopy = numparticlesdestination + numparticlestocopy
    for stateid ∈ 1:length(stateinfo)
        # setup
        statename = stateinfo[stateid].name
        statedimension = stateinfo[stateid].dimension

        # check size
        if isempty(statedata[statename][typeindexdestination])
            continue
        end

        # resize if needed
        if length(statedata[statename][typeindexdestination]) <
           (numparticlesaftercopy * statedimension)
            resize!(
                statedata[statename][typeindexdestination],
                numparticlesaftercopy * statedimension,
            )
        end
        if statename == "boundary id"
            statedata["boundary id"][typeindexdestination][(numparticlesdestination * statedimension + 1):(numparticlesaftercopy * statedimension)] .=
                statedata["boundary id"][typeindexdestination][max(1, numparticlesdestination)]
        elseif startswith(statename, "modified")
            statedata[statename][typeindexdestination][(numparticlesdestination * statedimension + 1):(numparticlesaftercopy * statedimension)] .=
                0.0
        else
            statedata[statename][typeindexdestination][(numparticlesdestination * statedimension + 1):(numparticlesaftercopy * statedimension)] .=
                statedata[statename][typeindexsource][indices[statedimension]]
        end
    end

    # mark particles to remove
    append!(particleidstoremove, particleidstocopy)

    # finally increase particle count
    typeinfo[typeindexdestination] =
        TypeInfo(typeinfo[typeindexdestination].name, numparticlesaftercopy)

    # cleanup
    empty!(particleidstocopy)
    return nothing
end
