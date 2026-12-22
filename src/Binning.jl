# ------------------------------------------------------------------------------
# Binning particles
# ------------------------------------------------------------------------------

bins::Vector{Vector{Int}} = []
binids::Vector{Int} = []

"""
```julia
binidtodimids(bininfo, binid)
```

Convert bin id to x/y/z ids

# Arguments:

  - `bininfo::BinInfo`: info about background bin layout
  - `binid::Int`:       id of bin to get neighbors for

# Returns:

  - (xid, yid, zid) bin location tuple

# Example:

```jldoctest
# setup
lower = [0.0, 0.0, 0.0]
upper = [3.0, 3.0, 3.0]
width = 1.0
counts = Array{Int}(ceil.((upper - lower) / width))
bininfo = BinInfo(lower, upper, width, counts)

# verify
@assert Pulvis.binidtodimids(bininfo, 1) == (1, 1, 1)
@assert Pulvis.binidtodimids(bininfo, 14) == (2, 2, 2)
@assert Pulvis.binidtodimids(bininfo, 27) == (3, 3, 3)

# output

```
"""
function binidtodimids(bininfo::BinInfo, binid::Int)
    xid = mod1(binid, bininfo.counts[1])
    yid = cld(mod1(binid, bininfo.counts[1] * bininfo.counts[2]), bininfo.counts[1])
    zid = cld(binid, (bininfo.counts[1] * bininfo.counts[2]))
    return (xid, yid, zid)
end

"""
```julia
getneighborbinids!(bininfo, binid, neighborbinids)
```

Get ids of neighboring bin based upon binid

# Arguments:

  - `bininfo::BinInfo`:            info about background bin layout
  - `binid::Int`:                  id of bin to get neighbors for
  - `neighborbinids::Vector{Int}`: input/output array of neighbor bin ids

# Returns:

  - nothing

# Example:

```jldoctest
# setup
lower = [0.0, 0.0, 0.0]
upper = [3.0, 3.0, 3.0]
width = 1.0
counts = Array{Int}(ceil.((upper - lower) / width))
bininfo = BinInfo(lower, upper, width, counts)
neighborbinids::Array{Int} = []
resize!(neighborbinids, 28)

# middle
Pulvis.getneighborbinids!(bininfo, 14, neighborbinids)

# verify
@assert neighborbinids[1:27] == 1:27

# low corner
Pulvis.getneighborbinids!(bininfo, 1, neighborbinids)

# verify
@assert neighborbinids[1:9] == [1, 2, 4, 5, 10, 11, 13, 14, -1]

# high corner
Pulvis.getneighborbinids!(bininfo, 27, neighborbinids)

# verify
@assert neighborbinids[1:9] == [14, 15, 17, 18, 23, 24, 26, 27, -1]

# output

```
"""
function getneighborbinids!(bininfo::BinInfo, binid::Int, neighborbinids::Vector{Int})
    # reconstruct x/y/z ids
    (xid, yid, zid) = binidtodimids(bininfo, binid)

    # build neighbor ids
    xrange = max(xid - 1, 1):min(xid + 1, bininfo.counts[1])
    yrange = max(yid - 1, 1):min(yid + 1, bininfo.counts[2])
    zrange = max(zid - 1, 1):min(zid + 1, bininfo.counts[3])

    count = 1
    for k ∈ zrange
        k_offset = (k - 1) * bininfo.counts[1] * bininfo.counts[2]
        for j ∈ yrange
            j_offset = (j - 1) * bininfo.counts[1]
            for i ∈ xrange
                neighborbinids[count] = i + j_offset + k_offset
                count += 1
            end
        end
    end
    neighborbinids[count] = -1
    return nothing
end

"""
```julia
particlepositiontobinid(bininfo, r)
```

Convert particle coordinates to bin id

# Arguments:

  - `bininfo::BinInfo`:       info about background bin layout
  - `r::Array{PulvisScalar}`: input array of particle position

# Returns:

  - bin id

# Example:

```jldoctest
# setup
lower = [0.0, 1.0, 2.0]
upper = [1.0, 3.0, 5.0]
width = 0.3
counts = Array{Int}(ceil.((upper - lower) / width))
bininfo = BinInfo(lower, upper, width, counts)

# particle location
r = [0.75, 3.0, 4.7]

# verify
@assert Pulvis.particlepositiontobinid(bininfo, r) == 279

# output

```
"""
function particlepositiontobinid(bininfo::BinInfo, r::AbstractArray{PulvisScalar})
    binid = max(ceil(Int, (r[1] - bininfo.lower[1]) / bininfo.width), 1)
    binid +=
        max((ceil(Int, (r[2] - bininfo.lower[2]) / bininfo.width) - 1), 0) *
        bininfo.counts[1]
    binid +=
        max((ceil(Int, (r[3] - bininfo.lower[3]) / bininfo.width) - 1), 0) *
        bininfo.counts[1] *
        bininfo.counts[2]
    return binid
end

"""
```julia
particlestobins(bininfo, typeinfo, r, bins, binids)
```

Assign particles to bins

# Arguments:

  - `bininfo::BinInfo`:          info about background bin layout
  - `typeinfo::Array{TypeInfo}`: input array of particle type information
  - `r::StateData`:              input arrays of particle positions by particle type and id
  - `bins::Vector{Vector{Int}}`: input/output arrays of global particle indexes included in each bin
  - `binids::Array{Int}`:        input/output array of bin ids for each particle

# Returns:

  - nothing

# Example:

```jldoctest
# setup
lower = [0.0, 1.0, 2.0]
upper = [1.0, 3.0, 5.0]
width = 1.0
counts = Array{Int}(ceil.((upper - lower) / width))
bininfo = BinInfo(lower, upper, width, counts)
bins::Vector{Vector{Int}} = [[]]
binids::Array{Int} = []
typeinfo::Array{TypeInfo} = []
Pulvis.addparticletype!("foo", 2, typeinfo)
Pulvis.addparticletype!("bar", 1, typeinfo)

# particle locations
r = StateData{2}([[0.0, 1.5, 2.5, 0.0, 1.0, 2.0], [1.0, 3.0, 5.0]])

# assign particles to bins
Pulvis.particlestobins!(bininfo, typeinfo, r, bins, binids)

# verify
@assert bins == [[1, 2], [0], [0], [0], [0], [3]]
@assert binids == [1, 1, 6]

# new particle locations
typeinfo = []
Pulvis.addparticletype!("foo", 3, typeinfo)
Pulvis.addparticletype!("bar", 1, typeinfo)
r = StateData{2}([[0.0, 2.5, 2.5, 0.0, 1.0, 2.0, 0.5, 2.0, 3.5], [1.0, 3.0, 5.0]])

# assign particles to new bins
Pulvis.particlestobins!(bininfo, typeinfo, r, bins, binids)

# verify
@assert bins == [[2, 0], [1], [3], [0], [0], [4]]
@assert binids == [2, 1, 3, 6]

# output

```
"""
function particlestobins!(
    bininfo::BinInfo,
    typeinfo::AbstractArray{TypeInfo},
    r::StateData,
    bins::Vector{Vector{Int}},
    binids::AbstractArray{Int},
)
    # allocate bin vectors, if needed
    totalbins = bininfo.counts[1]
    totalbins *= bininfo.counts[2]
    totalbins *= bininfo.counts[3]
    if length(bins) < totalbins
        for binid ∈ (length(bins) + 1):totalbins
            push!(bins, Vector{Int}([0]))
        end
    end

    # populate bins
    count = 0
    bincounts = zeros(Int, length(bins))
    for typeid ∈ 1:length(typeinfo)
        numparticles = typeinfo[typeid].numparticles
        if length(binids) < numparticles + count
            resize!(binids, numparticles + count)
        end
        for particleid ∈ 1:numparticles
            binid = particlepositiontobinid(
                bininfo,
                view(r[typeid], Int((particleid - 1) * 3 + 1):Int(particleid * 3)),
            )
            if length(bins[binid]) < bincounts[binid] + 1
                resize!(bins[binid], Int(ceil((bincounts[binid] + 1) * 1.2)))
            end
            bins[binid][bincounts[binid] + 1] = particleid + count
            bincounts[binid] += 1
            binids[particleid + count] = binid
        end
        count += numparticles
    end

    # mark bin ends
    if length(binids) > count
        binids[(count + 1)] = 0
    end
    for binid ∈ 1:totalbins
        if length(bins[binid]) > bincounts[binid]
            bins[binid][bincounts[binid] + 1] = 0
        end
    end
    return nothing
end

"""
```julia
typeinfotoids!(numparticles, typeinfo, typeids, particleids)
```

Convert `TypeInfo` array into global arrays of local particle ids by type and particle type ids

# Arguments:

  - `numparticles::Int`:         current total number of particles
  - `typeinfo::Array{TypeInfo}`: input array of particle type information
  - `particleids::Array{Int}`:   output array of local particle ids by type
  - `typeids::Array{Int}`:       output array of particle type ids

# Returns:

  - nothing

# Example:

```jldoctest
# setup
typeinfo::Array{TypeInfo} = []
particleids::AbstractArray{Int} = []
typeids::AbstractArray{Int} = []

# add types
Pulvis.addparticletype!("foo", 3, typeinfo)
Pulvis.addparticletype!("bar", 4, typeinfo)

# convert to id arrays
Pulvis.typeinfotoids!(7, typeinfo, particleids, typeids)

# verify
@assert particleids == [1, 2, 3, 1, 2, 3, 4]
@assert typeids == [1, 1, 1, 2, 2, 2, 2]

# output

```
"""
function typeinfotoids!(
    numparticles::Int,
    typeinfo::AbstractArray{TypeInfo},
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
)
    # resize if needed
    if length(particleids) < numparticles
        resize!(particleids, numparticles)
        resize!(typeids, numparticles)
    end

    # map local and type ids to global arrays
    current = 0
    for typeid ∈ 1:length(typeinfo)
        particleids[(current + 1):(current + typeinfo[typeid].numparticles)] .=
            1:typeinfo[typeid].numparticles
        typeids[(current + 1):(current + typeinfo[typeid].numparticles)] .= typeid
        current += typeinfo[typeid].numparticles
    end
    return nothing
end

"""
```julia
buildpairlist!(typeinfo, bininfo, r, radius, particleids, typeids, neighborindexes)
```

Populate list of particle pairs

# Arguments:

  - `bininfo::BinInfo`:            info about background bin layout
  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `r::StateData`:                input arrays of particle positions by particle type and id
  - `radius::StateData`:           input arrays of particle radii by particle type and id
  - `particleids::Array{Int}`:     output array of local particle ids by type
  - `typeids::Array{Int}`:         output array of particle type ids
  - `neighborindexes::Array{Int}`: output array of neighbor particle global indexes

# Returns:

  - nothing

# Example:

```jldoctest
# setup
typeinfo::Array{TypeInfo} = []
Pulvis.addparticletype!("foo", 3, typeinfo)
Pulvis.addparticletype!("bar", 1, typeinfo)

# bins
lower = [0.0, 1.0, 2.0]
upper = [1.0, 3.0, 5.0]
width = 1.0
counts = Array{Int}(ceil.((upper - lower) / width))
bininfo = BinInfo(lower, upper, width, counts)

# particle data
r = StateData{2}([[0.0, 2.5, 2.5, 0.0, 1.0, 2.0, 0.5, 2.0, 3.5], [1.0, 3.0, 5.0]])
radius = StateData{2}([[2.0, 2.0, 1.5], [2.0]])

# build particle pair lists
particleids::AbstractArray{Int} = []
typeids::AbstractArray{Int} = []
neighborindexes::AbstractArray{Int} = []
Pulvis.buildpairlist!(typeinfo, bininfo, r, radius, particleids, typeids, neighborindexes)

# verify
@assert particleids == [1, 2, 3, 1]
@assert typeids == [1, 1, 1, 2]
#                           --- offsets ---  -- neighbors --
#                                           |  1  |  2  | 4|
@assert neighborindexes[1:10] == [6, 8, 9, 10, 10, 2, 3, 1, 1, 0]

# output

```
"""
function buildpairlist!(
    typeinfo::AbstractArray{TypeInfo},
    bininfo::BinInfo,
    r::StateData,
    radius::StateData,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
)
    # update particle and type ids
    numparticles = 0
    for info ∈ typeinfo
        numparticles += info.numparticles
    end
    typeinfotoids!(numparticles, typeinfo, particleids, typeids)

    # map particles to bins
    particlestobins!(bininfo, typeinfo, r, bins, binids)

    # compute neighbors
    neighborindexessize = length(neighborindexes)
    if length(neighborindexes) < numparticles + 1
        resize!(neighborindexes, numparticles + 1 + numparticles * length(bins[1]) * 3^3)
    end
    neighborindexessize = length(neighborindexes)
    neighborbinids::Array{Int} = []
    resize!(neighborbinids, 3^3 + 1)

    # loop over global particle ids
    current = numparticles + 2
    for particleindex ∈ 1:numparticles
        # mark starting index
        neighborindexes[particleindex] = current

        # particle location
        typeid = typeids[particleindex]
        particleid = particleids[particleindex]
        if particleid == 0
            continue
        end
        r_i = view(r[typeid], ((particleid - 1) * 3 + 1):(particleid * 3))

        # interaction radius
        radius_i = radius[typeid][particleid]
        radius_i_2 = radius_i^2

        # check each neighbor bin
        binid = binids[particleindex]
        getneighborbinids!(bininfo, binid, neighborbinids)
        for neighborbin ∈ neighborbinids
            if neighborbin == -1
                break
            end

            # check each neighbor in bin
            for neighborindex ∈ bins[neighborbin]
                if neighborindex == particleindex
                    continue
                elseif neighborindex == 0
                    break
                end

                # neighbor location
                neighbortypeid = typeids[neighborindex]
                neighborid = particleids[neighborindex]
                r_j = view(r[neighbortypeid], ((neighborid - 1) * 3 + 1):(neighborid * 3))
                absdistance_2 =
                    ((r_i[1] - r_j[1])^2 + (r_i[2] - r_j[2])^2 + (r_i[3] - r_j[3])^2)
                if absdistance_2 <= radius_i_2 &&
                   absdistance_2 <= radius[neighbortypeid][neighborid]^2
                    if neighborindexessize < current
                        resize!(neighborindexes, Int(ceil(neighborindexessize * 1.2)))
                        neighborindexessize = length(neighborindexes)
                    end
                    neighborindexes[current] = neighborindex
                    current += 1
                end
            end
        end
    end
    neighborindexes[numparticles + 1] = current
    neighborindexes[current] = 0
    return nothing
end
