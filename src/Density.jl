# ------------------------------------------------------------------------------
# Density computation at a single point
# ------------------------------------------------------------------------------

"""
```julia
sumweightedmassself!(shape, dimension, particleid, radius, m, ρ)
```

Compute the density of the particle from the shape function, radius, and mass

# Arguments:

  - `shape::Kernel.Shape`:         kernel shape
  - `dimension::Int`:              spatial dimension of the problem
  - `particleid::Int`:             local id number of current particle
  - `radius::Array{PulvisScalar}`: input array of particle radi
  - `m::Array{PulvisScalar}`:      input array of particle masses
  - `ρ::Array{PulvisScalar}`:      output array of particle densities

# Returns:

  - nothing

# Example:

```jldoctest
# setup
particleid = 1
dimension = 2
radius = StateData{1}([[1.0]])
m = StateData{1}([[42.0]])
ρ = StateData{1}([[0.0]])

# kernel parameters
shape = Kernel.CubicSpline

# compute density
Pulvis.sumweightedmassself!(shape, dimension, particleid, radius[1], m[1], ρ[1])

# verify
@assert ρ[1][particleid] ≈ 76.39437268410974

# output

```
"""
function sumweightedmassself!(
    shape::Kernel.Shape,
    dimension::Int,
    particleid::Int,
    radius::AbstractArray{PulvisScalar},
    m::AbstractArray{PulvisScalar},
    ρ::AbstractArray{PulvisScalar},
)
    ρ[particleid] = w0(shape, dimension, radius[particleid]) * m[particleid]
    return nothing
end

"""
```julia
sumweightedmassneighbors!(
    shape,
    dimension,
    particleindex,
    particleids,
    typeids,
    neighborindexes,
    r,
    radius,
    m,
    ρ,
)
```

Sum the density contributions to the particle from neighbor particles

# Arguments:

  - `shape::Kernel.Shape`:         kernel shape
  - `dimension::Int`:              spatial dimension of the problem
  - `particleindex::Int`:          global index number of current particle
  - `particleids::Array{Int}`:     input array of particle ids by type
  - `typeids::Array{Int}`:         input array of particle type ids
  - `neighborindexes::Array{Int}`: input array of neighbor particle global indexes
  - `r::StateData`:                input arrays of particle positions by particle type and id
  - `radius::StateData`:           input arrays of particle radii by particle type and id
  - `m::StateData`:                input arrays of particle masses by particle type and id
  - `ρ::StateData`:                input/output arrays of particle densities by particle type and id

# Returns:

  - nothing

# Example:

```jldoctest
# setup
particleindex = 1
particleids = [1, 2, 1]
typeids = [1, 1, 2]
neighborindexes = [3, 5, 2, 3]
r = StateData{2}([[1.0, 1.0, 0.0, 1.1, 1.2, 0.0], [1.3, 1.4, 0.0]])
radius = StateData{2}([[1.0, 1.1], [1.2]])
m = StateData{2}([[42.0, 13.0], [14.0]])
ρ = StateData{2}([[1.0, 0.0], [0.0]])

# set shape function
dimension = 2
shape = Kernel.CubicSpline

# compute density
Pulvis.sumweightedmassneighbors!(
    shape,
    dimension,
    particleindex,
    particleids,
    typeids,
    neighborindexes,
    r,
    radius,
    m,
    ρ,
)

# verify
@assert ρ[typeids[particleindex]][particleids[particleindex]] ≈ 78.69934436250794
neighborindex = neighborindexes[3]
@assert ρ[typeids[neighborindex]][particleids[neighborindex]] ≈ 0.0
neighborindex = neighborindexes[4]
@assert ρ[typeids[neighborindex]][particleids[neighborindex]] ≈ 0.0

# output

```
"""
function sumweightedmassneighbors!(
    shape::Kernel.Shape,
    dimension::Int,
    particleindex::Int,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    r::StateData,
    radius::StateData,
    m::StateData,
    ρ::StateData,
)
    particleid = particleids[particleindex]
    typeid = typeids[particleindex]

    # loop over pairs for target particle
    for j ∈ neighborindexes[particleindex]:(neighborindexes[particleindex + 1] - 1)
        neighborindex = neighborindexes[j]
        neighborid = particleids[neighborindex]
        neighbortypeid = typeids[neighborindex]

        # add contribution to target particle from each pair
        absdistance = √(
            (
                r[typeid][(particleid - 1) * 3 + 1] -
                r[neighbortypeid][(neighborid - 1) * 3 + 1]
            )^2 +
            (
                r[typeid][(particleid - 1) * 3 + 2] -
                r[neighbortypeid][(neighborid - 1) * 3 + 2]
            )^2 +
            (
                r[typeid][(particleid - 1) * 3 + 3] -
                r[neighbortypeid][(neighborid - 1) * 3 + 3]
            )^2,
        )
        ρ[typeid][particleid] +=
            w(shape, dimension, absdistance, radius[typeid][particleid]) *
            m[typeid][particleid]
    end
    return nothing
end
