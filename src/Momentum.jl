# ------------------------------------------------------------------------------
# Momentum computation at a single point
# ------------------------------------------------------------------------------

"""
```julia
momentumequationneighbors!(
    shape,
    dimension,
    momentumformulation,
    transportvelocityformulation,
    particleindex,
    particleids,
    typeids,
    neighborindexes,
    ρ_0,
    μ_dynamic,
    μ_bulk,
    p_background,
    r,
    radius,
    m,
    ρ,
    p,
    p_boundary,
    v,
    a,
    v_modified,
    a_modified,
)
```

Sum the momentum contributions to the particle from neighbor particles

# Arguments:

  - `shape::Kernel.Shape`:                                             kernel shape
  - `dimension::Int`:                                                  spatial dimension of the problem
  - `momentumformulation::MomentumFormulation.Type`:                   momentum formulation object
  - `transportvelocityformulation::TransportVelocityFormulation.Type`: transport velocity formulation
  - `particleindex::Int`:                                              global index number of current particle
  - `particleids::Array{Int}`:                                         input array of particle ids by type
  - `neighborindexes::Array{Int}`:                                     input array of neighbor particle global indexes
  - `typeids::Array{Int}`:                                             input array of particle type ids
  - `ρ_0::Array{PulvisScalar}`:                                        input array of initial densities for each particle type
  - `μ_dynamic::Array{PulvisScalar}`:                                  input array of dynamic viscosity for each particle type
  - `μ_bulk::Array{PulvisScalar}`:                                     input array of bulk viscosity for each particle type
  - `p_background::Array{PulvisScalar}`:                               input array of background pressure for each particle type
  - `r::StateData`:                                                    input arrays of particle positions by particle type and id
  - `radius::StateData`:                                               input arrays of particle radi by particle type and id
  - `m::StateData`:                                                    input arrays of particle masses by particle type and id
  - `ρ::StateData`:                                                    input arrays of particle densities by particle type and id
  - `p::StateData`:                                                    input arrays of particle pressures by particle type and id
  - `p_boundary::StateData`:                                           input arrays of particle boundary pressures by particle type and id
  - `v::StateData`:                                                    input arrays of particle velocities by particle type and id
  - `a::StateData`:                                                    output arrays of particle acceleration by particle type and id
  - `v_modified::StateData`:                                           output arrays of modified particle velocities by particle type and id
  - `a_modified::StateData`:                                           output arrays of modified particle acceleration by particle type and id

# Returns:

  - nothing

# Example:

```jldoctest
# setup
particleindex = 1
particleids = [1, 2, 1]
typeids = [1, 1, 2]
neighborindexes = [3, 5, 2, 3]
ρ_0 = [1.0, 3.0]
μ_dynamic = [1.1, 1.2]
μ_bulk = [2.1, 2.2]
p_background = [1.0, 1.0]
r = StateData{2}([[1.0, 1.0, 0.0, 1.1, 1.2, 0.0], [1.3, 1.4, 0.0]])
radius = StateData{2}([[1.0, 1.1], [1.2]])
m = StateData{2}([[42.0, 13.0], [14.0]])
ρ = StateData{2}([[1.0, 2.0], [3.0]])
p = StateData{2}([[1.0, 2.0], [3.0]])
p_boundary = StateData{2}([[0.0, 0.0], [0.0]])
v = StateData{2}([[1.0, 2.0, 0.0, 1.1, 2.1, 0.0], [3.0, 3.1, 0.0]])
a = StateData{2}([[1.0, 2.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
v_modified = StateData{2}([[0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
a_modified = StateData{2}([[0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])

# kernel parameters
dimension = 2
shape = Kernel.CubicSpline

# momentum formulation
momentumformulation = MomentumFormulation.Monagahn
transportvelocityformulation = TransportVelocityFormulation.No

# compute density
Pulvis.momentumequationneighbors!(
    shape,
    dimension,
    momentumformulation,
    transportvelocityformulation,
    particleindex,
    particleids,
    typeids,
    neighborindexes,
    ρ_0,
    μ_dynamic,
    μ_bulk,
    p_background,
    r,
    radius,
    m,
    ρ,
    p,
    p_boundary,
    v,
    a,
    v_modified,
    a_modified,
)

# verify
@assert a[typeids[particleindex]][((particleids[particleindex] - 1) * 3 + 1):(particleids[particleindex] * 3)] ≈
        [919.5214345609768, 1316.9243232702154, 0.0]
neighborindex = neighborindexes[3]
@assert a[typeids[neighborindex]][((particleids[neighborindex] - 1) * 3 + 1):(particleids[neighborindex] * 3)] ≈
        [0.0, 0.0, 0.0]
neighborindex = neighborindexes[4]
@assert a[typeids[neighborindex]][((particleids[neighborindex] - 1) * 3 + 1):(particleids[neighborindex] * 3)] ≈
        [0.0, 0.0, 0.0]

# output

```
"""
function momentumequationneighbors!(
    shape::Kernel.Shape,
    dimension::Int,
    momentumformulation::MomentumFormulation.Type,
    transportvelocityformulation::TransportVelocityFormulation.Type,
    particleindex::Int,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    ρ_0::AbstractArray{PulvisScalar},
    μ_dynamic::AbstractArray{PulvisScalar},
    μ_bulk::AbstractArray{PulvisScalar},
    p_background::AbstractArray{PulvisScalar},
    r::StateData,
    radius::StateData,
    m::StateData,
    ρ::StateData,
    p::StateData,
    p_boundary::StateData,
    v::StateData,
    a::StateData,
    v_modified::StateData,
    a_modified::StateData,
)
    particleid = particleids[particleindex]
    typeid = typeids[particleindex]

    for i ∈ neighborindexes[particleindex]:(neighborindexes[particleindex + 1] - 1)
        neighborindex = neighborindexes[i]
        neighborid = particleids[neighborindex]
        neighbortypeid = typeids[neighborindex]

        r_ij = SVector(
            r[neighbortypeid][(neighborid - 1) * 3 + 1] -
            r[typeid][(particleid - 1) * 3 + 1],
            r[neighbortypeid][(neighborid - 1) * 3 + 2] -
            r[typeid][(particleid - 1) * 3 + 2],
            r[neighbortypeid][(neighborid - 1) * 3 + 3] -
            r[typeid][(particleid - 1) * 3 + 3],
        )
        absdistance = √(r_ij[1]^2 + r_ij[2]^2 + r_ij[3]^2)

        # specific coefficient
        # TODO - for boundary particle need to compute density here or earlier
        dWdr_ij = dwdrij(shape, dimension, absdistance, radius[typeid][particleid])
        ρ_neighbor =
            length(ρ[neighbortypeid]) > 0 ? ρ[neighbortypeid][neighborid] :
            ρ_0[neighbortypeid]

        speccoeff = specificcoefficient(
            momentumformulation,
            ρ[typeid][particleid],
            ρ_neighbor,
            m[typeid][particleid],
            m[neighbortypeid][neighborid],
            dWdr_ij,
        )

        # pressure gradient
        e_ij = (-1.0 / absdistance) * r_ij
        p_neighbor =
            length(p[neighbortypeid]) > 0 ? p[neighbortypeid][neighborid] :
            p_boundary[neighbortypeid][neighborid]

        pressuregradient!(
            momentumformulation,
            ρ[typeid][particleid],
            ρ_neighbor,
            p[typeid][particleid],
            p_neighbor,
            speccoeff,
            e_ij,
            view(a[typeid], ((particleid - 1) * 3 + 1):(particleid * 3)),
        )

        # shear forces
        # TODO - for BCs only with NoSlipBoundaryParticle
        shearforces!(
            momentumformulation,
            ρ[typeid][particleid],
            ρ_neighbor,
            view(v[typeid], ((particleid - 1) * 3 + 1):(particleid * 3)),
            view(v[neighbortypeid], ((neighborid - 1) * 3 + 1):(neighborid * 3)),
            dimension + 2,
            μ_dynamic[typeid],
            μ_dynamic[neighbortypeid],
            μ_bulk[typeid],
            μ_bulk[neighbortypeid],
            absdistance,
            speccoeff,
            e_ij,
            view(a[typeid], ((particleid - 1) * 3 + 1):(particleid * 3)),
        )

        # transport velocity
        if length(a_modified[typeid]) > 0
            if transportvelocityformulation == TransportVelocityFormulation.Standard
                # -- background pressure
                standardbackgroundpressure!(
                    momentumformulation,
                    ρ[typeid][particleid],
                    ρ_neighbor,
                    p_background[typeid],
                    speccoeff,
                    e_ij,
                    view(a_modified[typeid], ((particleid - 1) * 3 + 1):(particleid * 3)),
                )
                # -- convection of momentum with relative velocity
                v_modified_j = nothing
                if length(v_modified[neighbortypeid]) > 0
                    v_modified_j = view(
                        v_modified[typeid],
                        ((particleid - 1) * 3 + 1):(particleid * 3),
                    )
                end

                modifiedvelocitycontribution!(
                    momentumformulation,
                    ρ[typeid][particleid],
                    ρ_neighbor,
                    view(v[typeid], ((particleid - 1) * 3 + 1):(particleid * 3)),
                    view(v[neighbortypeid], ((neighborid - 1) * 3 + 1):(neighborid * 3)),
                    speccoeff,
                    e_ij,
                    view(a_modified[typeid], ((particleid - 1) * 3 + 1):(particleid * 3));
                    v_modified_i = view(
                        v_modified[typeid],
                        ((particleid - 1) * 3 + 1):(particleid * 3),
                    ),
                    v_modified_j = v_modified_j,
                )
            elseif transportvelocityformulation == TransportVelocityFormulation.Generalized
                # -- background pressure
                dwdrij_mod = dwdrij(
                    shape,
                    dimension,
                    absdistance,
                    smoothinglength(shape, dimension, radius[typeid][particleid]),
                )
                p_background_mod = min(10.0 * p[typeid][particleid], p_background[typeid])

                generalizedbackgroundpressure!(
                    momentumformulation,
                    ρ[typeid][particleid],
                    ρ_neighbor,
                    m[typeid][particleid],
                    m[neighbortypeid][neighborid],
                    p_background_mod,
                    dwdrij_mod,
                    e_ij,
                    view(a_modified[typeid], ((particleid - 1) * 3 + 1):(particleid * 3)),
                )
                # -- convection of momentum with relative velocity
                v_modified_j = nothing
                if length(v_modified[neighbortypeid]) > 0
                    v_modified_j = view(
                        v_modified[neighbortypeid],
                        ((neighborid - 1) * 3 + 1):(neighborid * 3),
                    )
                end

                modifiedvelocitycontribution!(
                    momentumformulation,
                    ρ[typeid][particleid],
                    ρ_neighbor,
                    view(v[typeid], ((particleid - 1) * 3 + 1):(particleid * 3)),
                    view(v[neighbortypeid], ((neighborid - 1) * 3 + 1):(neighborid * 3)),
                    speccoeff,
                    e_ij,
                    view(a_modified[typeid], ((particleid - 1) * 3 + 1):(particleid * 3));
                    v_modified_i = view(
                        v_modified[typeid],
                        ((particleid - 1) * 3 + 1):(particleid * 3),
                    ),
                    v_modified_j = v_modified_j,
                )
            end
        end

        # artificial viscosity - TODO
        # only when artificial viscosity > 0
        # only on NoSlipBoundaryParticles

        # TODO - add force to boundary particle
    end
    return nothing
end
