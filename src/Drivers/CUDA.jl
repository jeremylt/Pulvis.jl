# ------------------------------------------------------------------------------
# Density
# ------------------------------------------------------------------------------

"""
```julia
computedensity_particle!(
    numparticles,
    shape,
    dimension,
    particleids,
    typeids,
    neighborindexes,
    r,
    radius,
    m,
    ρ,
)
```

Compute the density of a single particle on a single GPU thread

# Arguments:

  - `numparticles::Int`:           number of fluid particles
  - `shape::Kernel.Shape`:         kernel shape
  - `dimension::Int`:              spatial dimension of the problem
  - `particleids::Array{Int}`:     input array of local particle ids by type
  - `typeids::Array{Int}`:         input array of particle type ids
  - `neighborindexes::Array{Int}`: input array of neighbor particle global indexes
  - `r::StateData`:                input arrays of particle positions by particle type and id
  - `radius::StateData`:           input arrays of particle radii by particle type and id
  - `m::StateData`:                input arrays of particle masses by particle type and id
  - `ρ::StateData`:                output arrays of particle densities by particle type and id

# Returns:

  - nothing
"""
function computedensity_particle!(
    numparticles::Int,
    shape::Kernel.Shape,
    dimension::Int,
    particleids::AbstractArray,
    typeids::AbstractArray,
    neighborindexes::AbstractArray,
    r::StateData,
    radius::StateData,
    m::StateData,
    ρ::StateData,
)
    i = Int((blockIdx().x - 1) * blockDim().x + threadIdx().x)

    if i <= numparticles
        particleids = CUDA.Const(particleids)
        typeids = CUDA.Const(typeids)
        neighborindexes = CUDA.Const(neighborindexes)
        r = map(CUDA.Const, r)
        radius = map(CUDA.Const, radius)
        m = map(CUDA.Const, m)

        particleid = particleids[i]
        typeid = typeids[i]

        sumweightedmassself!(
            shape,
            dimension,
            particleid,
            radius[typeid],
            m[typeid],
            ρ[typeid],
        )
        sumweightedmassneighbors!(
            shape,
            dimension,
            i,
            particleids,
            typeids,
            neighborindexes,
            r,
            radius,
            m,
            ρ,
        )
    end
    return nothing
end

"""
```julia
computedensity_cuda!(
    shape,
    dimension,
    typeinfo,
    particleids,
    typeids,
    neighborindexes,
    r,
    radius,
    m,
    ρ,
)
```

Compute the density of all particles on the GPU

# Arguments:

  - `shape::Kernel.Shape`:         kernel shape
  - `dimension::Int`:              spatial dimension of the problem
  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `particleids::Array{Int}`:     input array of local particle ids by type
  - `typeids::Array{Int}`:         input array of particle type ids
  - `neighborindexes::Array{Int}`: input array of neighbor particle global indexes
  - `r::StateData`:                input arrays of particle positions by particle type and id
  - `radius::StateData`:           input arrays of particle radii by particle type and id
  - `m::StateData`:                input arrays of particle masses by particle type and id
  - `ρ::StateData`:                output arrays of particle densities by particle type and id

# Returns:

  - nothing
"""
function computedensity_cuda!(
    shape::Kernel.Shape,
    dimension::Int,
    typeinfo::AbstractArray{TypeInfo},
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    r::StateData,
    radius::StateData,
    m::StateData,
    ρ::StateData,
)
    # count pure fluid particles
    # note - phase 1 is always index 1, phase 2 (if present) is always index 2
    numpurefluidparticles = 0
    if typeinfo[1].name == "fluid, phase 1"
        numpurefluidparticles += typeinfo[1].numparticles
    end
    if typeinfo[2].name == "fluid, phase 2"
        numpurefluidparticles += typeinfo[2].numparticles
    end

    # configure kernel
    kernel = @cuda name="compute_density" launch=false computedensity_particle!(
        numpurefluidparticles,
        shape,
        dimension,
        particleids,
        typeids,
        neighborindexes,
        r,
        radius,
        m,
        ρ,
    )
    config = launch_configuration(kernel.fun)
    threads = min(numpurefluidparticles, config.threads)
    blocks = cld(numpurefluidparticles, threads)
    # and launch
    kernel(
        numpurefluidparticles,
        shape,
        dimension,
        particleids,
        typeids,
        neighborindexes,
        r,
        radius,
        m,
        ρ;
        threads = threads,
        blocks = blocks,
    )
    return nothing
end

# ------------------------------------------------------------------------------
# Pressure
# ------------------------------------------------------------------------------

"""
```julia
computepressure_particle!(
    numparticles,
    equationofstate,
    particleids,
    typeids,
    ρ,
    ρ_0,
    c,
    refdensityfactor,
    exponent,
    p,
)
```

Compute the pressure for single particle on a single GPU thread

# Arguments:

  - `numparticles::Int`:                     number of fluid particles
  - `equationofstate::EquationOfState.Type`: equation of state
  - `particleids::Array`:                    input array of local particle ids by type
  - `typeids::Array`:                        input array of particle type ids
  - `ρ::StateData`:                          input arrays of particle densities by particle type and id
  - `ρ_0::Array`:                            input array of initial densities by particle type
  - `c::Array{PulvisScalar}`:                speed of sound
  - `refdensityfactor::Array{PulvisScalar}`: input array of reference density factors by particle type
  - `exponent::Array`:                       input array of exponent by particle type
  - `p::StateData`:                          output arrays of particle pressures by particle type and id

# Returns:

  - nothing
"""
function computepressure_particle!(
    numparticles::Int,
    equationofstate::EquationOfState.Type,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    ρ::StateData,
    ρ_0::AbstractArray{PulvisScalar},
    c::AbstractArray{PulvisScalar},
    refdensityfactor::AbstractArray{PulvisScalar},
    exponent::AbstractArray{Int},
    p::StateData,
)
    i = Int((blockIdx().x - 1) * blockDim().x + threadIdx().x)

    if i <= numparticles
        particleids = CUDA.Const(particleids)
        typeids = CUDA.Const(typeids)
        ρ = map(CUDA.Const, ρ)
        ρ_0 = CUDA.Const(ρ_0)
        c = CUDA.Const(c)
        refdensityfactor = CUDA.Const(refdensityfactor)
        exponent = CUDA.Const(exponent)

        particleid = particleids[i]
        typeid = typeids[i]

        p[typeid][particleid] = densitytopressure(
            equationofstate,
            ρ[typeid][particleid],
            ρ_0[typeid],
            c[typeid],
            refdensityfactor[typeid],
            exponent[typeid],
        )
    end
    return nothing
end

"""
```julia
computepressure_cuda!(
    equationofstate,
    typeinfo,
    particleids,
    typeids,
    ρ,
    ρ_0,
    c,
    refdensityfactor,
    exponent,
    p,
)
```

Compute the pressure for all particles on the GPU

# Arguments:

  - `equationofstate::EquationOfState.Type`: equation of state
  - `typeinfo::Array{TypeInfo}`:             input array of particle type information
  - `particleids::Array{Int}`:               input array of local particle ids by type
  - `typeids::Array{Int}`:                   input array of particle type ids
  - `ρ::StateData`:                          input arrays of particle densities by particle type and id
  - `ρ_0::Array{PulvisScalar}`:              input array of initial densities by particle type
  - `c::Array{PulvisScalar}`:                speed of sound
  - `refdensityfactor::Array{PulvisScalar}`: input array of reference density factors by particle type
  - `exponent::Array{Int}`:                  input array of exponent by particle type
  - `p::StateData`:                          output arrays of particle pressures by particle type and id

# Returns:

  - nothing
"""
function computepressure_cuda!(
    equationofstate::EquationOfState.Type,
    typeinfo::AbstractArray{TypeInfo},
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    ρ::StateData,
    ρ_0::AbstractArray{PulvisScalar},
    c::AbstractArray{PulvisScalar},
    refdensityfactor::AbstractArray{PulvisScalar},
    exponent::AbstractArray{Int},
    p::StateData,
)
    # count pure fluid particles
    # note - phase 1 is always index 1, phase 2 (if present) is always index 2
    numpurefluidparticles = 0
    if typeinfo[1].name == "fluid, phase 1"
        numpurefluidparticles += typeinfo[1].numparticles
    end
    if typeinfo[2].name == "fluid, phase 2"
        numpurefluidparticles += typeinfo[2].numparticles
    end

    # configure kernel
    kernel = @cuda name="compute_pressure" launch=false computepressure_particle!(
        numpurefluidparticles,
        equationofstate,
        particleids,
        typeids,
        ρ,
        ρ_0,
        c,
        refdensityfactor,
        exponent,
        p,
    )
    config = launch_configuration(kernel.fun)
    threads = min(numpurefluidparticles, config.threads)
    blocks = cld(numpurefluidparticles, threads)
    # and launch
    kernel(
        numpurefluidparticles,
        equationofstate,
        particleids,
        typeids,
        ρ,
        ρ_0,
        c,
        refdensityfactor,
        exponent,
        p;
        threads = threads,
        blocks = blocks,
    )
    return nothing
end

# ------------------------------------------------------------------------------
# Momentum and forces
# ------------------------------------------------------------------------------

"""
```julia
computeforces_particle!(
    numparticles,
    shape,
    dimension,
    momentumformulation,
    transportvelocityformulation,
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

Compute the forces for a single particle on a single GPU thread

# Arguments:

  - `numparticles::Int`:                                               number of fluid particles
  - `shape::Kernel.Shape`:                                             kernel shape
  - `dimension::Int`:                                                  spatial dimension of the problem
  - `momentumformulation::MomentumFormulation.Type`:                   momentum formulation
  - `transportvelocityformulation::TransportVelocityFormulation.Type`: transport velocity formulation
  - `particleids::Array{Int}`:                                         input array of local particle ids by type
  - `typeids::Array{Int}`:                                             input array of particle type ids
  - `neighborindexes::Array{Int}`:                                     input array of neighbor particle global indexes
  - `ρ_0::Array{PulvisScalar}`:                                        input array of initial densities by particle type
  - `μ_dynamic::Array{PulvisScalar}`:                                  input array of dynamic viscosity by particle type
  - `μ_bulk::Array{PulvisScalar}`:                                     input array of bulk viscosity by particle type
  - `p_background::Array{PulvisScalar}`:                               input array of background pressure by particle type
  - `r::StateData`:                                                    input arrays of particle positions by particle type and id
  - `radius::StateData`:                                               input arrays of particle radii by particle type and id
  - `m::StateData`:                                                    input arrays of particle masses by particle type and id
  - `ρ::StateData`:                                                    input arrays of particle densities by particle type and id
  - `p::StateData`:                                                    input arrays of particle pressures by particle type and id
  - `p_boundary::StateData`:                                           input arrays of particle boundary pressures by particle type and id
  - `v::StateData`:                                                    input arrays of particle velocities by particle type and id
  - `a::StateData`:                                                    output arrays of particle acceleration by particle type and id
  - `v_modified::StateData`:                                           input arrays of modified particle velocities by particle type and id
  - `a_modified::StateData`:                                           output arrays of modified particle acceleration by particle type and id

# Returns:

  - nothing
"""
function computeforces_particle!(
    numparticles::Int,
    shape::Kernel.Shape,
    dimension::Int,
    momentumformulation::MomentumFormulation.Type,
    transportvelocityformulation::TransportVelocityFormulation.Type,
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
    i = Int((blockIdx().x - 1) * blockDim().x + threadIdx().x)

    if i <= numparticles
        particleids = CUDA.Const(particleids)
        typeids = CUDA.Const(typeids)
        neighborindexes = CUDA.Const(neighborindexes)
        ρ_0 = CUDA.Const(ρ_0)
        μ_dynamic = CUDA.Const(μ_dynamic)
        μ_bulk = CUDA.Const(μ_bulk)
        p_background = CUDA.Const(p_background)
        r = map(CUDA.Const, r)
        radius = map(CUDA.Const, radius)
        m = map(CUDA.Const, m)
        ρ = map(CUDA.Const, ρ)
        p = map(CUDA.Const, p)
        p_boundary = map(CUDA.Const, p_boundary)
        v = map(CUDA.Const, v)
        v_modified = map(CUDA.Const, v_modified)

        momentumequationneighbors!(
            shape,
            dimension,
            momentumformulation,
            transportvelocityformulation,
            i,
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
    end
    return nothing
end

"""
```julia
computeforces_cuda!(
    shape,
    dimension,
    momentumformulation,
    transportvelocityformulation,
    typeinfo,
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

Compute the forces for all particles on the GPU

# Arguments:

  - `shape::Kernel.Shape`:                                             kernel shape
  - `dimension::Int`:                                                  spatial dimension of the problem
  - `momentumformulation::MomentumFormulation.Type`:                   momentum formulation object
  - `transportvelocityformulation::TransportVelocityFormulation.Type`: transport velocity formulation
  - `typeinfo::Array{TypeInfo}`:                                       input array of particle type information
  - `particleids::Array{Int}`:                                         input array of local particle ids by type
  - `typeids::Array{Int}`:                                             input array of particle type ids
  - `neighborindexes::Array{Int}`:                                     input array of neighbor particle global indexes
  - `ρ_0::Array{PulvisScalar}`:                                        input array of initial densities by particle type
  - `μ_dynamic::Array{PulvisScalar}`:                                  input array of dynamic viscosity by particle type
  - `μ_bulk::Array{PulvisScalar}`:                                     input array of bulk viscosity by particle type
  - `p_background::Array{PulvisScalar}`:                               input array of background pressure by particle type
  - `r::StateData`:                                                    input arrays of particle positions by particle type and id
  - `radius::StateData`:                                               input arrays of particle radii by particle type and id
  - `m::StateData`:                                                    input arrays of particle masses by particle type and id
  - `ρ::StateData`:                                                    input arrays of particle densities by particle type and id
  - `p::StateData`:                                                    input arrays of particle pressures by particle type and id
  - `p_boundary::StateData`:                                           input arrays of particle boundary pressures by particle type and id
  - `v::StateData`:                                                    input arrays of particle velocities by particle type and id
  - `a::StateData`:                                                    output arrays of particle acceleration by particle type and id
  - `v_modified::StateData`:                                           input arrays of modified particle velocities by particle type and id
  - `a_modified::StateData`:                                           output arrays of modified particle acceleration by particle type and id

# Returns:

  - nothing
"""
function computeforces_cuda!(
    shape::Kernel.Shape,
    dimension::Int,
    momentumformulation::MomentumFormulation.Type,
    transportvelocityformulation::TransportVelocityFormulation.Type,
    typeinfo::AbstractArray{TypeInfo},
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
    # count fluid particles
    # note - phase 1 is always index 1, phase 2 (if present) is always index 2
    numfluidparticles = 0
    if typeinfo[1].name == "fluid, phase 1"
        numfluidparticles += typeinfo[1].numparticles
    end
    if typeinfo[2].name == "fluid, phase 2"
        numfluidparticles += typeinfo[2].numparticles
    end
    boundaryindex = findfirst(t -> t.name == "open boundary, Neumann phase", typeinfo)
    if boundaryindex != nothing
        numfluidparticles += typeinfo[boundaryindex].numparticles
    end

    # configure kernel
    kernel = @cuda name="compute_forces" launch=false computeforces_particle!(
        numfluidparticles,
        shape,
        dimension,
        momentumformulation,
        transportvelocityformulation,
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
    config = launch_configuration(kernel.fun)
    threads = min(numfluidparticles, config.threads)
    blocks = cld(numfluidparticles, threads)
    # and launch
    kernel(
        numfluidparticles,
        shape,
        dimension,
        momentumformulation,
        transportvelocityformulation,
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
        a_modified;
        threads = threads,
        blocks = blocks,
    )
    return nothing
end
