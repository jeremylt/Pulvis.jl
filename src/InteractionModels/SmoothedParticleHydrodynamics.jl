# ------------------------------------------------------------------------------
# Smoothed Particle Hydrodynamics
# ------------------------------------------------------------------------------

"""
```julia
preevaluatetimestep!(
    bininfo,
    time,
    boundarydata,
    typeinfo,
    stateinfo,
    statedata,
    particleids,
    typeids,
    neighborindexes,
)
```

Prepare for timestep; apply the open boundary conditions, update local particle id and particle type id arrays and the neighbor particle global index array

# Arguments:

  - `bininfo::BinInfo`:            info about background bin layout
  - `time::PulvisScalar`:          current solver time
  - `boundarydata::Dict`:          input/output dictionary of open boundary parameters and functions
  - `typeinfo::Array{TypeInfo}`:   input array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays
  - `particleids::Array{Int}`:     input/output array of local particle ids by type
  - `typeids::Array{Int}`:         input/output array of particle type ids
  - `neighborindexes::Array{Int}`: input/output array of neighbor particle global indexes

# Returns:

  - nothing
"""
function preevaluatetimestep_SPH!(
    bininfo::BinInfo,
    time::PulvisScalar,
    boundarydata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
)
    # Get state data
    boundaryid = getparticlestatedata(statedata, "boundary id")
    r = getparticlestatedata(statedata, "position")
    radius = getparticlestatedata(statedata, "radius")
    v = getparticlestatedata(statedata, "velocity")
    p = getparticlestatedata(statedata, "pressure")

    # Open boundaries
    prescribeopenboundarystates!(time, boundarydata, typeinfo, boundaryid, r, v, p)

    # Build pair list
    buildpairlist!(typeinfo, bininfo, r, radius, particleids, typeids, neighborindexes)
    return nothing
end

"""
```julia
evaluatetimestep!(
    particleids,
    typeids,
    neighborindexes,
    dimension,
    typeinfo,
    stateinfo,
    statedata,
)
```

Evaluate time step; compute density, convert density to pressure, then various forces, acceleration, etc from density and pressure

# Arguments:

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
function evaluatetimestep_SPH!(
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    dimension::Int,
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    # Get state data
    r = getparticlestatedata(statedata, "position")
    radius = getparticlestatedata(statedata, "radius")
    m = getparticlestatedata(statedata, "mass")
    ρ = getparticlestatedata(statedata, "density")
    p = getparticlestatedata(statedata, "pressure")
    p_boundary = getparticlestatedata(statedata, "boundary pressure")
    v = getparticlestatedata(statedata, "velocity")
    a = getparticlestatedata(statedata, "acceleration")
    v_modified = getparticlestatedata(statedata, "modified velocity")
    a_modified = getparticlestatedata(statedata, "modified acceleration")

    # Get material data
    ρ_0 = materialdata["initial density"]
    c = materialdata["speed of sound"]
    refdensityfactor = materialdata["reference density factor"]
    exponent = materialdata["exponent"]
    μ_dynamic = materialdata["dynamic viscosity"]
    μ_bulk = materialdata["bulk viscosity"]

    # Compute density field
    computedensity!(typeinfo, particleids, typeids, neighborindexes, r, radius, m, ρ)

    # Convert from density to pressure
    computepressure!(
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

    # Compute various forces, acceleration, etc from density and pressure
    computeforces!(
        typeinfo,
        particleids,
        typeids,
        neighborindexes,
        ρ_0,
        μ_dynamic,
        μ_bulk,
        dimension,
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
    return nothing
end

"""
```julia
postevaluatetimestep!(boundarydata, typeinfo, stateinfo, statedata)
```

Conclude time step; check boundary phase changes, evaluate peridynamic damage, etc

# Arguments:

  - `boundarydata::Dict`:          input/output dictionary of open boundary parameters and functions
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function postevaluatetimestep_SPH!(
    boundarydata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    # Boundaries
    checkopenboundaryphasechange!(boundarydata, typeinfo, stateinfo, statedata)

    # Standard phase change - TODO
    # evaluatephasechange!(typeinfo, stateinfo, statedata)

    # Peridynamics - TODO
    # evaluatedamage(typeinfo, stateinfo, statedata)
    return nothing
end
