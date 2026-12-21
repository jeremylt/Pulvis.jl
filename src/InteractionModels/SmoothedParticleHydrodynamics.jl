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
  - `timeinfo::TimeInfo`:          time object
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
    timeinfo::TimeInfo,
    boundarydata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
)
    # get state data
    boundaryid = getparticlestatedata(statedata, "boundary id")
    r = getparticlestatedata(statedata, "position")
    radius = getparticlestatedata(statedata, "radius")
    v = getparticlestatedata(statedata, "velocity")
    p = getparticlestatedata(statedata, "pressure")

    # open boundaries
    prescribeopenboundarystates!(
        timeinfo.current,
        boundarydata,
        typeinfo,
        boundaryid,
        r,
        v,
        p,
    )

    # build pair list
    if timeinfo.stepssincepairlistrebuild == 0
        buildpairlist!(typeinfo, bininfo, r, radius, particleids, typeids, neighborindexes)
    end
    return nothing
end

"""
```julia
evaluatetimestep!(
    interactionmodel,
    shape,
    dimension,
    equationofstate,
    momentumformulation,
    transportvelocityformulation,
    particleids,
    typeids,
    neighborindexes,
    typeinfo,
    materialdata,
    stateinfo,
    statedata,
)
```

Evaluate time step; compute density, convert density to pressure, then various forces, acceleration, etc from density and pressure

# Arguments:

  - `interactionmodel::InteractionModel.Type`:                         interaction model type
  - `shape::Kernel.Shape`:                                             kernel shape
  - `dimension::Int`:                                                  spatial dimension of the problem
  - `equationofstate::EquationOfState.Type`:                           equation of state
  - `momentumformulation::MomentumFormulation.Type`:                   momentum formulation
  - `transportvelocityformulation::TransportVelocityFormulation.Type`: transport velocity formulation
  - `particleids::Array{Int}`:                                         input array of local particle ids by type
  - `typeids::Array{Int}`:                                             input array of particle type ids
  - `neighborindexes::Array{Int}`:                                     input array of neighbor particle global indexes
  - `typeinfo::Array{TypeInfo}`:                                       input array of particle type information
  - `materialdata::Dict`:                                              input/output dictionary of material parameter arrays
  - `stateinfo::Array{StateInfo}`:                                     input array of particle state information
  - `statedata::Dict`:                                                 input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function evaluatetimestep_SPH!(
    shape::Kernel.Shape,
    dimension::Int,
    equationofstate::EquationOfState.Type,
    momentumformulation::MomentumFormulation.Type,
    transportvelocityformulation::TransportVelocityFormulation.Type,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    # get state data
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

    # get material data
    ρ_0 = materialdata["initial density"]
    c = materialdata["speed of sound"]
    refdensityfactor = materialdata["reference density factor"]
    exponent = materialdata["exponent"]
    μ_dynamic = materialdata["dynamic viscosity"]
    μ_bulk = materialdata["bulk viscosity"]
    p_background = materialdata["background pressure"]

    # compute density field
    computedensity!(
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

    # convert from density to pressure
    computepressure!(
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

    # compute various forces, acceleration, etc from density and pressure
    computeforces!(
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
    return nothing
end

"""
```julia
postevaluatetimestep!(boundarydata, timeinfo, typeinfo, stateinfo, statedata)
```

Conclude time step; check boundary phase changes, evaluate peridynamic damage, etc

# Arguments:

  - `boundarydata::Dict`:          input/output dictionary of open boundary parameters and functions
  - `timeinfo::TimeInfo`:          time object
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function postevaluatetimestep_SPH!(
    boundarydata::Dict,
    timeinfo::TimeInfo,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    # boundaries
    if timeinfo.checkphasechange
        checkopenboundaryphasechange!(boundarydata, typeinfo, stateinfo, statedata)

        # standard phase change - TODO
        # evaluatephasechange!(typeinfo, stateinfo, statedata)
    end

    # peridynamics - TODO
    # evaluatedamage(typeinfo, stateinfo, statedata)
    return nothing
end
