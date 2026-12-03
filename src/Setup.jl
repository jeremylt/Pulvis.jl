# ------------------------------------------------------------------------------
# Simulation setup
# ------------------------------------------------------------------------------

timeintegratorfourctopulvis = Dict(
    "SemiImplicitEuler" => TimeIntegrator.SemiImplicitEuler,
    "VelocityVerlet" => TimeIntegrator.VelocityVerlet,
)

interactionmodelfourctopulvis =
    Dict("SPH" => InteractionModel.SPH, "DEM" => InteractionModel.DEM)

kernelshapefourctopulvis =
    Dict("CubicSpline" => Kernel.CubicSpline, "QuinticSpline" => Kernel.QuinticSpline)

kerneldimensionfourctopulvis = Dict("Kernel1D" => 1, "Kernel2D" => 2, "Kernel3D" => 3)

equationofstatefourctopulvis =
    Dict("GenTait" => EquationOfState.GenTait, "IdealGas" => EquationOfState.IdealGas)

momentumformulationfourctopulvis = Dict(
    "AdamiMomentumFormulation" => MomentumFormulation.Adami,
    "MonaghanMomentumFormulation" => MomentumFormulation.Monagahn,
)

typenamesordered = [
    "fluid, phase 1",
    "fluid, phase 2",
    "open boundary, Neumann phase",
    "open boundary, Dirichlet phase",
    "rigid phase",
    "boundary phase",
    "peridynamics phase",
]

typenamefourctopulvis = Dict(
    "phase1" => "fluid, phase 1",
    "phase2" => "fluid, phase 2",
    "neumannphase" => "open boundary, Neumann phase",
    "dirichletphase" => "open boundary, Dirichlet phase",
    "rigidphase" => "rigid phase",
    "boundaryphase" => "boundary phase",
    "pdphase" => "peridynamics phase",
)

typenamepulvistofourc = Dict(
    "fluid, phase 1" => "phase1",
    "fluid, phase 2" => "phase2",
    "open boundary, Neumann phase" => "neumannphase",
    "open boundary, Dirichlet phase" => "dirichletphase",
    "rigid phase" => "rigidphase",
    "boundary phase" => "boundaryphase",
    "peridynamics phase" => "pdphase",
)

"""
```julia
setup!(particleids, typeids, neighborindexes, bininfo, typeinfo, stateinfo, statedata)
```

Setup simulation data structures

# Arguments:

  - `particleids::Array{Int}`:     input/output array of local particle ids by type
  - `typeids::Array{Int}`:         input/output array of particle type ids
  - `neighborindexes::Array{Int}`: input/output array of neighbor particle global indexes
  - `bininfo::Array{BinInfo}`:     info about background bin layout
  - `timeinfo::Array{TimeInfo}`:   input/output array with time object
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing
"""
function setup!(
    particleids::Array{Int},
    typeids::Array{Int},
    neighborindexes::Array{Int},
    bininfo::Array{BinInfo},
    timeinfo::Array{TimeInfo},
    typeinfo::Array{TypeInfo},
    stateinfo::Array{StateInfo},
    statedata::Dict,
)
    # Setup particles and materials
    if isrestart
        # loadfromrestart(timeinfo, typeinfo, stateinfo, statedata) # TODO
    else
        generateinitialparticles!(bininfo, timeinfo, typeinfo, stateinfo, statedata)
    end

    # Setup time integrator
    setuptimeintegrator!()

    return nothing
end

"""
```julia
generateinitialparticles!(filepath, bininfo, timeinfo, typeinfo, stateinfo, statedata)
```

Read input file and generate initial particles

# Arguments:

  - `filepath::String`:            input yaml filepath
  - `bininfo::Array{BinInfo}`:     info about background bin layout
  - `timeinfo::Array{TimeInfo}`:   input/output array with time object
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Returns:

  - nothing

# Example:

```jldoctest
# setup
bininfo::Array{BinInfo} = []
timeinfo::Array{TimeInfo} = []
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()

# test
Pulvis.generateinitialparticles!(
    joinpath(dirname(dirname(pathof(Pulvis))), "test", "inputs", "particle_sph_2d_openboundary_straight_channel.4C.yml"),
    bininfo,
    timeinfo,
    typeinfo,
    stateinfo,
    statedata,
)

# output

```
"""
function generateinitialparticles!(
    filepath::String,
    bininfo::Array{BinInfo},
    timeinfo::Array{TimeInfo},
    typeinfo::Array{TypeInfo},
    stateinfo::Array{StateInfo},
    statedata::Dict,
)
    # Read yaml
    data = YAML.load_file(filepath)

    # Bin info
    corners =
        [parse(Float64, p) for p ∈ split(data["BINNING STRATEGY"]["DOMAINBOUNDINGBOX"])]
    upper = corners[4:6]
    lower = corners[1:3]
    width = data["BINNING STRATEGY"]["BIN_SIZE_LOWER_BOUND"] * 1.5
    counts = Array{Int}(ceil.((upper - lower) / width))

    empty!(bininfo)
    push!(bininfo, BinInfo(lower, upper, width, counts))

    # Time info
    currenttime = 0
    dt = get(data["PARTICLE DYNAMIC"], "TIMESTEP", 0.01)
    finaltime = get(data["PARTICLE DYNAMIC"], "MAXTIME", 1.0)
    empty!(timeinfo)
    push!(timeinfo, TimeInfo(0, currenttime, dt, finaltime))

    # Time integrator
    timeintegrator = timeintegratorfourctopulvis[get(
        data["PARTICLE DYNAMIC"],
        "DYNAMICTYPE",
        "SemiImplicitEuler",
    )]
    settimeintegrator(timeintegrator)

    # Interaction model
    interactionmodel =
        interactionmodelfourctopulvis[get(data["PARTICLE DYNAMIC"], "INTERACTION", "SPH")]
    setinteractionmodel(interactionmodel)

    # Kernel parameters
    kernelshape =
        kernelshapefourctopulvis[get(data["PARTICLE DYNAMIC/SPH"], "KERNEL", "CubicSpline")]
    setkernelshape(kernelshape)
    global dimension = kerneldimensionfourctopulvis[get(
        data["PARTICLE DYNAMIC/SPH"],
        "KERNEL_SPACE_DIM",
        "Kernel1D",
    )]

    # Equations of state
    equationsofstate = equationofstatefourctopulvis[get(
        data["PARTICLE DYNAMIC/SPH"],
        "EQUATIONOFSTATE",
        "GenTait",
    )]
    setequationsofstate(equationsofstate)

    # Momentum formulation
    momentumformulation = momentumformulationfourctopulvis[get(
        data["PARTICLE DYNAMIC/SPH"],
        "MOMENTUMFORMULATION",
        "AdamiMomentumFormulation",
    )]
    setmomentumformulation(momentumformulation)

    # Type Info
    # -- particle types
    typenamesfourc =
        [name for name ∈ split(data["PARTICLE DYNAMIC"]["PHASE_TO_MATERIAL_ID"])[1:2:end]]
    materialids = [
        parse(Int, id) for
        id ∈ split(data["PARTICLE DYNAMIC"]["PHASE_TO_MATERIAL_ID"])[2:2:end]
    ]
    # -- particle counts
    dataparticles = [split(line) for line ∈ data["PARTICLES"]]
    particlecounts = [count(p -> p[2] == name, dataparticles) for name ∈ typenamesfourc]
    # -- typeinfo
    empty!(typeinfo)
    for typenamepulvis ∈ typenamesordered
        typenamefourc = typenamepulvistofourc[typenamepulvis]
        index = findfirst(t -> t == typenamefourc, typenamesfourc)
        if index != nothing
            push!(typeinfo, TypeInfo(typenamepulvis, particlecounts[index]))
        end
    end
    typenames = [entry.name for entry ∈ typeinfo]

    # State info
    # -- default states
    addparticlestate!("position", 3, stateinfo)
    addparticlestate!("velocity", 3, stateinfo)
    addparticlestate!("acceleration", 3, stateinfo)
    addparticlestate!("mass", 1, stateinfo)
    addparticlestate!("radius", 1, stateinfo)
    addparticlestate!("density", 1, stateinfo)
    addparticlestate!("pressure", 1, stateinfo)
    addparticlestate!("material id", 1, stateinfo)
    # -- rigid, boundary, and peridyanmics phases
    if "rigid phase" ∈ typenames ||
       "boundary phase" ∈ typenames ||
       "peridynamics phase" ∈ typenames
        addparticlestate!("boundary pressure", 1, stateinfo)
        addparticlestate!("boundary velocity", 3, stateinfo)
    end
    # -- open boundary phases
    if "open boundary, Neumann phase" ∈ typenames ||
       "open boundary, Dirichlet phase" ∈ typenames
        addparticlestate!("open boundary id", 1, stateinfo)
    end
    # -- Transport velocity - TODO
    #if timeintegrator == TimeIntegrator.VelocityVerlet
    #    addparticlestate!("modified velocity", 3, stateinfo)
    #    addparticlestate!("modified acceleration", 3, stateinfo)
    #end

    # Particle data
    # -- allocate memory
    for typename ∈ typenames
        addparticlestatedata!(
            typename,
            typeinfo,
            ["position", "velocity", "acceleration", "mass", "radius", "material id"],
            stateinfo,
            statedata,
        )
        if typename ∈ ["boundary phase", "rigid phase", "peridynamics phase"]
            addparticlestatedata!(
                typename,
                typeinfo,
                ["boundary pressure", "boundary velocity"],
                stateinfo,
                statedata,
            )
        else
            addparticlestatedata!(
                typename,
                typeinfo,
                ["density", "pressure"],
                stateinfo,
                statedata,
            )
            if typename ∈ ["open boundary, Neumann phase", "open boundary, Dirichlet phase"]
                addparticlestatedata!(
                    typename,
                    typeinfo,
                    ["open boundary id"],
                    stateinfo,
                    statedata,
                )
            end
        end
    end
    particlesadded = fill!(Vector{Int}(undef, length(typeinfo)), 0)
    typeindexes = Dict()
    for typenamefourc ∈ typenamesfourc
        typenamepulvis = typenamefourctopulvis[typenamefourc]
        typeindexes[typenamefourc] = findfirst(t -> t.name == typenamepulvis, typeinfo)
    end
    neumanncount =
        length(get(data["PARTICLE DYNAMIC/OPEN BOUNDARIES"], "NEUMANN_BOUNDARIES", []))
    # -- read each particle
    for line ∈ dataparticles
        typenamefourc = line[2]
        typeindex = typeindexes[typenamefourc]
        particlesadded[typeindex] += 1
        particleid = particlesadded[typeindex]
        # -- material id
        typeindexfourc = findfirst(t -> t == typenamefourc, typenamesfourc)
        materialid = materialids[typeindexfourc]
        statedata["material id"][typeindex][particleid] = materialid
        materialkey = findfirst(item -> length(item) > 1, data["MATERIALS"][materialid])
        # -- position
        posindex = findfirst(d -> d == "POS", line)
        @assert posindex != nothing "POS is a mandatory field"
        for i ∈ 1:3
            posindex = findfirst(d -> d == "POS", line)
            statedata["position"][typeindex][(particleid-1)*3+i] =
                parse(PulvisScalar, line[posindex+i])
        end
        # -- radius
        radindex = findfirst(d -> d == "RAD", line)
        if radindex != nothing
            statedata["radius"][typeindex][particleid] =
                parse(PulvisScalar, line[radindex+1])
        else
            statedata["radius"][typeindex][particleid] =
                data["MATERIALS"][materialid][materialkey]["INITRADIUS"]
        end
        # -- open boundary id
        boundaryindex = findfirst(d -> d == "BOUNDARYID", line)
        if boundaryindex != nothing
            statedata["open boundary id"][typeindex][particleid] =
                parse(Int, line[boundaryindex+1]) +
                (typenamefourc == "neumannphase" ? 0 : neumanncount)
        end
        # -- init density
        if haskey(data["MATERIALS"][materialid][materialkey], "INITDENSITY") &&
           length(statedata["density"][typeindex]) > 0
            statedata["density"][typeindex][particleid] =
                data["MATERIALS"][materialid][materialkey]["INITDENSITY"]
        end
    end
    # Cleanup
    squareparticlestatedata!(typeinfo, stateinfo, statedata)
    return nothing
end
