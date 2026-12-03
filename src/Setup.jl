# ------------------------------------------------------------------------------
# Simulation setup
# ------------------------------------------------------------------------------

timeintegratorfourctopulvis = Dict(
    "SemiImplicitEuler" => TimeIntegrator.SemiImplicitEuler,
    "VelocityVerlet" => TimeIntegrator.VelocityVerlet,
)

interactionmodelfourctopulvis =
    Dict("SPH" => InteractionModel.SPH, "DEM" => InteractionModel.DEM)

kerneltypefourctopulvis =
    Dict("CubicSpline" => Kernel.CubicSpline, "QuinticSpline" => Kernel.QuinticSpline)

kerneldimensionfourctopulvis = Dict("Kernel1D" => 1, "Kernel2D" => 2, "Kernel3D" => 3)

equationsofstatefourctopulvis =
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

"""
```julia
setup!(
    particleids,
    typeids,
    neighborindexes,
    bininfo,
    typeinfo,
    stateinfo,
    statedata,
)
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
generateinitialparticles!(
    filepath,
    bininfo,
    timeinfo,
    typeinfo,
    stateinfo,
    statedata,
)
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
    dt = 0.01
    if haskey(data["PARTICLE DYNAMIC"], "TIMESTEP")
        dt = data["PARTICLE DYNAMIC"]["TIMESTEP"]
    end
    finaltime = 1.0
    if haskey(data["PARTICLE DYNAMIC"], "MAXTIME")
        finaltime = data["PARTICLE DYNAMIC"]["MAXTIME"]
    end
    empty!(timeinfo)
    push!(timeinfo, TimeInfo(0, currenttime, dt, finaltime))

    # Time integrator
    timeintegrator = TimeIntegrator.SemiImplicitEuler
    if haskey(data["PARTICLE DYNAMIC"], "DYNAMICTYPE")
        timeintegrator =
            timeintegratorfourctopulvis[data["PARTICLE DYNAMIC"]["DYNAMICTYPE"]]
    end
    settimeintegrator(timeintegrator)

    # Interaction model
    interactionmodel = InteractionModel.SPH
    if haskey(data["PARTICLE DYNAMIC"], "INTERACTION")
        interactionmodel =
            interactionmodelfourctopulvis[data["PARTICLE DYNAMIC"]["INTERACTION"]]
    end
    setinteractionmodel(interactionmodel)

    # Kernel parameters
    kerneltype = Kernel.CubicSpline
    if haskey(data["PARTICLE DYNAMIC/SPH"], "KERNEL")
        kerneltype = kerneltypefourctopulvis[data["PARTICLE DYNAMIC/SPH"]["KERNEL"]]
    end
    setkerneltype(kerneltype)
    global dimension = 1
    if haskey(data["PARTICLE DYNAMIC/SPH"], "KERNEL_SPACE_DIM")
        dimension =
            kerneldimensionfourctopulvis[data["PARTICLE DYNAMIC/SPH"]["KERNEL_SPACE_DIM"]]
    end

    # Equations of state
    equationsofstate = EquationOfState.GenTait
    if haskey(data["PARTICLE DYNAMIC/SPH"], "EQUATIONOFSTATE")
        equationsofstate =
            equationsofstatefourctopulvis[data["PARTICLE DYNAMIC/SPH"]["EQUATIONOFSTATE"]]
    end
    setequationsofstate(equationsofstate)

    # Momentum formulation
    momentumformulation = MomentumFormulation.Adami
    if haskey(data["PARTICLE DYNAMIC/SPH"], "MOMENTUMFORMULATION")
        momentumformulation =
            momentumformulationfourctopulvis[data["PARTICLE DYNAMIC/SPH"]["MOMENTUMFORMULATION"]]
    end
    setmomentumformulation(momentumformulation)

    # Type Info
    typenamesunordered = [
        typenamefourctopulvis[name] for
        name ∈ split(data["PARTICLE DYNAMIC"]["PHASE_TO_MATERIAL_ID"])[1:2:end]
    ]
    typenames = filter!(name -> name ∈ typenamesunordered, copy(typenamesordered))

    empty!(typeinfo)
    for name ∈ typenames
        push!(typeinfo, TypeInfo(name, 0))
    end

    # State info
    # -- default states
    addparticlestate!("position", dimension, stateinfo)
    addparticlestate!("velocity", dimension, stateinfo)
    addparticlestate!("acceleration", dimension, stateinfo)
    addparticlestate!("mass", 1, stateinfo)
    addparticlestate!("radius", 1, stateinfo)
    addparticlestate!("density", 1, stateinfo)
    addparticlestate!("pressure", 1, stateinfo)
    # -- rigid, boundary, and peridyanmics phases
    if "rigid phase" ∈ typenames ||
       "boundary phase" ∈ typenames ||
       "peridynamics phase" ∈ typenames
        addparticlestate!("boundary pressure", 1, stateinfo)
        addparticlestate!("boundary velocity", dimension, stateinfo)
    end
    # -- open boundary phases
    if "open boundary, Neumann phase" ∈ typenames ||
       "open boundary, Dirichlet phase" ∈ typenames
        addparticlestate!("open boundary id", 1, stateinfo)
    end
    # -- Velocity Verlet fields
    if timeintegrator == TimeIntegrator.VelocityVerlet
        addparticlestate!("modified velocity", dimension, stateinfo)
        addparticlestate!("modified acceleration", dimension, stateinfo)
    end
    return nothing
end
