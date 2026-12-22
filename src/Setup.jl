# ------------------------------------------------------------------------------
# Simulation setup
# ------------------------------------------------------------------------------

kernelshapefourctopulvis =
    Dict("CubicSpline" => Kernel.CubicSpline, "QuinticSpline" => Kernel.QuinticSpline)

kerneldimensionfourctopulvis = Dict("Kernel1D" => 1, "Kernel2D" => 2, "Kernel3D" => 3)

equationofstatefourctopulvis =
    Dict("GenTait" => EquationOfState.GenTait, "IdealGas" => EquationOfState.IdealGas)

momentumformulationfourctopulvis = Dict(
    "AdamiMomentumFormulation" => MomentumFormulation.Adami,
    "MonaghanMomentumFormulation" => MomentumFormulation.Monagahn,
)

transportvelocityformulationfourctopulvis = Dict(
    "NoTransportVelocity" => TransportVelocityFormulation.No,
    "StandardTransportVelocity" => TransportVelocityFormulation.Standard,
    "GeneralizedTransportVelocity" => TransportVelocityFormulation.Generalized,
)

interactionmodelfourctopulvis =
    Dict("SPH" => InteractionModel.SPH, "DEM" => InteractionModel.DEM)

timeintegratorfourctopulvis = Dict(
    "SemiImplicitEuler" => TimeIntegrator.SemiImplicitEuler,
    "VelocityVerlet" => TimeIntegrator.VelocityVerlet,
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
pulvissetup!(
    filepath,
    bininfo,
    timeinfo,
    boundarydata,
    typeinfo,
    materialdata,
    stateinfo,
    statedata;
    isrestart,
    usedevice,
)
```

Setup simulation data structures

# Arguments:

  - `filepath::String`:            input yaml filepath
  - `bininfo::Array{BinInfo}`:     info about background bin layout
  - `timeinfo::Array{TimeInfo}`:   input/output array with time object
  - `boundarydata::Dict`:          input/output dictionary of open boundary parameters and functions
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `materialdata::Dict`:          input/output dictionary of material parameter arrays
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Keyword Arguments:

  - `isrestart::Bool`:             boolean flag for restart, default `false`
  - `usedevice::Bool`:             boolean flag to compute on device, default `true`

# Returns:

  - nothing

```jldoctest
# setup
bininfo::Array{BinInfo} = []
timeinfo::Array{TimeInfo} = []
boundarydata = Dict()
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()
materialdata = Dict()

# test
pulvissetup!(
    joinpath(
        dirname(dirname(pathof(Pulvis))),
        "examples",
        "inputs",
        "particle_sph_2d_openboundary_straight_channel.4C.yml",
    ),
    bininfo,
    timeinfo,
    boundarydata,
    typeinfo,
    materialdata,
    stateinfo,
    statedata,
)

# output

Pulvis.PulvisSettings(Pulvis.Kernel.QuinticSpline, 2, Pulvis.EquationOfState.GenTait, Pulvis.MomentumFormulation.Adami, Pulvis.TransportVelocityFormulation.Standard, Pulvis.InteractionModel.SPH, Pulvis.TimeIntegrator.VelocityVerlet, true)

```
"""
function setup!(
    filepath::String,
    bininfo::AbstractArray{BinInfo},
    timeinfo::AbstractArray{TimeInfo},
    boundarydata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict;
    isrestart::Bool = false,
    usedevice::Bool = true,
)
    # setup particles and materials
    if isrestart
        # loadfromrestart(timeinfo, typeinfo, stateinfo, statedata) # TODO
        error("Loading from a restart file is not yet supported")
    else
        generateinitialparticles!(
            filepath,
            bininfo,
            timeinfo,
            boundarydata,
            typeinfo,
            materialdata,
            stateinfo,
            statedata;
            usedevice = usedevice,
        )
    end

    # setup time integrator
    setuptimeintegrator!(settings.timeintegrator, statedata)
    return settings
end

"""
```julia
generateinitialparticles!(
    filepath,
    bininfo,
    timeinfo,
    boundarydata,
    typeinfo,
    materialdata,
    stateinfo,
    statedata;
    usedevice,
)
```

Read input file and generate initial particles

# Arguments:

  - `filepath::String`:            input yaml filepath
  - `bininfo::Array{BinInfo}`:     info about background bin layout
  - `timeinfo::Array{TimeInfo}`:   input/output array with time object
  - `boundarydata::Dict`:          input/output dictionary of open boundary parameters and functions
  - `typeinfo::Array{TypeInfo}`:   input/output array of particle type information
  - `materialdata::Dict`:          input/output dictionary of material parameter arrays
  - `stateinfo::Array{StateInfo}`: input array of particle state information
  - `statedata::Dict`:             input/output dictionary of particle state data arrays

# Keyword Arguments:

  - `usedevice::Bool`:             boolean flag to compute on device, default `true`

# Returns:

  - `PulvisSettings` object

# Example:

```jldoctest
# setup
bininfo::Array{BinInfo} = []
timeinfo::Array{TimeInfo} = []
boundarydata = Dict()
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()
materialdata = Dict()

# test
Pulvis.generateinitialparticles!(
    joinpath(
        dirname(dirname(pathof(Pulvis))),
        "examples",
        "inputs",
        "particle_sph_2d_openboundary_straight_channel.4C.yml",
    ),
    bininfo,
    timeinfo,
    boundarydata,
    typeinfo,
    materialdata,
    stateinfo,
    statedata,
)

# verify
# -- bins
(; lower, upper, width, counts) = bininfo[1]
@assert upper == [0.15, 0.1, 0.025]
@assert lower == [-0.15, -0.1, -0.025]
@assert width ≈ 0.0525
@assert counts == [6, 4, 1]

# -- time
(; current, dt, final, step, stepssincepairlistrebuild, v_max) = timeinfo[1]
@assert step == 0
@assert current == 0.0
@assert dt ≈ 0.01
@assert final ≈ 50.0
@assert stepssincepairlistrebuild == -1
@assert v_max ≈ 0.0

# -- boundary data
@assert length(boundarydata) == 6
@assert boundarydata["number of Neumann boundaries"] == 1
@assert boundarydata["normals"] == [[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]]
@assert boundarydata["plane points"] == [[0.1, 0.0, 0.0], [-0.1, 0.0, 0.0]]

# -- type info
numtypes = length(typeinfo)
@assert numtypes == 4
@assert typeinfo[1].name == "fluid, phase 1" && typeinfo[1].numparticles == 200
@assert typeinfo[2].name == "open boundary, Neumann phase" && typeinfo[2].numparticles == 30
@assert typeinfo[3].name == "open boundary, Dirichlet phase" &&
        typeinfo[3].numparticles == 30
@assert typeinfo[4].name == "boundary phase" && typeinfo[4].numparticles == 260

# -- material data
@assert length(materialdata) == 10
@assert materialdata["bulk modulus"] == [1.0, 1.0, 1.0, 0.0]
@assert materialdata["speed of sound"] == [1.0, 1.0, 1.0, 0.0]

# -- state info
numstates = length(stateinfo)
@assert numstates == 12
@assert stateinfo[1].name == "position" &&
        stateinfo[1].dimension == 3 &&
        stateinfo[1].type == PulvisScalar
@assert stateinfo[10].name == "boundary id" &&
        stateinfo[10].dimension == 1 &&
        stateinfo[10].type == Int

# -- state data
@assert length(statedata) == numstates
for key ∈ keys(statedata)
    @assert length(statedata[key]) == numtypes
end
@assert length(statedata["position"][1]) ==
        typeinfo[1].numparticles * stateinfo[1].dimension
@assert length(statedata["boundary id"][1]) == 0
@assert length(statedata["boundary id"][2]) ==
        typeinfo[2].numparticles * stateinfo[10].dimension

# output

```
"""
function generateinitialparticles!(
    filepath::String,
    bininfo::AbstractArray{BinInfo},
    timeinfo::AbstractArray{TimeInfo},
    boundarydata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict;
    usedevice::Bool = true,
)
    # read yaml
    data = YAML.load_file(filepath)

    # kernel parameters
    kernelshape =
        kernelshapefourctopulvis[get(data["PARTICLE DYNAMIC/SPH"], "KERNEL", "CubicSpline")]
    dimension = kerneldimensionfourctopulvis[get(
        data["PARTICLE DYNAMIC/SPH"],
        "KERNEL_SPACE_DIM",
        "Kernel1D",
    )]

    # equation of state
    equationofstate = equationofstatefourctopulvis[get(
        data["PARTICLE DYNAMIC/SPH"],
        "EQUATIONOFSTATE",
        "GenTait",
    )]

    # momentum formulation
    momentumformulation = momentumformulationfourctopulvis[get(
        data["PARTICLE DYNAMIC/SPH"],
        "MOMENTUMFORMULATION",
        "AdamiMomentumFormulation",
    )]

    # transport velocity formulation
    transportvelocityformulation = transportvelocityformulationfourctopulvis[get(
        data["PARTICLE DYNAMIC/SPH"],
        "TRANSPORTVELOCITYFORMULATION",
        "NoTransportVelocity",
    )]

    # interaction model
    interactionmodel =
        interactionmodelfourctopulvis[get(data["PARTICLE DYNAMIC"], "INTERACTION", "SPH")]

    # time integrator
    timeintegrator = timeintegratorfourctopulvis[get(
        data["PARTICLE DYNAMIC"],
        "DYNAMICTYPE",
        "VelocityVerlet",
    )]

    # setup
    setpulvissettings(
        kernelshape,
        dimension,
        equationofstate,
        momentumformulation,
        transportvelocityformulation,
        interactionmodel,
        timeintegrator,
        usedevice,
    )

    # time info
    step = 0
    currenttime = 0
    dt = get(data["PARTICLE DYNAMIC"], "TIMESTEP", 0.01)
    finaltime = get(data["PARTICLE DYNAMIC"], "MAXTIME", 1.0)
    stepssincepairlistrebuild = -1
    maxstepsbeforerebuild = 10
    v_max = 0.0
    checkphasechange = true
    empty!(timeinfo)
    push!(
        timeinfo,
        TimeInfo(
            currenttime,
            dt,
            finaltime,
            step,
            stepssincepairlistrebuild,
            maxstepsbeforerebuild,
            v_max,
            checkphasechange,
        ),
    )

    # type info
    # -- particle types
    typenamesfourc =
        [name for name ∈ split(data["PARTICLE DYNAMIC"]["PHASE_TO_MATERIAL_ID"])[1:2:end]]
    materialidsfourc = [
        parse(Int, id) for
        id ∈ split(data["PARTICLE DYNAMIC"]["PHASE_TO_MATERIAL_ID"])[2:2:end]
    ]
    materialids = []
    # -- particle counts
    dataparticles = [split(line) for line ∈ data["PARTICLES"]]
    particlecounts = [count(p -> p[2] == name, dataparticles) for name ∈ typenamesfourc]
    # -- typeinfo
    empty!(typeinfo)
    for typenamepulvis ∈ typenamesordered
        typenamefourc = typenamepulvistofourc[typenamepulvis]
        index = findfirst(t -> t == typenamefourc, typenamesfourc)
        if index != nothing
            addparticletype!(typenamepulvis, particlecounts[index], typeinfo)
            push!(materialids, materialidsfourc[index])
        end
    end
    typenames = [entry.name for entry ∈ typeinfo]

    # state info
    # -- default states
    empty!(stateinfo)
    addparticlestate!("position", 3, PulvisScalar, stateinfo)
    addparticlestate!("velocity", 3, PulvisScalar, stateinfo)
    addparticlestate!("acceleration", 3, PulvisScalar, stateinfo)
    addparticlestate!("mass", 1, PulvisScalar, stateinfo)
    addparticlestate!("radius", 1, PulvisScalar, stateinfo)
    addparticlestate!("density", 1, PulvisScalar, stateinfo)
    addparticlestate!("pressure", 1, PulvisScalar, stateinfo)
    # -- rigid, boundary, and peridyanmics phases
    if "rigid phase" ∈ typenames ||
       "boundary phase" ∈ typenames ||
       "peridynamics phase" ∈ typenames
        addparticlestate!("boundary pressure", 1, PulvisScalar, stateinfo)
        addparticlestate!("boundary velocity", 3, PulvisScalar, stateinfo)
    end
    # -- open boundary phases
    if "open boundary, Neumann phase" ∈ typenames ||
       "open boundary, Dirichlet phase" ∈ typenames
        addparticlestate!("boundary id", 1, Int, stateinfo)
    end
    # -- transport velocity formulation
    if transportvelocityformulation != TransportVelocityFormulation.No
        addparticlestate!("modified velocity", 3, PulvisScalar, stateinfo)
        addparticlestate!("modified acceleration", 3, PulvisScalar, stateinfo)
    end

    # material data
    radius_0 = fill!(PulvisVector{PulvisScalar}(undef, length(typeinfo)), 0)
    ρ_0 = fill!(PulvisVector{PulvisScalar}(undef, length(typeinfo)), 0)
    refdensityfactor = fill!(PulvisVector{PulvisScalar}(undef, length(typeinfo)), 0)
    exponent = fill!(PulvisVector{Int}(undef, length(typeinfo)), 0)
    p_background = fill!(PulvisVector{PulvisScalar}(undef, length(typeinfo)), 0)
    k_bulk = fill!(PulvisVector{PulvisScalar}(undef, length(typeinfo)), 0)
    c = fill!(PulvisVector{PulvisScalar}(undef, length(typeinfo)), 0)
    μ_dynamic = fill!(PulvisVector{PulvisScalar}(undef, length(typeinfo)), 0)
    μ_bulk = fill!(PulvisVector{PulvisScalar}(undef, length(typeinfo)), 0)
    μ_artificial = fill!(PulvisVector{PulvisScalar}(undef, length(typeinfo)), 0)
    nummaterials = length(data["MATERIALS"])
    for id ∈ 1:nummaterials
        key = findfirst(item -> length(item) > 1, data["MATERIALS"][id])
        materialdict = data["MATERIALS"][id][key]
        typeids = filter(i -> materialids[i] == id, 1:length(typeinfo))
        if !haskey(materialdict, "INITRADIUS")
            error("INITRADIUS is a required parameter")
        end
        radius_0[typeids] .= materialdict["INITRADIUS"]
        if !haskey(materialdict, "INITDENSITY")
            error("INITDENSITY is a required parameter")
        end
        ρ_0[typeids] .= materialdict["INITDENSITY"]
        refdensityfactor[typeids] .= get(materialdict, "REFDENSFAC", 0)
        exponent[typeids] .= get(materialdict, "EXPONENT", 0)
        p_background[typeids] .= get(materialdict, "BACKGROUNDPRESSURE", 0)
        k_bulk[typeids] .= get(materialdict, "BULK_MODULUS", 0)
        μ_dynamic[typeids] .= get(materialdict, "DYNAMIC_VISCOSITY", 0)
        μ_bulk[typeids] .= get(materialdict, "BULK_VISCOSITY", 0)
        μ_artificial[typeids] .= get(materialdict, "ARTIFICIAL_VISCOSITY", 0)
    end
    materialdata["initial radius"] = radius_0
    materialdata["initial density"] = ρ_0
    materialdata["reference density factor"] = refdensityfactor
    materialdata["exponent"] = exponent
    materialdata["background pressure"] = p_background
    materialdata["bulk modulus"] = k_bulk
    materialdata["dynamic viscosity"] = μ_dynamic
    materialdata["bulk viscosity"] = μ_bulk
    materialdata["artificial viscosity"] = μ_artificial
    c .= .√(k_bulk ./ ρ_0)
    materialdata["speed of sound"] = c

    # bin info
    corners =
        [parse(Float64, p) for p ∈ split(data["BINNING STRATEGY"]["DOMAINBOUNDINGBOX"])]
    upper = corners[4:6]
    lower = corners[1:3]
    width = max(data["BINNING STRATEGY"]["BIN_SIZE_LOWER_BOUND"] * 1.5, maximum(radius_0))
    counts = Array{Int}(ceil.((upper - lower) / width))
    empty!(bininfo)
    push!(bininfo, BinInfo(lower, upper, width, counts))

    # particle data
    # -- allocate memory
    empty!(statedata)
    for typename ∈ reverse(typenames)
        addparticlestatedata!(
            typename,
            typeinfo,
            ["position", "velocity", "acceleration", "mass", "radius"],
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
                    ["boundary id"],
                    stateinfo,
                    statedata,
                )
            elseif transportvelocityformulation != TransportVelocityFormulation.No
                addparticlestatedata!(
                    typename,
                    typeinfo,
                    ["modified velocity", "modified acceleration"],
                    stateinfo,
                    statedata,
                )
            end
        end
    end
    particlescounts = fill!(Vector{Int}(undef, length(typeinfo)), 0)
    typeids = Dict()
    for typenamefourc ∈ typenamesfourc
        typenamepulvis = typenamefourctopulvis[typenamefourc]
        typeids[typenamefourc] = findfirst(t -> t.name == typenamepulvis, typeinfo)
    end
    neumanncount =
        length(get(data["PARTICLE DYNAMIC/OPEN BOUNDARIES"], "NEUMANN_BOUNDARIES", []))
    dirichletcount =
        length(get(data["PARTICLE DYNAMIC/OPEN BOUNDARIES"], "DIRICHLET_BOUNDARIES", []))
    # -- read each particle
    for line ∈ dataparticles
        typenamefourc = line[2]
        typeid = typeids[typenamefourc]
        particlescounts[typeid] += 1
        particleid = particlescounts[typeid]
        # -- material id
        typeindexfourc = findfirst(t -> t == typenamefourc, typenamesfourc)
        # -- position
        posindex = findfirst(d -> d == "POS", line)
        if posindex == nothing
            error("POS is a mandatory field")
        end
        for i ∈ 1:3
            posindex = findfirst(d -> d == "POS", line)
            statedata["position"][typeid][(particleid - 1) * 3 + i] =
                parse(PulvisScalar, line[posindex + i])
        end
        # -- radius
        radindex = findfirst(d -> d == "RAD", line)
        if radindex != nothing
            statedata["radius"][typeid][particleid] =
                parse(PulvisScalar, line[radindex + 1])
        end
        # -- open boundary id
        if typenamefourc == "neumannphase" || typenamefourc == "dirichletphase"
            boundaryindex = findfirst(d -> d == "BOUNDARYID", line)
            if boundaryindex != nothing
                statedata["boundary id"][typeid][particleid] =
                    parse(Int, line[boundaryindex + 1]) +
                    (typenamefourc == "neumannphase" ? 0 : neumanncount)
            else
                statedata["boundary id"][typeid][particleid] =
                    1 + (typenamefourc == "neumannphase" ? 0 : neumanncount)
            end
        end
    end
    # cleanup
    squareparticlestatedata!(typeinfo, stateinfo, statedata)

    # boundaries
    empty!(boundarydata)
    functionlist = []
    functionindex = 1
    havemorefunctions = true
    while havemorefunctions == true
        functionkey = "FUNCT$(functionindex)"
        if haskey(data, functionkey)
            functiondata = data[functionkey]
            # note: Update if more than 999 boundaries become supported
            functionsource =
                "function boundaryfunction_$(@sprintf("%03d", functionindex))_$(string(uuid1())[1:8])(\n" *
                "    r::AbstractArray{PulvisScalar},\n    t::PulvisScalar,\n    comp::Int,\n)\n" *
                "    x = r[1]\n    y = r[2]\n    z = r[3]\n    " *
                functiondata[2]["NAME"] *
                " = " *
                functiondata[2]["DESCRIPTION"][1] *
                "\n    return " *
                functiondata[1]["SYMBOLIC_FUNCTION_OF_SPACE_TIME"] *
                "\nend"
            push!(functionlist, eval(Meta.parse(functionsource)))
            functionindex += 1
        else
            havemorefunctions = false
        end
    end
    functions = []
    sizehint!(functions, neumanncount + dirichletcount)
    normals = []
    sizehint!(normals, neumanncount + dirichletcount)
    planepoints = []
    sizehint!(planepoints, neumanncount + dirichletcount)
    for i ∈ 1:neumanncount
        boundarydict =
            data["PARTICLE DYNAMIC/OPEN BOUNDARIES"]["NEUMANN_BOUNDARIES"][i]["NeumannNormalToPlane"]
        if haskey(boundarydict, "FUNCT")
            push!(functions, functionlist[boundarydict["FUNCT"]])
        else
            push!(functions, boundaryfunction_default)
        end
        normal = Array{PulvisScalar}(boundarydict["OUTWARD_NORMAL"])
        normalnorm = norm(normal)
        if !(normalnorm > 0.0)
            error("boundary outward normal must be non-zero vector")
        end
        push!(normals, adapt(PulvisVector{PulvisScalar}, normal ./ normalnorm))
        push!(planepoints, adapt(PulvisVector{PulvisScalar}, boundarydict["PLANE_POINT"]))
    end
    for i ∈ 1:dirichletcount
        boundarydict =
            data["PARTICLE DYNAMIC/OPEN BOUNDARIES"]["DIRICHLET_BOUNDARIES"][i]["DirichletNormalToPlane"]
        if haskey(boundarydict, "FUNCT")
            push!(functions, functionlist[boundarydict["FUNCT"]])
        else
            push!(functions, boundaryfunction_default)
        end
        normal = Array{PulvisScalar}(boundarydict["OUTWARD_NORMAL"])
        normalnorm = norm(normal)
        if !(normalnorm > 0.0)
            error("boundary outward normal must be non-zero vector")
        end
        push!(normals, adapt(PulvisVector{PulvisScalar}, normal ./ normalnorm))
        push!(planepoints, adapt(PulvisVector{PulvisScalar}, boundarydict["PLANE_POINT"]))
    end
    boundarydata["number of Neumann boundaries"] = neumanncount
    boundarydata["functions"] = functions
    boundarydata["normals"] = normals
    boundarydata["plane points"] = planepoints
    boundarydata["initial particle spacing"] =
        get(data["PARTICLE DYNAMIC/SPH"], "INITIALPARTICLESPACING", 0.01)
    boundarydata["max interaction distance"] = maximum(radius_0)
    return settings
end

"""
```julia
setinitialstates!(boundarydata, typeinfo, materialdata, statedata)
```

Set initial particle values

# Arguments:

  - `boundarydata::Dict`:        input/output dictionary of open boundary parameters and functions
  - `typeinfo::Array{TypeInfo}`: input/output array of particle type information
  - `materialdata::Dict`:        input/output dictionary of material parameter arrays
  - `statedata::Dict`:           input/output dictionary of particle state data arrays

# Returns:

  - nothing

# Example:

```jldoctest
# setup
bininfo::Array{BinInfo} = []
timeinfo::Array{TimeInfo} = []
boundarydata = Dict()
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()
materialdata = Dict()

# setup
pulvissetings = pulvissetup!(
    joinpath(
        dirname(dirname(pathof(Pulvis))),
        "examples",
        "inputs",
        "particle_sph_2d_openboundary_straight_channel.4C.yml",
    ),
    bininfo,
    timeinfo,
    boundarydata,
    typeinfo,
    materialdata,
    stateinfo,
    statedata,
)

# test
pulvissetinitialstates!(boundarydata, typeinfo, materialdata, statedata)

# verify
for i ∈ 1:length(typeinfo)
    if !isempty(statedata["density"][i])
        @assert statedata["density"][i][1] ≈ materialdata["initial density"][i]
    end
    @assert statedata["radius"][i][1] ≈ materialdata["initial radius"][i]
    @assert statedata["mass"][i][1] ≈ materialdata["initial density"][i] * 0.01^2
end

# output

```
"""
function setinitialstates!(
    boundarydata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    statedata::Dict,
)
    # initial volume
    volume_0 = boundarydata["initial particle spacing"]^settings.dimension

    for i ∈ 1:length(typeinfo)
        # initial density
        ρ_0 = materialdata["initial density"][i]
        if !isempty(statedata["density"][i])
            statedata["density"][i] .= ρ_0
        end

        # initial radius
        radius_0 = materialdata["initial radius"][i]
        statedata["radius"][i] .= radius_0

        # initial mass
        m_0 = ρ_0 * volume_0
        statedata["mass"][i] .= m_0

        # TODO - initial inertia

        # TODO - initial temperature

        # TODO - initial peridynamics
    end
end
