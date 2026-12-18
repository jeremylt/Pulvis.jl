# ------------------------------------------------------------------------------
# SPH 2D Open Boundary Straight Channel
# ------------------------------------------------------------------------------

using Pulvis

# setup data structs
bininfo::Array{BinInfo} = []
timeinfo::Array{TimeInfo} = []
boundarydata = Dict()
typeinfo::Array{TypeInfo} = []
stateinfo::Array{StateInfo} = []
statedata = Dict()
materialdata = Dict()

# setup Pulvis
usedevice = true
pulvissettings = pulvissetup!(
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
    statedata;
    usedevice = usedevice,
)

# setup initial states
pulvissetinitialstates!(boundarydata, typeinfo, materialdata, statedata)

# override final time to shorten test
# drop max steps before rebuild to force rebuild
timeinfo[1] = TimeInfo(
    timeinfo[1].current,
    timeinfo[1].dt,
    0.05,
    timeinfo[1].step,
    timeinfo[1].stepssincepairlistrebuild,
    3,
    timeinfo[1].v_max,
    timeinfo[1].checkphasechange,
)

# more data structs
particleids::PulvisVector{Int} = []
typeids::PulvisVector{Int} = []
neighborindexes::PulvisVector{Int} = []

# time loop
pulvistimeloop!(
    pulvissettings,
    particleids,
    typeids,
    neighborindexes,
    bininfo[1],
    timeinfo,
    boundarydata,
    typeinfo,
    materialdata,
    stateinfo,
    statedata,
)

# ------------------------------------------------------------------------------
