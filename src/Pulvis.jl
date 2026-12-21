# ------------------------------------------------------------------------------
# Pulvis - Automatic Differentiated, GPU Enabled Particle Physics
# ------------------------------------------------------------------------------

module Pulvis

# ------------------------------------------------------------------------------
# Standard libraries
# ------------------------------------------------------------------------------

using Base.Threads
using CUDA
using Adapt
using LinearAlgebra: norm, dot, ⋅
using Printf
using StaticArrays
using UUIDs
using YAML

# ------------------------------------------------------------------------------
# Imports
# ------------------------------------------------------------------------------

# types
include("Enums.jl")
include("Types.jl")

# utilities
include("Binning.jl")
include("Data.jl")
include("Kernels.jl")
include("OpenBoundary.jl")

# physics
include("EquationsOfState.jl")
include("MomentumFormulations.jl")
include("InteractionModels.jl")
include("Density.jl")
include("Momentum.jl")

# time stepping
include("TimeIntegrators.jl")

# drivers
include("Drivers.jl")
include("Settings.jl")
include("TimeStep.jl")
include("Setup.jl")

# ------------------------------------------------------------------------------
# User available types and methods
# ------------------------------------------------------------------------------

export PulvisScalar, StateData, PulvisVector
export BinInfo, TimeInfo, TypeInfo, StateInfo
export Kernel,
    MomentumFormulation,
    TransportVelocityFormulation,
    EquationOfState,
    InteractionModel,
    TimeIntegrator

pulvissetup! = setup!
pulvissetinitialstates! = setinitialstates!
pulvistimeloop! = timeloop!
export pulvissetup!, pulvissetinitialstates!, pulvistimeloop!

end # module Pulvis
