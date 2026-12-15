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

# Types
include("Enums.jl")
include("Types.jl")

# Utilities
include("Binning.jl")
include("Data.jl")
include("Kernels.jl")
include("OpenBoundary.jl")

# Physics
include("EquationsOfState.jl")
include("MomentumFormulations.jl")
include("InteractionModels.jl")
include("Density.jl")
include("Momentum.jl")

# Time stepping
include("TimeIntegrators.jl")

# Drivers
include("Drivers.jl")
include("Settings.jl")
include("TimeStep.jl")
include("Setup.jl")

# ------------------------------------------------------------------------------
# User available types and methods
# ------------------------------------------------------------------------------

export PulvisScalar, StateData, PulvisVector
export BinInfo, TimeInfo, TypeInfo, StateInfo
export Kernel, MomentumFormulation, EquationOfState, InteractionModel, TimeIntegrator

pulvissetup! = setup!
pulvissetinitialstates! = setinitialstates!
pulvistimeloop! = timeloop!
export pulvissetup!, pulvissetinitialstates!, pulvistimeloop!

end # module Pulvis
