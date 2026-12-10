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
include("Setup.jl")

# Physics
include("EquationsOfState.jl")
include("Density.jl")
include("MomentumFormulations.jl")
include("Momentum.jl")
include("InteractionModels.jl")

# Drivers
include("Drivers.jl")

# Time stepping
include("TimeIntegrators.jl")
include("TimeStep.jl")

# Settings
include("Settings.jl")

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
