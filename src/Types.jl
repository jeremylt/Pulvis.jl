# ------------------------------------------------------------------------------
# Pulvis types
# ------------------------------------------------------------------------------

PulvisScalar = Float64
StateData = SVector
PulvisHostVector{T} = Vector{T}
PulvisCuVector{T} = CuVector{T,CUDA.UnifiedMemory}
PulvisVector = PulvisCuVector

struct BinInfo
    lower::AbstractArray{PulvisScalar}
    upper::AbstractArray{PulvisScalar}
    width::PulvisScalar
    counts::AbstractArray{Int}
end

struct TimeInfo
    step::Int
    current::PulvisScalar
    dt::PulvisScalar
    final::PulvisScalar
end

struct TypeInfo
    name::String
    numparticles::Int
end

struct StateInfo
    name::String
    dimension::Int
    type::Type
end

struct PulvisSettings
    kernelshape::Kernel.Shape
    dimension::Int
    equationofstate::EquationOfState.Type
    momentumformulation::MomentumFormulation.Type
    interactionmodel::InteractionModel.Type
    timeintegrator::TimeIntegrator.Type
    usedevice::Bool
end
