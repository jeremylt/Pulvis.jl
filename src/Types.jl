# ------------------------------------------------------------------------------
# Pulvis types
# ------------------------------------------------------------------------------

PulvisScalar = Float64
StateData = SVector
PulvisVector = CuVector

struct BinInfo
    lower::Array{PulvisScalar}
    upper::Array{PulvisScalar}
    width::PulvisScalar
    counts::Array{Int}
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
