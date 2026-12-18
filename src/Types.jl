# ------------------------------------------------------------------------------
# Pulvis types
# ------------------------------------------------------------------------------

# basic types

PulvisScalar = Float64
StateData = SVector
PulvisHostVector{T} = Vector{T}
PulvisCuVector{T} = CuVector{T, CUDA.UnifiedMemory}
PulvisVector = PulvisCuVector

# simulation data structs

struct BinInfo
    lower::AbstractArray{PulvisScalar}
    upper::AbstractArray{PulvisScalar}
    width::PulvisScalar
    counts::AbstractArray{Int}
end

struct TimeInfo
    current::PulvisScalar
    dt::PulvisScalar
    final::PulvisScalar
    step::Int
    stepssincepairlistrebuild::Int
    maxstepsbeforerebuild::Int
    v_max::PulvisScalar
    checkphasechange::Bool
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
