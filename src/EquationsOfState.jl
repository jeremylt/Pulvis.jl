# ------------------------------------------------------------------------------
# Equations of state
# ------------------------------------------------------------------------------

# source files
include("EquationsOfState/GenTait.jl")
include("EquationsOfState/IdealGas.jl")

# dispatch based upon equation of state
@inline function densitytopressure(
    equationofstate::EquationOfState.Type,
    ρ::PulvisScalar,
    ρ0::PulvisScalar,
    c::PulvisScalar,
    refdensityfactor::PulvisScalar,
    exponent::Int,
)
    if equationofstate == EquationOfState.GenTait
        return densitytopressure_GenTait(ρ, ρ0, c, refdensityfactor, exponent)
    else
        return densitytopressure_IdealGas(ρ, ρ0, c, refdensityfactor, exponent)
    end
end

@inline function pressuretodensity(
    equationofstate::EquationOfState.Type,
    p::PulvisScalar,
    ρ0::PulvisScalar,
    c::PulvisScalar,
    refdensityfactor::PulvisScalar,
    exponent::Int,
)
    if equationofstate == EquationOfState.GenTait
        return pressuretodensity_GenTait(p, ρ0, c, refdensityfactor, exponent)
    else
        return pressuretodensity_IdealGas(p, ρ0, c, refdensityfactor, exponent)
    end
end

@inline function densitytoenergy(
    equationofstate::EquationOfState.Type,
    ρ::PulvisScalar,
    m::PulvisScalar,
    ρ0::PulvisScalar,
    c::PulvisScalar,
    refdensityfactor::PulvisScalar,
    exponent::Int,
)
    if equationofstate == EquationOfState.GenTait
        return densitytoenergy_GenTait(ρ, m, ρ0, c, refdensityfactor, exponent)
    else
        return densitytoenergy_IdealGas(ρ, m, ρ0, c, refdensityfactor, exponent)
    end
end
