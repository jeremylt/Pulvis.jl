# ------------------------------------------------------------------------------
# Momentum formulations
# ------------------------------------------------------------------------------

# source files
include("MomentumFormulations/Adami.jl")
include("MomentumFormulations/Monagahn.jl")

# dispatch based upon momentum formulation
@inline function specificcoefficient(
    momentumformulation::MomentumFormulation.Type,
    ρ_i::PulvisScalar,
    ρ_j::PulvisScalar,
    m_i::PulvisScalar,
    m_j::PulvisScalar,
    dWdr_ij::PulvisScalar,
)
    if momentumformulation == MomentumFormulation.Adami
        return specificcoefficient_Adami(ρ_i, ρ_j, m_i, m_j, dWdr_ij)
    else
        return specificcoefficient_Monagahn(ρ_i, ρ_j, m_i, m_j, dWdr_ij)
    end
end

@inline function pressuregradient!(
    momentumformulation::MomentumFormulation.Type,
    ρ_i::PulvisScalar,
    ρ_j::PulvisScalar,
    p_i::PulvisScalar,
    p_j::PulvisScalar,
    speccoeff::PulvisScalar,
    e_ij::AbstractArray{PulvisScalar},
    a::AbstractArray{PulvisScalar},
)
    if momentumformulation == MomentumFormulation.Adami
        return pressuregradient_Adami!(ρ_i, ρ_j, p_i, p_j, speccoeff, e_ij, a)
    else
        return pressuregradient_Monagahn!(ρ_i, ρ_j, p_i, p_j, speccoeff, e_ij, a)
    end
end

@inline function shearforces!(
    momentumformulation::MomentumFormulation.Type,
    ρ_i::PulvisScalar,
    ρ_j::PulvisScalar,
    v_i::AbstractArray{PulvisScalar},
    v_j::AbstractArray{PulvisScalar},
    kernelfac::Int,
    μ_i::PulvisScalar,
    μ_j::PulvisScalar,
    μ_bulk_i::PulvisScalar,
    μ_bulk_j::PulvisScalar,
    absdist::PulvisScalar,
    speccoeff::PulvisScalar,
    e_ij::AbstractArray{PulvisScalar},
    a::AbstractArray{PulvisScalar},
)
    if momentumformulation == MomentumFormulation.Adami
        return shearforces_Adami!(
            ρ_i,
            ρ_j,
            v_i,
            v_j,
            kernelfac,
            μ_i,
            μ_j,
            μ_bulk_i,
            μ_bulk_j,
            absdist,
            speccoeff,
            e_ij,
            a,
        )
    else
        return shearforces_Monagahn!(
            ρ_i,
            ρ_j,
            v_i,
            v_j,
            kernelfac,
            μ_i,
            μ_j,
            μ_bulk_i,
            μ_bulk_j,
            absdist,
            speccoeff,
            e_ij,
            a,
        )
    end
end

function standardbackgroundpressure!(
    momentumformulation::MomentumFormulation.Type,
    ρ_i::PulvisScalar,
    ρ_j::PulvisScalar,
    p_background::PulvisScalar,
    speccoeff::PulvisScalar,
    e_ij::AbstractArray{PulvisScalar},
    a_modified::AbstractArray{PulvisScalar},
)
    if momentumformulation == MomentumFormulation.Adami
        return standardbackgroundpressure_Adami!(
            ρ_i,
            ρ_j,
            p_background,
            speccoeff,
            e_ij,
            a_modified,
        )
    else
        return standardbackgroundpressure_Monagahn!(
            ρ_i,
            ρ_j,
            p_background,
            speccoeff,
            e_ij,
            a_modified,
        )
    end
end

@inline function generalizedbackgroundpressure!(
    momentumformulation::MomentumFormulation.Type,
    ρ_i::PulvisScalar,
    ρ_j::PulvisScalar,
    m_i::PulvisScalar,
    m_j::PulvisScalar,
    p_background_mod::PulvisScalar,
    dWdr_ij_mod::PulvisScalar,
    e_ij::AbstractArray{PulvisScalar},
    a_modified::AbstractArray{PulvisScalar},
)
    if momentumformulation == MomentumFormulation.Adami
        return generalizedbackgroundpressure_Adami!(
            ρ_i,
            ρ_j,
            m_i,
            m_j,
            p_background_mod,
            dWdr_ij_mod,
            e_ij,
            a_modified,
        )
    else
        return generalizedbackgroundpressure_Monagahn!(
            ρ_i,
            ρ_j,
            m_i,
            m_j,
            p_background_mod,
            dWdr_ij_mod,
            e_ij,
            a_modified,
        )
    end
end

@inline function modifiedvelocitycontribution!(
    momentumformulation::MomentumFormulation.Type,
    ρ_i::PulvisScalar,
    ρ_j::PulvisScalar,
    v_i::AbstractArray{PulvisScalar},
    v_j::AbstractArray{PulvisScalar},
    speccoeff::PulvisScalar,
    e_ij::AbstractArray{PulvisScalar},
    a_modified::AbstractArray{PulvisScalar};
    v_modified_i = nothing,
    v_modified_j = nothing,
)
    if momentumformulation == MomentumFormulation.Adami
        return modifiedvelocitycontribution_Adami!(
            ρ_i,
            ρ_j,
            v_i,
            v_j,
            speccoeff,
            e_ij,
            a_modified;
            v_modified_i = v_modified_i,
            v_modified_j = v_modified_j,
        )
    else
        return modifiedvelocitycontribution_Monagahn!(
            ρ_i,
            ρ_j,
            v_i,
            v_j,
            speccoeff,
            e_ij,
            a_modified;
            v_modified_i = v_modified_i,
            v_modified_j = v_modified_j,
        )
    end
end
