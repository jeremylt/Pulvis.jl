# ------------------------------------------------------------------------------
# Interaction physics
# ------------------------------------------------------------------------------

# source files
include("InteractionModels/SmoothedParticleHydrodynamics.jl")

# dispatch based upon interaction model
@inline function preevaluatetimestep!(
    interactionmodel::InteractionModel.Type,
    bininfo::BinInfo,
    timeinfo::TimeInfo,
    boundarydata::Dict,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
)
    if interactionmodel == InteractionModel.SPH
        return preevaluatetimestep_SPH!(
            bininfo,
            timeinfo,
            boundarydata,
            typeinfo,
            stateinfo,
            statedata,
            particleids,
            typeids,
            neighborindexes,
        )
    else
        error("Discrete element method not yet implemented")
    end
end

@inline function evaluatetimestep!(
    interactionmodel::InteractionModel.Type,
    shape::Kernel.Shape,
    dimension::Int,
    equationofstate::EquationOfState.Type,
    momentumformulation::MomentumFormulation.Type,
    transportvelocityformulation::TransportVelocityFormulation.Type,
    particleids::AbstractArray{Int},
    typeids::AbstractArray{Int},
    neighborindexes::AbstractArray{Int},
    typeinfo::AbstractArray{TypeInfo},
    materialdata::Dict,
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    if interactionmodel == InteractionModel.SPH
        return evaluatetimestep_SPH!(
            shape,
            dimension,
            equationofstate,
            momentumformulation,
            transportvelocityformulation,
            particleids,
            typeids,
            neighborindexes,
            typeinfo,
            materialdata,
            stateinfo,
            statedata,
        )
    else
        error("Discrete element method not yet implemented")
    end
end

@inline function postevaluatetimestep!(
    interactionmodel::InteractionModel.Type,
    boundarydata::Dict,
    timeinfo::TimeInfo,
    typeinfo::AbstractArray{TypeInfo},
    stateinfo::AbstractArray{StateInfo},
    statedata::Dict,
)
    if interactionmodel == InteractionModel.SPH
        return postevaluatetimestep_SPH!(
            boundarydata,
            timeinfo,
            typeinfo,
            stateinfo,
            statedata,
        )
    else
        error("Discrete element method not yet implemented")
    end
end
