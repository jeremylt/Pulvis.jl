# ------------------------------------------------------------------------------
# Interaction physics
# ------------------------------------------------------------------------------

# source files
include("InteractionModels/SmoothedParticleHydrodynamics.jl")

"""
```julia
setinteractionmodel(interactiontype)
```

Set the interaction model

# Arguments:

  - `interactiontype::InteractionModel.Type`: interaction model to use

# Returns:

  - nothing

# Example:

```jldoctest
# set interaction model
Pulvis.setinteractionmodel(InteractionModel.SPH)

# verify
@assert Pulvis.evaluatetimestep! == Pulvis.evaluatetimestep_SPH!;

# output

```
"""
function setinteractionmodel(interactionmodel::InteractionModel.Type)
    if interactionmodel == InteractionModel.SPH
        global preevaluatetimestep! = preevaluatetimestep_SPH!
        global evaluatetimestep! = evaluatetimestep_SPH!
        global postevaluatetimestep! = postevaluatetimestep_SPH!
    elseif interactionmodel == InteractionModel.DEM
        error("Discrete element method not yet implemented")
    end
    (;
        kernelshape,
        dimension,
        equationofstate,
        momentumformulation,
        timeintegrator,
        usedevice,
    ) = settings
    global settings = PulvisSettings(
        kernelshape,
        dimension,
        equationofstate,
        momentumformulation,
        interactionmodel,
        timeintegrator,
        usedevice,
    )
    return nothing
end
