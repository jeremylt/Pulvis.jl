# ------------------------------------------------------------------------------
# Momentum formulations
# ------------------------------------------------------------------------------

# source files
include("MomentumFormulations/Adami.jl")
include("MomentumFormulations/Monagahn.jl")

"""
```julia
setmomentumformulation(type)
```

Set the momentum formulation

# Arguments:

  - `type::MomentumFormulation.Type`: momentum formulation to use

# Returns:

  - nothing

# Example:

```jldoctest
# set momentum formulation
Pulvis.setmomentumformulation(MomentumFormulation.Adami)

# verify
@assert Pulvis.specificcoefficient == Pulvis.specificcoefficient_Adami;

# set momentum formulation
Pulvis.setmomentumformulation(MomentumFormulation.Monagahn)

# verify
@assert Pulvis.specificcoefficient == Pulvis.specificcoefficient_Monagahn;

# output

```
"""
function setmomentumformulation(momentumformulation::MomentumFormulation.Type)
    if momentumformulation == MomentumFormulation.Adami
        global specificcoefficient = specificcoefficient_Adami
        global pressuregradient! = pressuregradient_Adami!
        global shearforces! = shearforces_Adami!
        global standardbackgroundpressure! = standardbackgroundpressure_Adami!
        global generalizedbackgroundpressure! = generalizedbackgroundpressure_Adami!
        global modifiedvelocitycontribution! = modifiedvelocitycontribution_Adami!
    elseif momentumformulation == MomentumFormulation.Monagahn
        global specificcoefficient = specificcoefficient_Monagahn
        global pressuregradient! = pressuregradient_Monagahn!
        global shearforces! = shearforces_Monagahn!
        global standardbackgroundpressure! = standardbackgroundpressure_Monagahn!
        global generalizedbackgroundpressure! = generalizedbackgroundpressure_Monagahn!
        global modifiedvelocitycontribution! = modifiedvelocitycontribution_Monagahn!
    end
    (;
        kernelshape,
        dimension,
        equationofstate,
        interactionmodel,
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
