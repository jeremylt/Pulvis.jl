# ------------------------------------------------------------------------------
# Equations of state
# ------------------------------------------------------------------------------

# source files
include("EquationsOfState/GenTait.jl")
include("EquationsOfState/IdealGas.jl")

"""
```julia
Pulvis.setequationofstate(equationstype)
```

Set the equations of state

# Arguments:

  - `equationstype::EquationOfState.Type`: type of equations of state to use

# Returns:

  - nothing

# Example:

```jldoctest
# set equations of state
Pulvis.setequationofstate(EquationOfState.GenTait)

# verify
@assert Pulvis.densitytopressure == Pulvis.densitytopressure_GenTait

# set equations of state
Pulvis.setequationofstate(Pulvis.EquationOfState.IdealGas)

# verify
@assert Pulvis.densitytopressure == Pulvis.densitytopressure_IdealGas

# output

```
"""
function setequationofstate(equationofstate::EquationOfState.Type)
    if equationofstate == EquationOfState.GenTait
        global densitytopressure = densitytopressure_GenTait
        global pressuretodensity = pressuretodensity_GenTait
        global densitytoenergy = densitytoenergy_GenTait
    elseif equationofstate == EquationOfState.IdealGas
        global densitytopressure = densitytopressure_IdealGas
        global pressuretodensity = pressuretodensity_IdealGas
        global densitytoenergy = densitytoenergy_IdealGas
    end
    (;
        kernelshape,
        dimension,
        momentumformulation,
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
