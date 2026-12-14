# ------------------------------------------------------------------------------
# Drivers
# ------------------------------------------------------------------------------

# source files
include("Drivers/CUDA.jl")
include("Drivers/CPU.jl")

"""
```julia
setdevicecomputation(usedevice)
```

Set use of device computation

# Arguments:

  - `usedevice::Bool`: boolean flag to use device computation

# Returns:

  - nothing

# Example:

```jldoctest
# set device computation
Pulvis.setdevicecomputation(true)

# verify
@assert Pulvis.computedensity! == Pulvis.computedensity_cuda!

# set host computation
Pulvis.setdevicecomputation(false)

# verify
@assert Pulvis.computedensity! == Pulvis.computedensity_cpu!

# output

```
"""
function setdevicecomputation(usedevice::Bool)
    if usedevice
        @assert CUDA.functional(true)
        global computedensity! = computedensity_cuda!
        global computepressure! = computepressure_cuda!
        global computeforces! = computeforces_cuda!
        global PulvisVector = PulvisCuVector
    else
        global computedensity! = computedensity_cpu!
        global computepressure! = computepressure_cpu!
        global computeforces! = computeforces_cpu!
        global PulvisVector = PulvisHostVector
    end
    (;
        kernelshape,
        dimension,
        equationofstate,
        momentumformulation,
        interactionmodel,
        timeintegrator,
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
