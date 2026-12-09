# ------------------------------------------------------------------------------
# Kernel shape functions
# ------------------------------------------------------------------------------

# source files
include("Kernels/Common.jl")
include("Kernels/CubicSpline.jl")
include("Kernels/QuinticSpline.jl")

"""
```julia
setkernelshape(shape)
```

Set the kernel shape function

# Arguments:

  - `shape::Kernel.Shape`: shape function to use

# Returns:

  - nothing

# Example:

```jldoctest
# set shape function
setkernelshape(Kernel.CubicSpline)

# verify
@assert Pulvis.w == Pulvis.w_CubicSpline

# set shape function
setkernelshape(Kernel.QuinticSpline)

# verify
@assert Pulvis.w0 == Pulvis.w0_QuinticSpline

# output

```
"""
function setkernelshape(kernelshape::Kernel.Shape)
    if kernelshape == Kernel.CubicSpline
        global smoothinglength = smoothinglength_CubicSpline
        global normalizationconstant = normalizationconstant_CubicSpline
        global w0 = w0_CubicSpline
        global w = w_CubicSpline
        global dwdrij = dwdrij_CubicSpline
        global d2wdrij2 = d2wdrij2_CubicSpline
    elseif kernelshape == Kernel.QuinticSpline
        global smoothinglength = smoothinglength_QuinticSpline
        global normalizationconstant = normalizationconstant_QuinticSpline
        global w0 = w0_QuinticSpline
        global w = w_QuinticSpline
        global dwdrij = dwdrij_QuinticSpline
        global d2wdrij2 = d2wdrij2_QuinticSpline
    end
    (; equationofstate, momentumformulation, interactionmodel, timeintegrator, usedevice) =
        settings
    global settings = PulvisSettings(
        kernelshape,
        equationofstate,
        momentumformulation,
        interactionmodel,
        timeintegrator,
        usedevice,
    )
    return nothing
end
