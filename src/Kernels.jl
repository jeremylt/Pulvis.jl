# ------------------------------------------------------------------------------
# Kernel shape functions
# ------------------------------------------------------------------------------

# source files
include("Kernels/Common.jl")
include("Kernels/CubicSpline.jl")
include("Kernels/QuinticSpline.jl")

"""
```julia
setkernel(shape, dimension)
```

Set the kernel shape function

# Arguments:

  - `shape::Kernel.Shape`: shape function to use
  - `dimension::Int`:      spatial dimension of problem

# Returns:

  - nothing

# Example:

```jldoctest
# set shape function
Pulvis.setkernel(Kernel.CubicSpline, 1)

# verify
@assert Pulvis.w == Pulvis.w_CubicSpline

# set shape function
Pulvis.setkernel(Kernel.QuinticSpline, 2)

# verify
@assert Pulvis.w0 == Pulvis.w0_QuinticSpline

# output

```
"""
function setkernel(kernelshape::Kernel.Shape, dimension::Int)
    if kernelshape == Kernel.CubicSpline
        global smoothinglength = smoothinglength_CubicSpline
        global normalizationconstant =
            eval(Symbol("normalizationconstant_CubicSpline_$(dimension)D"))
        global w0 = w0_CubicSpline
        global w = w_CubicSpline
        global dwdrij = dwdrij_CubicSpline
        global d2wdrij2 = d2wdrij2_CubicSpline
    elseif kernelshape == Kernel.QuinticSpline
        global smoothinglength = smoothinglength_QuinticSpline
        global normalizationconstant =
            eval(Symbol("normalizationconstant_QuinticSpline_$(dimension)D"))
        global w0 = w0_QuinticSpline
        global w = w_QuinticSpline
        global dwdrij = dwdrij_QuinticSpline
        global d2wdrij2 = d2wdrij2_QuinticSpline
    end
    (; equationofstate, momentumformulation, interactionmodel, timeintegrator, usedevice) =
        settings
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
