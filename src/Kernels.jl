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
setkernel(Kernel.CubicSpline, 1)

# verify
@assert Pulvis.w == Pulvis.w_CubicSpline_1D

# set shape function
setkernel(Kernel.QuinticSpline, 2)

# verify
@assert Pulvis.w0 == Pulvis.w0_QuinticSpline_2D

# output

```
"""
function setkernel(kernelshape::Kernel.Shape, dimension::Int)
    if kernelshape == Kernel.CubicSpline
        global smoothinglength = smoothinglength_CubicSpline
        global normalizationconstant =
            eval(Symbol("normalizationconstant_CubicSpline_$(dimension)D"))
        global w0 = eval(Symbol("w0_CubicSpline_$(dimension)D"))
        global w = eval(Symbol("w_CubicSpline_$(dimension)D"))
        global dwdrij = eval(Symbol("dwdrij_CubicSpline_$(dimension)D"))
        global d2wdrij2 = eval(Symbol("d2wdrij2_CubicSpline_$(dimension)D"))
    elseif kernelshape == Kernel.QuinticSpline
        global smoothinglength = smoothinglength_QuinticSpline
        global normalizationconstant =
            eval(Symbol("normalizationconstant_QuinticSpline_$(dimension)D"))
        global w0 = eval(Symbol("w0_QuinticSpline_$(dimension)D"))
        global w = eval(Symbol("w_QuinticSpline_$(dimension)D"))
        global dwdrij = eval(Symbol("dwdrij_QuinticSpline_$(dimension)D"))
        global d2wdrij2 = eval(Symbol("d2wdrij2_QuinticSpline_$(dimension)D"))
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
