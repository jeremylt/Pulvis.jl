# ------------------------------------------------------------------------------
# Kernel functions - cubic spline
# ------------------------------------------------------------------------------

π_inv = 1.0 / π

"""
```julia
smoothinglength(support)
```

Compute the smoothing length of the kernel

# Arguments:

  - `support::PulvisScalar`: support radius

# Returns:

  - smoothing length

# Example:

```jldoctest
# set kernel
dimension = 3
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# verify
@assert Pulvis.smoothinglength(support) ≈ h

# output

```
"""
function smoothinglength_CubicSpline(support::PulvisScalar)
    # support / 2.0
    return 0.5 * support
end

"""
```julia
normalizationconstant(h_inv)
```

Compute the normalization constant of the kernel

# Arguments:

  - `h_inv::PulvisScalar`: inverse of the support radius

# Returns:

  - normalization constant

# Example:

```jldoctest
# set kernel
dimension = 1
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.4
h = support / 2.0
h_inv = 1.0 / h

# normalization constant
normalization_1d = 2.0 / (3.0 * h)

# verify
@assert Pulvis.normalizationconstant(h_inv) ≈ normalization_1d

# output

```
"""
function normalizationconstant_CubicSpline_1D(h_inv::PulvisScalar)
    # (2.0 / 3.0) * h_inv
    return 0.6666666666666666 * h_inv
end

"""
```julia
normalizationconstant(h_inv)
```

Compute the normalization constant of the kernel

# Arguments:

  - `h_inv::PulvisScalar`: inverse of the support radius

# Returns:

  - normalization constant

# Example:

```jldoctest
# set kernel
dimension = 2
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.4
h = support / 2.0
h_inv = 1.0 / h

# normalization constant
normalization_2d = 10.0 * (1.0 / π) / (7.0 * h^2)

# verify
@assert Pulvis.normalizationconstant(h_inv) ≈ normalization_2d

# output

```
"""
function normalizationconstant_CubicSpline_2D(h_inv::PulvisScalar)
    # (10.0 / 7.0) / π * h_inv^2
    return 0.4547284088339866 * h_inv ^ 2
end

"""
```julia
normalizationconstant(h_inv)
```

Compute the normalization constant of the kernel

# Arguments:

  - `h_inv::PulvisScalar`: inverse of the support radius

# Returns:

  - normalization constant

# Example:

```jldoctest
# set kernel
dimension = 3
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.4
h = support / 2.0
h_inv = 1.0 / h

# normalization constant
normalization_3d = (1.0 / π) / h^3

# verify
@assert Pulvis.normalizationconstant(h_inv) ≈ normalization_3d

# output

```
"""
function normalizationconstant_CubicSpline_3D(h_inv::PulvisScalar)
    # (1.0 / π) * h_inv^3
    return π_inv * h_inv ^ 3
end

"""
```julia
w0(support)
```

Compute the kernel self interaction

# Arguments:

  - `support::PulvisScalar`: support radius

# Returns:

  - kernel self interaction

# Example:

```jldoctest
# set kernel
dimension = 1
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_1d = 2.0 / (3.0 * h)

# verify
w_unnormalized = 1.0
@assert Pulvis.w0(support) ≈ w_unnormalized * normalization_1d

# output

```
"""
function w0_CubicSpline_1D(support::PulvisScalar)
    return normalizationconstant_CubicSpline_1D(2.0 / support)
end

"""
```julia
w0(support)
```

Compute the kernel self interaction

# Arguments:

  - `support::PulvisScalar`: support radius

# Returns:

  - kernel self interaction

# Example:

```jldoctest
# set kernel
dimension = 2
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_2d = 10.0 * (1.0 / π) / (7.0 * h^2)

# verify
w_unnormalized = 1.0
@assert Pulvis.w0(support) ≈ w_unnormalized * normalization_2d

# output

```
"""
function w0_CubicSpline_2D(support::PulvisScalar)
    return normalizationconstant_CubicSpline_2D(2.0 / support)
end

"""
```julia
w0(support)
```

Compute the kernel self interaction

# Arguments:

  - `support::PulvisScalar`: support radius

# Returns:

  - kernel self interaction

# Example:

```jldoctest
# set kernel
dimension = 3
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_3d = (1.0 / π) / h^3

# verify
w_unnormalized = 1.0
@assert Pulvis.w0(support) ≈ w_unnormalized * normalization_3d

# output

```
"""
function w0_CubicSpline_3D(support::PulvisScalar)
    return normalizationconstant_CubicSpline_3D(2.0 / support)
end

"""
```julia
w(r_ij, support)
```

Compute the kernel interaction

# Arguments:

  - `r_ij::PulvisScalar`:    distance between the points
  - `support::PulvisScalar`: support radius

# Returns:

  - kernel interaction

# Example:

```jldoctest
# set kernel
dimension = 1
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constants
normalization_1d = 2.0 / (3.0 * h)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 1.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.2
q = r_ij / h
w_unnormalized = 1.0 - 1.5 * q^2 + 0.75 * q^3
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.6
q = r_ij / h
w_unnormalized = (2.0 - q)^3 / 4.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_1d

# output

```
"""
function w_CubicSpline_1D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 2.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (1.0 - 1.5 * q ^ 2 + 0.75 * q ^ 3) *
               normalizationconstant_CubicSpline_1D(h_inv)
    elseif q < 2.0
        return (0.25 * (2.0 - q) ^ 3) * normalizationconstant_CubicSpline_1D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
w(r_ij, support)
```

Compute the kernel interaction

# Arguments:

  - `r_ij::PulvisScalar`:    distance between the points
  - `support::PulvisScalar`: support radius

# Returns:

  - kernel interaction

# Example:

```jldoctest
# set kernel
dimension = 2
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constants
normalization_2d = 10.0 * (1.0 / π) / (7.0 * h^2)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 1.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.2
q = r_ij / h
w_unnormalized = 1.0 - 1.5 * q^2 + 0.75 * q^3
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.6
q = r_ij / h
w_unnormalized = (2.0 - q)^3 / 4.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_2d

# output

```
"""
function w_CubicSpline_2D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 2.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (1.0 - 1.5 * q ^ 2 + 0.75 * q ^ 3) *
               normalizationconstant_CubicSpline_2D(h_inv)
    elseif q < 2.0
        return (0.25 * (2.0 - q) ^ 3) * normalizationconstant_CubicSpline_2D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
w(r_ij, support)
```

Compute the kernel interaction

# Arguments:

  - `r_ij::PulvisScalar`:    distance between the points
  - `support::PulvisScalar`: support radius

# Returns:

  - kernel interaction

# Example:

```jldoctest
# set kernel
dimension = 3
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_3d = (1.0 / π) / h^3

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 1.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.2
q = r_ij / h
w_unnormalized = 1.0 - 1.5 * q^2 + 0.75 * q^3
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.6
q = r_ij / h
w_unnormalized = (2.0 - q)^3 / 4.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_3d

# output

```
"""
function w_CubicSpline_3D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 2.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (1.0 - 1.5 * q ^ 2 + 0.75 * q ^ 3) *
               normalizationconstant_CubicSpline_3D(h_inv)
    elseif q < 2.0
        return (0.25 * (2.0 - q) ^ 3) * normalizationconstant_CubicSpline_3D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
dwdrij(r_ij, support)
```

Compute the first derivative of the kernel

# Arguments:

  - `r_ij::PulvisScalar`:    distance between the points
  - `support::PulvisScalar`: support radius

# Returns:

  - first derivative of the kernel

# Example:

```jldoctest
# set kernel
dimension = 1
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_1d = 2.0 / (3.0 * h)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 0.0
dimension = 1
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (-3.0 * q + 2.25 * q^2) * (1.0 / h)
dimension = 1
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.6
q = r_ij / h
w_unnormalized = (-0.75 * (2.0 - q)^2) * (1.0 / h)
dimension = 1
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 0.0
dimension = 1
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_1d

# output

```
"""
function dwdrij_CubicSpline_1D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 2.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (-3.0 * q + 2.25 * q ^ 2) *
               h_inv *
               normalizationconstant_CubicSpline_1D(h_inv)
    elseif q < 2.0
        return (-0.75 * (2.0 - q) ^ 2) * h_inv * normalizationconstant_CubicSpline_1D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
dwdrij(r_ij, support)
```

Compute the first derivative of the kernel

# Arguments:

  - `r_ij::PulvisScalar`:    distance between the points
  - `support::PulvisScalar`: support radius

# Returns:

  - first derivative of the kernel

# Example:

```jldoctest
# set kernel
dimension = 2
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_2d = 10.0 * (1.0 / π) / (7.0 * h^2)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (-3.0 * q + 2.25 * q^2) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.6
q = r_ij / h
w_unnormalized = (-0.75 * (2.0 - q)^2) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_2d

# output

```
"""
function dwdrij_CubicSpline_2D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 2.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (-3.0 * q + 2.25 * q ^ 2) *
               h_inv *
               normalizationconstant_CubicSpline_2D(h_inv)
    elseif q < 2.0
        return (-0.75 * (2.0 - q) ^ 2) * h_inv * normalizationconstant_CubicSpline_2D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
dwdrij(r_ij, support)
```

Compute the first derivative of the kernel

# Arguments:

  - `r_ij::PulvisScalar`:    distance between the points
  - `support::PulvisScalar`: support radius

# Returns:

  - first derivative of the kernel

# Example:

```jldoctest
# set kernel
dimension = 3
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_3d = (1.0 / π) / h^3

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (-3.0 * q + 2.25 * q^2) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.6
q = r_ij / h
w_unnormalized = (-0.75 * (2.0 - q)^2) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_3d

# output

```
"""
function dwdrij_CubicSpline_3D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 2.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (-3.0 * q + 2.25 * q ^ 2) *
               h_inv *
               normalizationconstant_CubicSpline_3D(h_inv)
    elseif q < 2.0
        return (-0.75 * (2.0 - q) ^ 2) * h_inv * normalizationconstant_CubicSpline_3D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
d2wdrij2(r_ij, support)
```

Compute the second derivative of the kernel

# Arguments:

  - `r_ij::PulvisScalar`:    distance between the points
  - `support::PulvisScalar`: support radius

# Returns:

  - second derivative of the kernel

# Example:

```jldoctest
# set cubic kernel
dimension = 1
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_1d = 2.0 / (3.0 * h)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = -3.0 * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (-3.0 + 4.5 * q) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.6
q = r_ij / h
w_unnormalized = 1.5 * (2.0 - q) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_1d

# output

```
"""
function d2wdrij2_CubicSpline_1D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 2.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (-3.0 + 4.5 * q) * (h_inv ^ 2) * normalizationconstant_CubicSpline_1D(h_inv)
    elseif q < 2.0
        return 1.5 * (2.0 - q) * (h_inv ^ 2) * normalizationconstant_CubicSpline_1D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
d2wdrij2(r_ij, support)
```

Compute the second derivative of the kernel

# Arguments:

  - `r_ij::PulvisScalar`:    distance between the points
  - `support::PulvisScalar`: support radius

# Returns:

  - second derivative of the kernel

# Example:

```jldoctest
# set cubic kernel
dimension = 2
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_2d = 10.0 * (1.0 / π) / (7.0 * h^2)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = -3.0 * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (-3.0 + 4.5 * q) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.6
q = r_ij / h
w_unnormalized = 1.5 * (2.0 - q) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_2d

# output

```
"""
function d2wdrij2_CubicSpline_2D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 2.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (-3.0 + 4.5 * q) * (h_inv ^ 2) * normalizationconstant_CubicSpline_2D(h_inv)
    elseif q < 2.0
        return 1.5 * (2.0 - q) * (h_inv ^ 2) * normalizationconstant_CubicSpline_2D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
d2wdrij2(r_ij, support)
```

Compute the second derivative of the kernel

# Arguments:

  - `r_ij::PulvisScalar`:    distance between the points
  - `support::PulvisScalar`: support radius

# Returns:

  - second derivative of the kernel

# Example:

```jldoctest
# set cubic kernel
dimension = 3
setkernel(Kernel.CubicSpline, dimension)

# setup
support = 0.8
h = support / 2.0

# normalization constant
normalization_3d = (1.0 / π) / h^3

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = -3.0 * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (-3.0 + 4.5 * q) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.6
q = r_ij / h
w_unnormalized = 1.5 * (2.0 - q) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_3d

# output

```
"""
function d2wdrij2_CubicSpline_3D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 2.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (-3.0 + 4.5 * q) * (h_inv ^ 2) * normalizationconstant_CubicSpline_3D(h_inv)
    elseif q < 2.0
        return 1.5 * (2.0 - q) * (h_inv ^ 2) * normalizationconstant_CubicSpline_3D(h_inv)
    else
        return 0.0
    end
end
