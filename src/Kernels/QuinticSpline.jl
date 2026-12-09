# ------------------------------------------------------------------------------
# Kernel functions - quintic spline
# ------------------------------------------------------------------------------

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
# set quintic kernel
dimension = 3
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# verify
@assert Pulvis.smoothinglength(support) ≈ h

# output

```
"""
function smoothinglength_QuinticSpline(support::PulvisScalar)
    # support / 3.0
    return 0.3333333333333333 * support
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0
h_inv = 1.0 / h

# normalization constant
normalization_1d = 1.0 / (120.0 * h)

# verify
@assert Pulvis.normalizationconstant(h_inv) ≈ normalization_1d

# output

```
"""
function normalizationconstant_QuinticSpline_1D(h_inv::PulvisScalar)
    # h_inv / 120.0
    return 0.0083333333333333 * h_inv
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0
h_inv = 1.0 / h

# normalization constant
normalization_2d = 7.0 * (1.0 / π) / (478.0 * h^2)

# verify
@assert Pulvis.normalizationconstant(h_inv) ≈ normalization_2d

# output

```
"""
function normalizationconstant_QuinticSpline_2D(h_inv::PulvisScalar)
    # (7.0 / 478.0) / π * h_inv^2
    return 0.0046614418478797 * h_inv ^ 2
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0
h_inv = 1.0 / h

# normalization constant
normalization_3d = 3.0 * (1.0 / π) / (359.0 * h^3)

# verify
@assert Pulvis.normalizationconstant(h_inv) ≈ normalization_3d

# output

```
"""
function normalizationconstant_QuinticSpline_3D(h_inv::PulvisScalar)
    # (3.0 / 359.0) / π * h_inv^3
    return 0.0026599711937364 * h_inv ^ 3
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_1d = 1.0 / (120.0 * h)

# verify
w_unnormalized = 66.0
@assert Pulvis.w0(support) ≈ w_unnormalized * normalization_1d

# output

```
"""
function w0_QuinticSpline_1D(support::PulvisScalar)
    return 66.0 * normalizationconstant_QuinticSpline_1D(3.0 / support)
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_2d = 7.0 * (1.0 / π) / (478.0 * h^2)

# verify
w_unnormalized = 66.0
@assert Pulvis.w0(support) ≈ w_unnormalized * normalization_2d

# output

```
"""
function w0_QuinticSpline_2D(support::PulvisScalar)
    return 66.0 * normalizationconstant_QuinticSpline_2D(3.0 / support)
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_3d = 3.0 * (1.0 / π) / (359.0 * h^3)

# verify
w_unnormalized = 66.0
@assert Pulvis.w0(support) ≈ w_unnormalized * normalization_3d

# output

```
"""
function w0_QuinticSpline_3D(support::PulvisScalar)
    return 66.0 * normalizationconstant_QuinticSpline_3D(3.0 / support)
end

"""
```julia
w(rij, support)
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_1d = 1.0 / (120.0 * h)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 66.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (3.0 - q)^5 - 6.0 * (2.0 - q)^5 + 15.0 * (1.0 - q)^5
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.5
q = r_ij / h
w_unnormalized = (3.0 - q)^5 - 6.0 * (2.0 - q)^5
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.8
q = r_ij / h
w_unnormalized = (3.0 - q)^5
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.9
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_1d

# output

```
"""
function w_QuinticSpline_1D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 3.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return ((3.0 - q)^5 - 6.0 * (2.0 - q)^5 + 15.0 * (1.0 - q)^5) *
               normalizationconstant_QuinticSpline_1D(h_inv)
    elseif q < 2.0
        return ((3.0 - q)^5 - 6.0 * (2.0 - q)^5) *
               normalizationconstant_QuinticSpline_1D(h_inv)
    elseif q < 3.0
        return (3.0 - q)^5 * normalizationconstant_QuinticSpline_1D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
w(rij, support)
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_2d = 7.0 * (1.0 / π) / (478.0 * h^2)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 66.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (3.0 - q)^5 - 6.0 * (2.0 - q)^5 + 15.0 * (1.0 - q)^5
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.5
q = r_ij / h
w_unnormalized = (3.0 - q)^5 - 6.0 * (2.0 - q)^5
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.8
q = r_ij / h
w_unnormalized = (3.0 - q)^5
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.9
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_2d

# output

```
"""
function w_QuinticSpline_2D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 3.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return ((3.0 - q)^5 - 6.0 * (2.0 - q)^5 + 15.0 * (1.0 - q)^5) *
               normalizationconstant_QuinticSpline_2D(h_inv)
    elseif q < 2.0
        return ((3.0 - q)^5 - 6.0 * (2.0 - q)^5) *
               normalizationconstant_QuinticSpline_2D(h_inv)
    elseif q < 3.0
        return (3.0 - q)^5 * normalizationconstant_QuinticSpline_2D(h_inv)
    else
        return 0.0
    end
end

"""
```julia
w(rij, support)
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_3d = 3.0 * (1.0 / π) / (359.0 * h^3)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 66.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (3.0 - q)^5 - 6.0 * (2.0 - q)^5 + 15.0 * (1.0 - q)^5
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.5
q = r_ij / h
w_unnormalized = (3.0 - q)^5 - 6.0 * (2.0 - q)^5
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.8
q = r_ij / h
w_unnormalized = (3.0 - q)^5
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.9
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.w(r_ij, support) ≈ w_unnormalized * normalization_3d

# output

```
"""
function w_QuinticSpline_3D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 3.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return ((3.0 - q)^5 - 6.0 * (2.0 - q)^5 + 15.0 * (1.0 - q)^5) *
               normalizationconstant_QuinticSpline_3D(h_inv)
    elseif q < 2.0
        return ((3.0 - q)^5 - 6.0 * (2.0 - q)^5) *
               normalizationconstant_QuinticSpline_3D(h_inv)
    elseif q < 3.0
        return (3.0 - q)^5 * normalizationconstant_QuinticSpline_3D(h_inv)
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_1d = 1.0 / (120.0 * h)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4 - 75.0 * (1.0 - q)^4) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.5
q = r_ij / h
w_unnormalized = (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.8
q = r_ij / h
w_unnormalized = -5.0 * (3.0 - q)^4 * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.9
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_1d

# output

```
"""
function dwdrij_QuinticSpline_1D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 3.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4 - 75.0 * (1.0 - q)^4) *
               h_inv *
               normalizationconstant_QuinticSpline_1D(h_inv)
    elseif q < 2.0
        return (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4) *
               h_inv *
               normalizationconstant_QuinticSpline_1D(h_inv)
    elseif q < 3.0
        return -5.0 * (3.0 - q)^4 * h_inv * normalizationconstant_QuinticSpline_1D(h_inv)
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_2d = 7.0 * (1.0 / π) / (478.0 * h^2)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4 - 75.0 * (1.0 - q)^4) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.5
q = r_ij / h
w_unnormalized = (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.8
q = r_ij / h
w_unnormalized = -5.0 * (3.0 - q)^4 * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.9
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_2d

# output

```
"""
function dwdrij_QuinticSpline_2D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 3.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4 - 75.0 * (1.0 - q)^4) *
               h_inv *
               normalizationconstant_QuinticSpline_2D(h_inv)
    elseif q < 2.0
        return (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4) *
               h_inv *
               normalizationconstant_QuinticSpline_2D(h_inv)
    elseif q < 3.0
        return -5.0 * (3.0 - q)^4 * h_inv * normalizationconstant_QuinticSpline_2D(h_inv)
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
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_3d = 3.0 * (1.0 / π) / (359.0 * h^3)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.2
q = r_ij / h
w_unnormalized = (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4 - 75.0 * (1.0 - q)^4) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.5
q = r_ij / h
w_unnormalized = (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4) * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.8
q = r_ij / h
w_unnormalized = -5.0 * (3.0 - q)^4 * (1.0 / h)
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.9
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.dwdrij(r_ij, support) ≈ w_unnormalized * normalization_3d

# output

```
"""
function dwdrij_QuinticSpline_3D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 3.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4 - 75.0 * (1.0 - q)^4) *
               h_inv *
               normalizationconstant_QuinticSpline_3D(h_inv)
    elseif q < 2.0
        return (-5.0 * (3.0 - q)^4 + 30.0 * (2.0 - q)^4) *
               h_inv *
               normalizationconstant_QuinticSpline_3D(h_inv)
    elseif q < 3.0
        return -5.0 * (3.0 - q)^4 * h_inv * normalizationconstant_QuinticSpline_3D(h_inv)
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
# set kernel
dimension = 1
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_1d = 1.0 / (120.0 * h)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = -4000.0 / 3.0
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.2
q = r_ij / h
w_unnormalized =
    (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3 + 300.0 * (1.0 - q)^3) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.5
q = r_ij / h
w_unnormalized = (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 20.0 * (3.0 - q)^3 * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_1d

r_ij = 0.9
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_1d

# output

```
"""
function d2wdrij2_QuinticSpline_1D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 3.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3 + 300.0 * (1.0 - q)^3) *
               (h_inv ^ 2) *
               normalizationconstant_QuinticSpline_1D(h_inv)
    elseif q < 2.0
        return (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3) *
               (h_inv ^ 2) *
               normalizationconstant_QuinticSpline_1D(h_inv)
    elseif q < 3.0
        return 20.0 *
               (3.0 - q)^3 *
               (h_inv ^ 2) *
               normalizationconstant_QuinticSpline_1D(h_inv)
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
# set kernel
dimension = 2
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_2d = 7.0 * (1.0 / π) / (478.0 * h^2)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = -4000.0 / 3.0
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.2
q = r_ij / h
w_unnormalized =
    (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3 + 300.0 * (1.0 - q)^3) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.5
q = r_ij / h
w_unnormalized = (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 20.0 * (3.0 - q)^3 * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_2d

r_ij = 0.9
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_2d

# output

```
"""
function d2wdrij2_QuinticSpline_2D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 3.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3 + 300.0 * (1.0 - q)^3) *
               (h_inv ^ 2) *
               normalizationconstant_QuinticSpline_2D(h_inv)
    elseif q < 2.0
        return (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3) *
               (h_inv ^ 2) *
               normalizationconstant_QuinticSpline_2D(h_inv)
    elseif q < 3.0
        return 20.0 *
               (3.0 - q)^3 *
               (h_inv ^ 2) *
               normalizationconstant_QuinticSpline_2D(h_inv)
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
# set kernel
dimension = 3
setkernel(Kernel.QuinticSpline, dimension)

# setup
support = 0.9
h = support / 3.0

# normalization constant
normalization_3d = 3.0 * (1.0 / π) / (359.0 * h^3)

# verify
r_ij = 0.0
q = r_ij / h
w_unnormalized = -4000.0 / 3.0
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.2
q = r_ij / h
w_unnormalized =
    (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3 + 300.0 * (1.0 - q)^3) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.5
q = r_ij / h
w_unnormalized = (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3) * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.8
q = r_ij / h
w_unnormalized = 20.0 * (3.0 - q)^3 * (1.0 / h^2)
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_3d

r_ij = 0.9
q = r_ij / h
w_unnormalized = 0.0
@assert Pulvis.d2wdrij2(r_ij, support) ≈ w_unnormalized * normalization_3d

# output

```
"""
function d2wdrij2_QuinticSpline_3D(r_ij::PulvisScalar, support::PulvisScalar)
    h_inv = 3.0 / support
    q = r_ij * h_inv

    if q < 1.0
        return (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3 + 300.0 * (1.0 - q)^3) *
               (h_inv ^ 2) *
               normalizationconstant_QuinticSpline_3D(h_inv)
    elseif q < 2.0
        return (20.0 * (3.0 - q)^3 - 120.0 * (2.0 - q)^3) *
               (h_inv ^ 2) *
               normalizationconstant_QuinticSpline_3D(h_inv)
    elseif q < 3.0
        return 20.0 *
               (3.0 - q)^3 *
               (h_inv ^ 2) *
               normalizationconstant_QuinticSpline_3D(h_inv)
    else
        return 0.0
    end
end
