# ------------------------------------------------------------------------------
# Equations of state - ideal gas law
# ------------------------------------------------------------------------------

"""
```julia
densitytopressure_IdealGas(ρ, ρ0, c, refdensityfactor, exponent)
```

Convert density to pressure

# Arguments:

  - `ρ::PulvisScalar`:                particle density
  - `ρ0::PulvisScalar`:               initial density
  - `c::PulvisScalar`:                speed of sound
  - `refdensityfactor::PulvisScalar`: reference density factor
  - `exponent::Int`:                  exponent

# Returns:

  - particle pressure

# Example:

```jldoctest
# set equation of state
Pulvis.setequationofstate(EquationOfState.IdealGas)

# setup
c = 3.5
ρ = 0.75

# verify
@assert Pulvis.densitytopressure(ρ, 0.0, c, 0.0, 0) ≈ 9.1875

# output

```
"""
function densitytopressure_IdealGas(
    ρ::PulvisScalar,
    ρ0::PulvisScalar,
    c::PulvisScalar,
    refdensityfactor::PulvisScalar,
    exponent::Int,
)
    return c^2 * ρ
end

"""
```julia
pressuretodensity_IdealGas(p, ρ0, c, refdensityfactor, exponent)
```

Convert pressure to density

# Arguments:

  - `p::PulvisScalar`:                particle pressure
  - `ρ0::PulvisScalar`:               initial density
  - `c::PulvisScalar`:                speed of sound
  - `refdensityfactor::PulvisScalar`: reference density factor
  - `exponent::Int`:                  exponent

# Returns:

  - particle density

# Example:

```jldoctest
# set equation of state
Pulvis.setequationofstate(EquationOfState.IdealGas)

# setup
c = 3.5
p = 1.8
ρ0 = 0.4

# verify
@assert Pulvis.pressuretodensity(p, ρ0, c, 0.0, 0) ≈ 0.146938775

# output

```
"""
function pressuretodensity_IdealGas(
    p::PulvisScalar,
    ρ0::PulvisScalar,
    c::PulvisScalar,
    refdensityfactor::PulvisScalar,
    exponent::Int,
)
    return p / c^2
end

"""
```julia
densitytoenergy_IdealGas(ρ, m, ρ0, c, refdensityfactor, exponent)
```

Convert density to energy

# Arguments:

  - `ρ::PulvisScalar`:                particle density
  - `m::PulvisScalar`:                particle mass
  - `ρ0::PulvisScalar`:               initial density
  - `c::PulvisScalar`:                speed of sound
  - `refdensityfactor::PulvisScalar`: reference density factor
  - `exponent::Int`:                  exponent

# Returns:

  - particle energy

# Example:

```jldoctest
# set equation of state
Pulvis.setequationofstate(EquationOfState.IdealGas)

# setup
c = 3.5
ρ = 0.75
m = 1.3
ρ0 = 0.4

# verify
@assert Pulvis.densitytoenergy(ρ, m, ρ0, c, 0.0, 0) ≈ -0.2752956873e2

# output

```
"""
function densitytoenergy_IdealGas(
    ρ::PulvisScalar,
    m::PulvisScalar,
    ρ0::PulvisScalar,
    c::PulvisScalar,
    refdensityfactor::PulvisScalar,
    exponent::Int,
)
    return -c^2 * m * log(m^2 / (ρ0 * ρ))
end
