# ------------------------------------------------------------------------------
# Equations of state - ideal gas law
# ------------------------------------------------------------------------------

"""
```julia
densitytopressure(, equationofstate, ρ, ρ0, c, refdensityfactor, exponent)
```

Convert density to pressure

# Arguments:

  - `equationofstate::EquationOfState.Type`: equation of state type
  - `ρ::PulvisScalar`:                       particle density
  - `ρ0::PulvisScalar`:                      initial density
  - `c::PulvisScalar`:                       speed of sound
  - `refdensityfactor::PulvisScalar`:        reference density factor
  - `exponent::Int`:                         exponent

# Returns:

  - particle pressure

# Example:

```jldoctest
# equation of state
equationofstate = EquationOfState.IdealGas

# setup
c = 3.5
ρ = 0.75

# verify
@assert Pulvis.densitytopressure(equationofstate, ρ, 0.0, c, 0.0, 0) ≈ 9.1875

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
pressuretodensity(equationofstate, p, ρ0, c, refdensityfactor, exponent)
```

Convert pressure to density

# Arguments:

  - `equationofstate::EquationOfState.Type`: equation of state type
  - `p::PulvisScalar`:                       particle pressure
  - `ρ0::PulvisScalar`:                      initial density
  - `c::PulvisScalar`:                       speed of sound
  - `refdensityfactor::PulvisScalar`:        reference density factor
  - `exponent::Int`:                         exponent

# Returns:

  - particle density

# Example:

```jldoctest
# equation of state
equationofstate = EquationOfState.IdealGas

# setup
c = 3.5
p = 1.8
ρ0 = 0.4

# verify
@assert Pulvis.pressuretodensity(equationofstate, p, ρ0, c, 0.0, 0) ≈ 0.146938775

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
densitytoenergy(equationofstate, ρ, m, ρ0, c, refdensityfactor, exponent)
```

Convert density to energy

# Arguments:

  - `equationofstate::EquationOfState.Type`: equation of state type
  - `ρ::PulvisScalar`:                       particle density
  - `m::PulvisScalar`:                       particle mass
  - `ρ0::PulvisScalar`:                      initial density
  - `c::PulvisScalar`:                       speed of sound
  - `refdensityfactor::PulvisScalar`:        reference density factor
  - `exponent::Int`:                         exponent

# Returns:

  - particle energy

# Example:

```jldoctest
# set equation of state
equationofstate = EquationOfState.IdealGas

# setup
c = 3.5
ρ = 0.75
m = 1.3
ρ0 = 0.4

# verify
@assert Pulvis.densitytoenergy(equationofstate, ρ, m, ρ0, c, 0.0, 0) ≈ -0.2752956873e2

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
