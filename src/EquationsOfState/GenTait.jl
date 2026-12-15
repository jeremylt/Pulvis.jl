# ------------------------------------------------------------------------------
# Equations of state - gen tait
# ------------------------------------------------------------------------------

"""
```julia
densitytopressure(equationofstate, ρ, ρ0, c, refdensityfactor, exponent)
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
equationofstate = EquationOfState.GenTait

# setup
c = 3.5
refdensityfactor = 0.9
ρ = 0.75
ρ0 = 0.4

# verify
exponent = 7
@assert Pulvis.densitytopressure(equationofstate, ρ, ρ0, c, refdensityfactor, exponent) ≈
        0.5640046918e2
exponent = 1
@assert Pulvis.densitytopressure(equationofstate, ρ, ρ0, c, refdensityfactor, exponent) ≈
        0.47775e1

# output

```
"""
function densitytopressure_GenTait(
    ρ::PulvisScalar,
    ρ0::PulvisScalar,
    c::PulvisScalar,
    refdensityfactor::PulvisScalar,
    exponent::Int,
)
    if exponent == 1
        return c^2 * (ρ - refdensityfactor * ρ0)
    else
        p0 = c^2 * ρ0 / exponent
        return p0 * ((ρ / ρ0)^exponent - refdensityfactor)
    end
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
equationofstate = EquationOfState.GenTait

# setup
c = 3.5
refdensityfactor = 0.9
p = 1.8
ρ0 = 0.4

# verify
exponent = 7
@assert Pulvis.pressuretodensity(equationofstate, p, ρ0, c, refdensityfactor, exponent) ≈
        0.477832244
exponent = 1
@assert Pulvis.pressuretodensity(equationofstate, p, ρ0, c, refdensityfactor, exponent) ≈
        0.506938775

# output

```
"""
function pressuretodensity_GenTait(
    p::PulvisScalar,
    ρ0::PulvisScalar,
    c::PulvisScalar,
    refdensityfactor::PulvisScalar,
    exponent::Int,
)
    if exponent == 1
        return p / c^2 + refdensityfactor * ρ0
    else
        p0 = c^2 * ρ0 / exponent
        return ρ0 * (p / p0 + refdensityfactor)^(1.0 / exponent)
    end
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
equationofstate = EquationOfState.GenTait

# setup
c = 3.5
refdensityfactor = 0.9
ρ = 0.75
m = 1.3
ρ0 = 0.4

# verify
exponent = 7
@assert Pulvis.densitytoenergy(equationofstate, ρ, m, ρ0, c, refdensityfactor, exponent) ≈
        0.1999413554e2
exponent = 1
@assert Pulvis.densitytoenergy(equationofstate, ρ, m, ρ0, c, refdensityfactor, exponent) ≈
        -0.5553068732e1

# output

```
"""
function densitytoenergy_GenTait(
    ρ::PulvisScalar,
    m::PulvisScalar,
    ρ0::PulvisScalar,
    c::PulvisScalar,
    refdensityfactor::PulvisScalar,
    exponent::Int,
)
    if exponent == 1
        return -c^2 * m * (log(m^2 / (ρ0 * ρ)) - refdensityfactor * (1.0 + ρ0 / ρ))
    else
        p0 = c^2 * ρ0 / exponent
        return -p0 * (
            (1.0 / (1 - exponent)) * (m / (ρ0^exponent * ρ^(1 - exponent)) + m / ρ0) -
            refdensityfactor * (m / ρ0 + m / ρ)
        )
    end
end
