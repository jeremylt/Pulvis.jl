# ------------------------------------------------------------------------------
# Pulvis settings
# ------------------------------------------------------------------------------

settings = PulvisSettings(
    Kernel.CubicSpline,
    1,
    EquationOfState.GenTait,
    MomentumFormulation.Adami,
    InteractionModel.SPH,
    TimeIntegrator.SemiImplicitEuler,
    false,
)

# default kernel - cubic spline
setkernel(Kernel.CubicSpline, 1)

# Default kernel - GenTait
setequationofstate(EquationOfState.GenTait)

# Default momentum formulation - Adami
setmomentumformulation(MomentumFormulation.Adami)

# Default interaction model - SPH
setinteractionmodel(InteractionModel.SPH)

# Default time integrator - Velocity Verlet
settimeintegrator(TimeIntegrator.VelocityVerlet)

# Default computation space - CPU
setdevicecomputation(false)
