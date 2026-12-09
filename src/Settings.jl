# ------------------------------------------------------------------------------
# Pulvis settings
# ------------------------------------------------------------------------------

settings = PulvisSettings(
    Kernel.CubicSpline,
    EquationOfState.GenTait,
    MomentumFormulation.Adami,
    InteractionModel.SPH,
    TimeIntegrator.SemiImplicitEuler,
    false,
)

# default kernel - cubic spline
setkernelshape(Kernel.CubicSpline)

# Default kernel - GenTait
setequationofstate(EquationOfState.GenTait)

# Default momentum formulation - Adami
setmomentumformulation(MomentumFormulation.Adami)

# Default interaction model - SPH
setinteractionmodel(InteractionModel.SPH)

# Default time integrator - semi-implicit Euler
settimeintegrator(TimeIntegrator.SemiImplicitEuler)

# Default computation space - CPU
setdevicecomputation(false)
