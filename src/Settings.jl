# ------------------------------------------------------------------------------
# Pulvis settings
# ------------------------------------------------------------------------------

# settings object
struct PulvisSettings
    kernelshape::Kernel.Shape
    dimension::Int
    equationofstate::EquationOfState.Type
    momentumformulation::MomentumFormulation.Type
    interactionmodel::InteractionModel.Type
    timeintegrator::TimeIntegrator.Type
    usedevice::Bool
end

# default kernel - cubic spline
# Default kernel - GenTait
# Default momentum formulation - Adami
# Default interaction model - SPH
# Default time integrator - Velocity Verlet
# Default computation space - CUDA
settings = PulvisSettings(
    Kernel.CubicSpline,
    1,
    EquationOfState.GenTait,
    MomentumFormulation.Adami,
    InteractionModel.SPH,
    TimeIntegrator.VelocityVerlet,
    setdevicecomputation(true),
)

function setpulvissettings(
    kernelshape::Kernel.Shape,
    dimension::Int,
    equationofstate::EquationOfState.Type,
    momentumformulation::MomentumFormulation.Type,
    interactionmodel::InteractionModel.Type,
    timeintegrator::TimeIntegrator.Type,
    usedevice::Bool,
)
    global settings = PulvisSettings(
        kernelshape,
        dimension,
        equationofstate,
        momentumformulation,
        interactionmodel,
        timeintegrator,
        setdevicecomputation(usedevice),
    )
    return nothing
end
