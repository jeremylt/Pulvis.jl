# ------------------------------------------------------------------------------
# Kernel shape functions
# ------------------------------------------------------------------------------

# source files
include("Kernels/CubicSpline.jl")
include("Kernels/QuinticSpline.jl")

# dispatch based upon kernel shape and dimension
@inline function smoothinglength(shape::Kernel.Shape, dimension::Int, support::PulvisScalar)
    if shape == Kernel.CubicSpline
        return smoothinglength_CubicSpline(support)
    else
        return smoothinglength_QuinticSpline(support)
    end
end

@inline function normalizationconstant(
    shape::Kernel.Shape,
    dimension::Int,
    h_inv::PulvisScalar,
)
    if shape == Kernel.CubicSpline
        if dimension == 1
            return normalizationconstant_CubicSpline_1D(h_inv)
        elseif dimension == 2
            return normalizationconstant_CubicSpline_2D(h_inv)
        else
            return normalizationconstant_CubicSpline_3D(h_inv)
        end
    else
        if dimension == 1
            return normalizationconstant_QuinticSpline_1D(h_inv)
        elseif dimension == 2
            return normalizationconstant_QuinticSpline_2D(h_inv)
        else
            return normalizationconstant_QuinticSpline_3D(h_inv)
        end
    end
end

@inline function w0(shape::Kernel.Shape, dimension::Int, support::PulvisScalar)
    if shape == Kernel.CubicSpline
        if dimension == 1
            return w0_CubicSpline_1D(support)
        elseif dimension == 2
            return w0_CubicSpline_2D(support)
        else
            return w0_CubicSpline_3D(support)
        end
    else
        if dimension == 1
            return w0_QuinticSpline_1D(support)
        elseif dimension == 2
            return w0_QuinticSpline_2D(support)
        else
            return w0_QuinticSpline_3D(support)
        end
    end
end

@inline function w(
    shape::Kernel.Shape,
    dimension::Int,
    r_ij::PulvisScalar,
    support::PulvisScalar,
)
    if shape == Kernel.CubicSpline
        if dimension == 1
            return w_CubicSpline_1D(r_ij, support)
        elseif dimension == 2
            return w_CubicSpline_2D(r_ij, support)
        else
            return w_CubicSpline_3D(r_ij, support)
        end
    else
        if dimension == 1
            return w_QuinticSpline_1D(r_ij, support)
        elseif dimension == 2
            return w_QuinticSpline_2D(r_ij, support)
        else
            return w_QuinticSpline_3D(r_ij, support)
        end
    end
end

@inline function dwdrij(
    shape::Kernel.Shape,
    dimension::Int,
    r_ij::PulvisScalar,
    support::PulvisScalar,
)
    if shape == Kernel.CubicSpline
        if dimension == 1
            return dwdrij_CubicSpline_1D(r_ij, support)
        elseif dimension == 2
            return dwdrij_CubicSpline_2D(r_ij, support)
        else
            return dwdrij_CubicSpline_3D(r_ij, support)
        end
    else
        if dimension == 1
            return dwdrij_QuinticSpline_1D(r_ij, support)
        elseif dimension == 2
            return dwdrij_QuinticSpline_2D(r_ij, support)
        else
            return dwdrij_QuinticSpline_3D(r_ij, support)
        end
    end
end

@inline function d2wdrij2(
    shape::Kernel.Shape,
    dimension::Int,
    r_ij::PulvisScalar,
    support::PulvisScalar,
)
    if shape == Kernel.CubicSpline
        if dimension == 1
            return d2wdrij2_CubicSpline_1D(r_ij, support)
        elseif dimension == 2
            return d2wdrij2_CubicSpline_2D(r_ij, support)
        else
            return d2wdrij2_CubicSpline_3D(r_ij, support)
        end
    else
        if dimension == 1
            return d2wdrij2_QuinticSpline_1D(r_ij, support)
        elseif dimension == 2
            return d2wdrij2_QuinticSpline_2D(r_ij, support)
        else
            return d2wdrij2_QuinticSpline_3D(r_ij, support)
        end
    end
end

@inline function gradwij!(
    shape::Kernel.Shape,
    dimension::Int,
    r_ij::PulvisScalar,
    support::PulvisScalar,
    e_ij::AbstractArray{PulvisScalar},
    gradW_ij::AbstractArray{PulvisScalar},
)
    if shape == Kernel.CubicSpline
        if dimension == 1
            return gradwij_CubicSpline_1D!(r_ij, support, e_ij, gradW_ij)
        elseif dimension == 2
            return gradwij_CubicSpline_2D!(r_ij, support, e_ij, gradW_ij)
        else
            return gradwij_CubicSpline_3D!(r_ij, support, e_ij, gradW_ij)
        end
    else
        if dimension == 1
            return gradwij_QuinticSpline_1D!(r_ij, support, e_ij, gradW_ij)
        elseif dimension == 2
            return gradwij_QuinticSpline_2D!(r_ij, support, e_ij, gradW_ij)
        else
            return gradwij_QuinticSpline_3D!(r_ij, support, e_ij, gradW_ij)
        end
    end
end
