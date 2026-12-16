# ------------------------------------------------------------------------------
# Test suite
# ------------------------------------------------------------------------------

using Test, Documenter, Pulvis
DocMeta.setdocmeta!(Pulvis, :DocTestSetup, :(using Pulvis, LinearAlgebra); recursive = true)

# ------------------------------------------------------------------------------
# Documentation tests
# ------------------------------------------------------------------------------

@testset "  documentation tests                               " begin
    doctest(Pulvis; manual = false)
end

# ------------------------------------------------------------------------------
# SPH 2D Open Boundary Straight Channel example
# ------------------------------------------------------------------------------

@testset "  ex001: SPH 2D Open Boundary Straight Channel, CPU " begin
    usedevice = false

    include("../examples/ex001_sph_2d_openboundary_straight_channel.jl")
    
    @test length(statedata) == 10 
end

@testset "  ex001: SPH 2D Open Boundary Straight Channel, GPU " begin
    usedevice = true

    include("../examples/ex001_sph_2d_openboundary_straight_channel.jl")
    
    @test length(statedata) == 10 
end

# ------------------------------------------------------------------------------
