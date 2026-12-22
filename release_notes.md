# Release Notes

## Current Development

Current development includes:

* Added initial smoothed particle hydrodynamics (SPH) implementation, with
    - Cubic and quintic spline kernels in 1, 2, and 3 spatial dimensions
    - General tait and Ideal Gas equations of state
    - Monagahn and Adami momentum formulations
    - Standard, generalized, and 'none' transport velocity formulations
    - Semi-implicit Euler and velocity Verlet time integrators
    - Support for Neumann and Dirichlet open boundary conditions
    - Support for fluid phase, open boundary, and boundary particles
    - Support for parallel computation on the CPU (via threads) or GPU (via CUDA)
    - Partial parsing of 4C input files for simulation setup
