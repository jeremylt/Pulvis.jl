# Pulvis

Automatic Differentiated, GPU Enabled Particle Physics

## Introduction

Smoothed particle hydrodynamics (SPH) simulations are commonly used in many problems modeling fluid dynamics or fluid-solid interaction.
These simulations can be tricky to implement on the GPU due to irregular data access patterns.
Pulvis addresses this by splitting the work by particle, which results in marginally increased additional computation but allows full parallelization by particle without atomic write operations.

This package is automatic differentiation (AD) enabled via Enzyme.jl, which operates at the LLVM level to provide optimized derivatives of the source via LLVM Intermediate Representation (IR).
The derivatives will enable Pulvis particle simulations to be incorporated in wider optimization workflows.

## Contents

```@contents
Pages = [
    "background.md",
    "examples.md",
    "public.md",
    "private.md",
    "release_notes.md"
]
Depth = 1
```
