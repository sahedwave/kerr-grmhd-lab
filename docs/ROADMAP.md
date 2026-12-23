# Research completion register

This file is deliberately explicit about what is and is not complete.

## Implemented in v0.1.0
- Analytic Boyer-Lindquist Kerr covariant metric, inverse, determinant, horizons, ergosphere and prograde ISCO.
- SI gravitational length/time scaling.
- General Hamiltonian geodesic ODE integrator using DOP853 and finite-difference metric derivatives.
- Algebraic ideal-GRMHD stress-energy tensor and four-velocity/magnetic-vector helpers.
- Local-frame grey M1 Eddington tensor closure.
- Constant-angular-momentum torus effective-potential ingredients.
- Basic numerical diagnostics, CLI and unit tests.

## Not yet implemented; do not imply otherwise
- Horizon-penetrating Kerr-Schild metric and 3+1 ADM decomposition.
- Conservative 3-D GRMHD PDE evolution, finite-volume reconstruction, HLL/HLLD solver, constrained transport and AMR.
- Fully validated Fishbone-Moncrief torus generator, magnetic vector-potential loops and atmosphere.
- Production SANE/MAD accretion simulations.
- Covariant radiation moment evolution, stiff matter-radiation coupling, frequency-dependent transfer.
- GPU/MPI scaling, production ray-traced camera, synthetic spectra and polarization.
- Benchmark suite and grid-convergence evidence.

## Acceptance gates
Each research module becomes production-ready only after automated tests, published benchmark comparisons, resolution studies, and documented conservation/error budgets pass. Recommended production route is to integrate BHAC or Athena++ as a validated solver backend rather than silently replacing a research-grade GRMHD code with unverified Python numerics.
