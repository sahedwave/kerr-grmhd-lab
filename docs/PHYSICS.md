# Physics model, equations and numerical scope

## Fixed background

The spacetime is a vacuum Kerr solution with mass M and angular momentum J=aM. In geometrized units G=c=M=1, the dimensionless spin is a*=a/M. Charge is zero. The reference configuration uses a*=0.9. Backreaction of the accretion flow on the metric is neglected.

In Boyer-Lindquist coordinates (t,r,theta,phi), define Sigma=r^2+a^2 cos^2(theta) and Delta=r^2-2Mr+a^2. The metric signature is (-,+,+,+). The event horizon is r+=M+sqrt(M^2-a^2). Boyer-Lindquist coordinates are singular at Delta=0; use ingoing Kerr-Schild coordinates for any horizon-crossing evolution.

## Ideal GRMHD

Mass conservation:
\[
\nabla_\mu(\rho u^\mu)=0.
\]
Total fluid-plus-field stress-energy:
\[
T^{\mu\nu}=(\rho h+b^2)u^\mu u^\nu
 +(p+b^2/2)g^{\mu\nu}-b^\mu b^\nu.
\]
Energy-momentum conservation on a fixed background is \nabla_\mu T^{\mu\nu}=0. The induction constraint is \nabla_\mu {}^*F^{\mu\nu}=0 and ideal conductivity requires F^{\mu\nu}u_\nu=0. Here b^mu is the comoving magnetic four-vector with 4-pi absorbed. Gamma-law EOS: p=(Gamma-1)u_int and h=1+(u_int+p)/rho.

A production solver additionally needs a conservative 3+1 formulation, robust primitive recovery, a shock-capturing Riemann solver, constrained transport (or a divergence-cleaning method with demonstrated control), metric source terms, floors/ceilings with reported mass/energy injection, and convergence tests. These PDE evolution components are not claimed implemented by the current Python algebraic modules.

## Radiation

The coupled equations are \nabla_mu T_fluid+EM^{mu nu}=G^nu and \nabla_mu R^{mu nu}=-G^nu. The present M1 function implements only the Levermore algebraic Eddington tensor in a local orthonormal frame. A full radiation-MHD calculation must implement the covariant moment evolution, a documented closure, comoving-frame opacities/emissivities, stiff source integration, and total matter-radiation energy-momentum accounting. Frequency-dependent transfer and ray tracing are separate modules.

## Geodesics

The geodesic integrator uses the Hamiltonian H=1/2 g^{mu nu} p_mu p_nu. Timelike trajectories have H=-1/2 for unit rest mass; null trajectories have H=0. The integrator uses finite-difference metric derivatives and DOP853. It is intended for verification and exploratory trajectories; specialized separable integrators are preferred for high-accuracy photon imaging.

## Accretion torus

`build_fishbone_moncrief_torus` now constructs an axisymmetric, unmagnetized Fishbone-Moncrief equilibrium for a constant specific angular momentum. The angular momentum is fixed by the prograde circular-geodesic condition at the requested pressure-maximum radius. The inner zero-pressure surface defines W_in=ln(-u_t), and the relativistic polytropic EOS is inverted using h=exp(W_in-W), p=kappa*rho^Gamma, and h=1+Gamma*p/((Gamma-1)*rho). The returned arrays contain rho, pressure, internal-energy density and specific enthalpy on a (theta,r) grid.

This is analytic hydrodynamic initial data, not a time-dependent accretion calculation. The `mass_proxy` property is a coordinate-grid integral and is not the proper rest mass; a proper-volume integral must include the spatial metric determinant and lapse/foliation convention. Magnetic-loop seeding, atmosphere prescription, 3-D perturbations, equilibrium residual checks, and evolution remain separate tasks.

## Validation required before scientific production runs

1. Metric inverse, determinant, horizon, and limiting Schwarzschild checks.
2. Timelike/null geodesic Hamiltonian constraint convergence under step refinement.
3. Relativistic hydrodynamic shock tubes and relativistic MHD wave tests.
4. Bondi/Michel spherical accretion and stationary torus equilibrium.
5. SANE/MAD long-time tests, magnetic-flux diagnostics and resolution convergence.
6. Radiation diffusion/free-streaming limits and total energy-momentum conservation.
7. Ray-tracing tests against analytic Schwarzschild/Kerr lensing and redshift benchmarks.
8. Grid convergence, boundary-flux accounting, and reproducible configuration provenance.

No simulation should be called research-grade solely because it runs. Report resolution, reconstruction, Riemann solver, CFL, floors, boundary conditions, conservation residuals, and uncertainty.
