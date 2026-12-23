# Kerr GRMHD Lab

A reproducible Python research framework for general-relativistic black-hole accretion physics.

**Target system:** a single Kerr black hole with reference parameters $M=10M_\odot$, $a_*=0.9$, and $Q=0$. The code uses geometrized units internally ($G=c=M=1$) and converts diagnostics to SI.

## Scientific scope and status

The repository is designed around:
- Kerr spacetime geometry and invariant checks;
- timelike/null geodesics and ray tracing;
- relativistic hydrodynamic and ideal-GRMHD conservative variables;
- analytic Fishbone-Moncrief hydrodynamic torus initial data (constant specific angular momentum);
- radiation moment equations and transfer post-processing;
- reproducible validation, diagnostics, and visualization.

This repository distinguishes implemented and tested components from research modules that still require a production GRMHD backend. A Python framework is not, by itself, a validated production 3-D GRMHD solver. An analytic, unmagnetized Fishbone-Moncrief torus initializer and plotting example are now included. Production turbulent SANE/MAD simulations should be run with a validated code such as BHAC or Athena++ and analyzed through this framework until a solver backend passes the full validation suite.

## Quick start

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
pytest
python -m kerrgrmhd.cli inspect
python -m kerrgrmhd.cli geodesic --r0 20 --nsteps 2000
python examples/plot_fishbone_moncrief.py
```

## Coordinate and sign conventions

Metric signature is $(-,+,+,+)$. The analytic Kerr metric is provided in Boyer-Lindquist coordinates for invariant tests and geodesic work. Horizon-penetrating Kerr-Schild coordinates are required for future near-horizon GRMHD evolution; Boyer-Lindquist coordinates are singular at the horizon and must not be used for an evolution domain crossing it.

## Physical model

The intended fluid model is ideal GRMHD with
$\nabla_\mu(\rho u^\mu)=0$,
$\nabla_\mu T^{\mu\nu}=0$, and
$\nabla_\mu {}^*F^{\mu\nu}=0$,
with $F^{\mu\nu}u_\nu=0$ in the ideal-MHD limit. Radiation is coupled by
$\nabla_\mu T^{\mu\nu}=G^\nu$ and
$\nabla_\mu R^{\mu\nu}=-G^\nu$.
The implemented equations, closures, and approximations are documented in `docs/PHYSICS.md`.

## Important limitations

- No claim of a complete production GRMHD or radiation-MHD solver is made until conservative evolution, constrained transport, primitive recovery, radiation coupling, convergence, and benchmark tests are implemented and passed.
- Hawking emission for a stellar-mass black hole is negligible for this accretion problem; quantum gravity and dynamical spacetime are outside the classical fixed-Kerr model.
- Numerical results are only scientifically meaningful when accompanied by resolution studies, conservation budgets, and benchmark comparisons.

## Citation

Please cite the repository release and relevant upstream solver papers when using results. See `CITATION.cff`.
