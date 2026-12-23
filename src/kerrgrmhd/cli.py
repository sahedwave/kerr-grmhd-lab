"""Command-line inspection and geodesic utilities."""
from __future__ import annotations
import argparse
import numpy as np
from .spacetime.kerr import reference_black_hole, geometric_scales
from .geodesics import integrate_geodesic, null_momentum_from_local, hamiltonian

def main():
    parser = argparse.ArgumentParser(prog="kerrgrmhd")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("inspect", help="Print reference Kerr black-hole parameters.")
    geo = sub.add_parser("geodesic", help="Integrate a sample null geodesic.")
    geo.add_argument("--r0", type=float, default=20.0)
    geo.add_argument("--nsteps", type=int, default=2000)
    geo.add_argument("--affine-end", type=float, default=30.0)
    args = parser.parse_args()
    bh = reference_black_hole()
    if args.command == "inspect":
        scales = geometric_scales(10.0)
        print(f"M=10 Msun; a*=0.9; r+/M={bh.horizon_outer:.10f}; r_ISCO/M={bh.isco_prograde():.10f}")
        print(f"r_g={scales['r_g_m']/1000:.6f} km; t_g={scales['t_g_s']*1e6:.6f} microseconds")
    else:
        p = null_momentum_from_local(bh, args.r0, np.pi/2, p_r=-0.5, p_phi=3.0)
        x = np.array([0.0, args.r0, np.pi/2, 0.0])
        sol = integrate_geodesic(bh, x, p, args.affine_end, args.nsteps)
        h = np.array([hamiltonian(bh, sol.y[:,i]) for i in range(sol.y.shape[1])])
        print(f"success={sol.success}; samples={sol.t.size}; r_final={sol.y[1,-1]:.8g}")
        print(f"null Hamiltonian initial={h[0]:.6e}; max |H-H0|={np.max(np.abs(h-h[0])):.6e}")
        np.savetxt("geodesic.csv", np.c_[sol.t,sol.y.T], delimiter=",",
                   header="affine,t,r,theta,phi,p_t,p_r,p_theta,p_phi", comments="")
        print("Wrote geodesic.csv")
if __name__ == "__main__":
    main()
