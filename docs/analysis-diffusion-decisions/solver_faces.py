"""Item 1: the two solvers' face fluxes on one bed. A confluence network whose valley
narrows downstream, so that faces are self-formed upstream and wall-bound below;
DiffusionSolver(width_mode="capped") and FiniteVolumeSolver(valley_confined=True) built
on copies of it; the flux on every face (heads excluded, adverse faces excluded) from
each solver's own code. Usage: python solver_faces.py <src dir>"""
import sys, copy, warnings
sys.path.insert(0, sys.argv[1]); warnings.simplefilter("ignore")
import numpy as np
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from fluvtree.closures.sand import SandClosure
from fluvtree.closures.gravel import GravelClosure

def conf(S, Q, B):
    xa = np.linspace(0, 20e3, 21); xb = np.linspace(0, 15e3, 16); xm = np.linspace(21e3, 60e3, 40)
    z = lambda x: S * (61e3 - x) + 0.3 * np.sin(x / 3e3)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[xa, xb, xm],
        z=[z(xa), z(xb) + 3, z(xm)], Q=[np.full(21, Q), np.full(16, Q/2), np.full(40, 1.5*Q)],
        B=[np.full(21, B), np.full(16, 0.5*B), np.geomspace(B, 0.01*B, 40)], S0=[S, 1.3*S],
        x_bl=61e3, z_bl=0.0)
for name, C, S, Q, B in (
        ("sand", SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0), 2e-4, 3000., 3000.),
        ("sand R_h", SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True), 2e-4, 3000., 3000.),
        ("gravel", GravelClosure(D=0.03), 2e-3, 300., 300.),
        ("gravel R_h", GravelClosure(D=0.03, hydraulic_radius=True), 2e-3, 300., 300.)):
    rn = conf(S, Q, B)
    dv = DiffusionSolver(copy.deepcopy(rn), C, width_mode="capped")
    fv = FiniteVolumeSolver(copy.deepcopy(rn), C)
    assert np.array_equal(dv._fu, fv._fu) and np.array_equal(dv._fd, fv._fd)
    z = np.concatenate(dv._pull_z())
    Sd, Bd = dv._face_slope_width(z)
    Sf, Bf = fv._slopes(z)
    live = (dv._fu >= 0) & (Sd > 0)
    Fd = dv._face_flux_law(dv._fQ[live], Sd[live], Bd[live])
    Ff = fv._fluxes(z)[live]
    wb = fv.face_state(z)["wall_bound"]
    rel = np.abs(Fd - Ff) / np.abs(Ff)
    print("%-10s faces %d (wall-bound %d of %d live): slopes equal %s, valley widths equal %s, "
          "max rel flux diff %.3e, faces differing by > 1e-12: %d"
          % (name, len(dv._fu), int(wb.sum()), int(live.sum()), np.array_equal(Sd[~np.isnan(Sd)], Sf[~np.isnan(Sf)]),
             np.array_equal(Bd, Bf), rel.max(), int((rel > 1e-12).sum())))
    if (rel > 1e-12).any():
        k = np.argmax(rel)
        b_thr = C.channel_width(dv._fQ[live][k], Sd[live][k])
        print("    worst face: Q %.4g S %.4g B %.4g b_thr %.4g: diffusion %.4e, finite volume %.4e"
              % (dv._fQ[live][k], Sd[live][k], Bd[live][k], b_thr, Fd[k], Ff[k]))
    hd = [dv._supply_at_head_slope(si, s0) for si, s0 in ((0, S), (1, 1.3 * S))]
    hf = [fv._supply_at_head_slope(si, s0) for si, s0 in ((0, S), (1, 1.3 * S))]
    print("    head supplies at S0: diffusion %s, finite volume %s" % (hd, hf))
