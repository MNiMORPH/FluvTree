"""
The evolving channel's solve at small discharge, with Newton's unknown for the
depth taken three ways (monkeypatch of ``_newton`` and ``_flow_only`` here; the
solver's own files are not edited by this script):

  h     the depth itself (the solver before this work; with ``--solver`` the
        solver's own ``_newton`` and ``_flow_only``, as they stand)
  eta   eta = h / h_ref, h_ref = h_0 (Q / Q_0)^(3/5), Q_0 the largest discharge
        of the network, h_0 = 1 m; scale 1 where Q = 0. Update h += h_ref d_eta.
        (The first proposal; the solver now takes h_ref as a normal depth.)
  log   lambda = ln h at the nodes with discharge: the step d_lambda solves
        J diag(h) d_lambda = -r and the update is h <- h exp(damp d_lambda)
        (positive by construction); scale 1 and additive where Q = 0.

Network (from docs/analysis-discharge-each-step/zero_discharge_check.py):
gravel D = 0.03 m, k_w = 4.880e-4, Xi = 0.1, two tributaries of 100 m3/s, 20 km
each (20 nodes), joining a trunk of 20 km (20 nodes), slope 0.005, valley 500 m,
steps of 20 yr. Two steps on, then four with tributary 1 at f times its
discharge (the trunk carrying the sum).

Per step: Newton iterations of the last part, the parts, Newton iterations
summed over all parts and solves (failed ones included), seconds; while off,
at the state reached: the 2-norm condition number of the Jacobian of
``_system`` in h (cond_h), with its depth columns times h_ref (cond_eta), times
h (cond_log), with columns times h_ref and energy rows divided by h_ref
(cond_eta_rows), with columns times h_ref and every row divided by its largest
entry (cond_eta_eq); the smallest depth in tributary 1; and the largest
difference between the Newton step in h and the step in eta times h_ref, over
the largest step (step_diff: what the scaling does to the step itself); and
cond_solved, the condition number of the matrix the run's own Newton factors:
cond_h in mode h, cond_eta in mode eta, cond_log in mode log; in mode solver,
the depth columns times the solver's ``_depth_scale()`` (h_ref rounded to a
power of two). In mode solver also, over the nodes with discharge at the state
reached: the range of eta = h / h_ref (h_ref as the solver rounds it) and of
h / h_n, h_n the same normal depth not rounded (eta_range, hn_range), overall
and in tributary 1.

    PYTHONPATH=src python docs/analysis-scaled-depth/scaled_depth_check.py MODE f ...
    MODE: h | eta | log | solver
"""

import sys
import time
import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure

YR = 3.15e7
GRAVEL = GravelClosure(D=0.03)
K_W = 4.880e-4
S, QT, B = 0.005, 100.0, 500.0
XT = np.linspace(0.0, 19e3, 20)
XM = np.linspace(20e3, 39e3, 20)
XM_BL = 40e3
DT = 20 * YR
H0 = 1.0                                      # h_0 [m]

ORIGINAL = (EvolvingChannelSolver._newton, EvolvingChannelSolver._flow_only)
COUNT = {"iter": 0}


def network():
    zm = S * (XM_BL - XM)
    zt = zm[0] + S * (XM[0] - XT)
    Q = [np.full(XT.size, QT), np.full(XT.size, QT), np.full(XM.size, 2 * QT)]
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                         z=[zt.copy(), zt.copy(), zm.copy()], Q=Q,
                         B=[np.full(XT.size, B)] * 2 + [np.full(XM.size, B)],
                         S0=S, x_bl=XM_BL, z_bl=0.0, water_surface_bl="normal")


def set_trib(net, f):
    net.set_segment_field(1, "Q", np.full(XT.size, f * QT))
    net.set_segment_field(2, "Q", np.full(XM.size, (1.0 + f) * QT))


def h_ref(s):
    Q = s._Qn
    return np.where(Q > 0, H0 * (Q / Q.max()) ** 0.6, 1.0)


def scale_of(s, h, mode):
    if mode == "eta":
        return h_ref(s)
    if mode == "log":
        return np.where(s._Qn > 0, h, 1.0)
    return np.ones(s._n)


def apply(s, h, sc, dstep, damp, mode):
    if mode == "log":
        wet = s._Qn > 0
        return np.where(wet, h * np.exp(np.where(wet, damp * dstep, 0.0)), h + damp * dstep)
    return h + damp * sc * dstep


def make_newton(mode):
    def _newton(self, dt, tol, max_iter):
        n = self._n
        zt, zf, h = self.z_t.copy(), self.z_f.copy(), self.h.copy()
        old = (self.z_t, self.z_f, self.b)
        res, b, J = self._reduced(zt, zf, h, self.b.copy(), old, dt, True)
        self.last_iterations = 0
        if res is None:
            return zt, zf, h, self.b.copy(), False, np.inf
        norm = np.max(np.abs(res))
        self._F_accepted = self._last_F.copy()
        self._last_net_ok = self._last_net.copy()
        for k in range(int(max_iter)):
            if norm < tol:
                break
            COUNT["iter"] += 1
            sc = scale_of(self, h, mode)
            col = np.concatenate([np.ones(2 * n), sc])
            step = spsolve((J @ sparse.diags(col)).tocsc(), -res)
            if not np.all(np.isfinite(step)):
                break
            damp, improved = 1.0, False
            for _ in range(30):
                zt2, zf2 = zt + damp * step[:n], zf + damp * step[n:2 * n]
                h2 = apply(self, h, sc, step[2 * n:], damp, mode)
                if np.all(np.where(self._Qn == 0, h2 >= 0, h2 > 0)) and (
                        self._closed_fixed is None or np.all(
                        (zf2 - zt2)[~self._closed_fixed] > 0)):
                    res2, b2, _ = self._reduced(zt2, zf2, h2, b, old, dt, False)
                    if res2 is not None and np.all(np.isfinite(res2)) \
                            and np.max(np.abs(res2)) < norm:
                        improved = True
                        break
                damp *= 0.5
            if not improved:
                break
            zt, zf, h = zt2, zf2, h2
            res, b, J = self._reduced(zt, zf, h, b2, old, dt, True)
            if res is None:
                return zt, zf, h, b2, False, np.inf
            norm = np.max(np.abs(res))
            self._F_accepted = self._last_F.copy()
            self._last_net_ok = self._last_net.copy()
            self.last_iterations = k + 1
        return zt, zf, h, b, norm < tol, norm
    return _newton


def make_flow_only(mode):
    def _flow_only(self, tol=1e-9, max_iter=40):
        zt, zf, b = self.z_t, self.z_f, self.b
        h = self.h.copy()
        G, J = self._energy_rows(zt, zf, h, b, True)
        norm = np.max(np.abs(G))
        for _ in range(int(max_iter)):
            if norm < tol:
                return h, True
            sc = scale_of(self, h, mode)
            step = spsolve((J @ sparse.diags(sc)).tocsc(), -G)
            if not np.all(np.isfinite(step)):
                break
            damp, better = 1.0, False
            for _ in range(30):
                h2 = apply(self, h, sc, step, damp, mode)
                if np.all(np.where(self._Qn == 0, h2 >= 0, h2 > 0)):
                    G2 = self._energy_rows(zt, zf, h2, b)[0]
                    if np.all(np.isfinite(G2)) and np.max(np.abs(G2)) < norm:
                        better = True
                        break
                damp *= 0.5
            if not better:
                break
            h = h2
            G, J = self._energy_rows(zt, zf, h, b, True)
            norm = np.max(np.abs(G))
        return h, norm < tol
    return _flow_only


def install(mode):
    if mode == "solver":
        EvolvingChannelSolver._newton, EvolvingChannelSolver._flow_only = ORIGINAL
        return
    EvolvingChannelSolver._newton = make_newton(mode)
    EvolvingChannelSolver._flow_only = make_flow_only(mode)


def cond(A):
    sv = np.linalg.svd(A, compute_uv=False)
    return sv[0] / sv[-1]


def conditions(s, dt, mode):
    """Condition numbers of the Jacobian of ``_system`` at the state, in the
    variables named in the module's docstring, and step_diff."""
    n = s._n
    b = s.b.copy()
    res, _, J = s._system(s.z_t, s.z_f, s.h, s._width(s.h, s.z_f - s.z_t, b, b, dt),
                          s.z_t, s.z_f, b, dt, True)
    J = J.toarray()
    r = h_ref(s)
    c_eta = np.concatenate([np.ones(2 * n), r])
    c_log = np.concatenate([np.ones(2 * n), np.where(s._Qn > 0, s.h, 1.0)])
    Je = J * c_eta
    rows = np.concatenate([np.ones(2 * n), 1.0 / r])
    Jeq = Je / np.max(np.abs(Je), axis=1)[:, None]
    step_h = np.linalg.solve(J, -res)
    step_e = np.linalg.solve(Je, -res) * c_eta
    diff = np.max(np.abs(step_h - step_e)) / max(np.max(np.abs(step_h)), 1e-300)
    if mode == "solver":
        solved = cond(J * np.concatenate([np.ones(2 * n), s._depth_scale()]))
    else:
        solved = {"h": cond(J), "eta": cond(Je), "log": cond(J * c_log)}[mode]
    return cond(J), cond(Je), cond(J * c_log), cond(rows[:, None] * Je), cond(Jeq), diff, solved


def eta_ranges(s):
    """Range of h / h_ref (the solver's) and of h / h_n (not rounded) over the
    nodes with discharge, all and in tributary 1."""
    zf = s.z_f
    z_d = np.where(s._down < 0, s.z_bl, zf[np.maximum(s._down, 0)])
    S_ref = np.maximum((zf - z_d) / s._Ldown, 1e-9)
    h_n = (s._Qn / (s._K * s.b * np.sqrt(S_ref))) ** 0.6
    wet = s._Qn > 0
    trib = np.zeros(s._n, bool)
    trib[s._starts[1]:s._starts[1] + s._lengths[1]] = True
    out = []
    for m in (wet, wet & trib):
        e, r = s.h[m] / s._depth_scale()[m], s.h[m] / h_n[m]
        out.append("eta %.2f-%.2f h/h_n %.2f-%.2f" % (e.min(), e.max(), r.min(), r.max()))
    return "all: %s; trib 1: %s" % tuple(out)


def run(mode, f, on=2, off=4):
    install(mode)
    net = network()
    print("mode %s, f = %g (tributary 1 at %g m3/s for %d steps of 20 yr%s)"
          % (mode, f, f * QT, off, "; h_0 = %g m" % H0 if mode == "eta" else ""))
    print("  step phase Newton parts iters   sec    cond_h     cond_eta   cond_log"
          "   cond_eta_rows cond_eta_eq  min h trib [m]  step_diff  cond_solved")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W)
        trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
        total = 0.0
        for k in range(on + off):
            phase = "on" if k < on else "off"
            if k == on:
                set_trib(net, f)
            COUNT["iter"] = 0
            t0 = time.time()
            try:
                s.evolve(1, DT)
            except RuntimeError as e:
                print("  %4d %-5s FAILED: %s" % (k, phase, str(e)[:120]))
                break
            sec = time.time() - t0
            total += sec
            line = "  %4d %-5s %6d %5d %5d %6.2f" % (k, phase, s.last_iterations,
                                                    s.last_substeps, COUNT["iter"], sec)
            if phase == "off":
                c = conditions(s, DT, mode)
                line += "  %9.3e  %9.3e  %9.3e  %9.3e     %9.3e  %13.6e  %9.2e  %9.3e" % (
                    c[0], c[1], c[2], c[3], c[4], s.h[trib].min(), c[5], c[6])
                if mode == "solver":
                    line += "\n         " + eta_ranges(s)
            print(line)
    print("  total seconds %.2f; final thalweg of tributary 1, first and last node: %.9f %.9f"
          % (total, s.z_t[trib][0], s.z_t[trib][-1]))
    return s


if __name__ == "__main__":
    mode = sys.argv[1]
    fs = [float(a) for a in sys.argv[2:]] or [1.0, 1e-3, 1e-6, 1e-9]
    if mode != "solver":
        print("(iters column: counted by this script's Newton; 0 in mode solver)")
    for f in fs:
        run(mode, f)
