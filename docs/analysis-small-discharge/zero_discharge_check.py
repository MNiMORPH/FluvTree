"""
A tributary switched off and on again, in the evolving channel (gravel, two
tributaries of 100 m3/s joining a trunk, 20 km each, steps of 20 yr): two steps
on, four with tributary 1 at f times its discharge (the trunk carrying the
sum), two on again. f = 1 (nothing changes), 1e-3, 1e-6, 1e-9 (small positive
discharges, the ordinary equations) and 0 (the limit at no discharge, written
in by the solver). Prints per step: Newton iterations of the last part, the
parts, seconds, and while off, the 2-norm condition number of the Jacobian of
``_system`` at the state reached, the smallest depth and largest velocity in
tributary 1, and the largest change of its thalweg, floodplain and width.

    PYTHONPATH=src python docs/analysis-discharge-each-step/zero_discharge_check.py <f> ...
"""

import sys
import time
import warnings

import numpy as np
from scipy.sparse.linalg import norm as spnorm

from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure

YR = 3.15e7
GRAVEL = GravelClosure(D=0.03)
K_W = 4.880e-4
S, QT, B = 0.005, 100.0, 500.0
XT = np.linspace(0.0, 19e3, 20)              # tributaries, 20 km
XM = np.linspace(20e3, 39e3, 20)             # trunk, 20 km
XM_BL = 40e3
DT = 20 * YR


def network():
    zm = S * (XM_BL - XM)
    zt = zm[0] + S * (XM[0] - XT)
    Q = [np.full(XT.size, QT), np.full(XT.size, QT), np.full(XM.size, 2 * QT)]
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                         z=[zt.copy(), zt.copy(), zm.copy()], Q=Q,
                         B=[np.full(XT.size, B)] * 2 + [np.full(XM.size, B)],
                         S0=S, x_bl=XM_BL, z_bl=0.0, water_surface_bl="normal")


def set_trib(net, f):
    """Tributary 1 at f times its discharge; the trunk carries the sum."""
    net.set_segment_field(1, "Q", np.full(XT.size, f * QT))
    net.set_segment_field(2, "Q", np.full(XM.size, (1.0 + f) * QT))


def condition(s, dt):
    """2-norm condition number of the Jacobian of ``_system`` at the state,
    and its largest and smallest singular values."""
    b = s.b.copy()
    J = s._system(s.z_t, s.z_f, s.h, s._width(s.h, s.z_f - s.z_t, b, b, dt),
                  s.z_t, s.z_f, b, dt, True)[2].toarray()
    sv = np.linalg.svd(J, compute_uv=False)
    return sv[0] / sv[-1], sv[0], sv[-1]


def run(f, on=2, off=4, again=2):
    """Prints a row per step: the step, its phase, Newton iterations of the
    last part, the parts, the seconds it took, and, while tributary 1 is at
    f, the condition of the Jacobian, the smallest depth and the largest
    velocity in tributary 1, and the largest change of its bed, floodplain
    and width since it was switched."""
    net = network()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W)
        trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
        print("f = %g (tributary 1 at %g m3/s for %d steps of 20 yr)" % (f, f * QT, off))
        print("  step phase Newton parts  sec    cond(J)    min h trib [m]  max u trib [m/s]"
              "  max|dz_t| trib  max|dz_f| trib  max|db| trib")
        for k in range(on + off + again):
            phase = "on" if k < on else ("off" if k < on + off else "again")
            if k == on:
                set_trib(net, f)
                before = (s.z_t[trib].copy(), s.z_f[trib].copy(), s.b[trib].copy())
            if k == on + off:
                set_trib(net, 1.0)
            t0 = time.time()
            s.evolve(1, DT)
            sec = time.time() - t0
            line = "  %4d %-5s %6d %5d %6.1f" % (k, phase, s.last_iterations, s.last_substeps, sec)
            if phase == "off":
                ht = s.h[trib]
                A = s.b[trib] * ht
                u = np.where(A > 0, s._Qn[trib] / np.where(A > 0, A, 1.0), 0.0)
                line += "  %9.3e  %13.6e  %13.6e  %13.6e  %13.6e  %12.6e" % (
                    condition(s, DT)[0], ht.min(), u.max(),
                    np.max(np.abs(s.z_t[trib] - before[0])),
                    np.max(np.abs(s.z_f[trib] - before[1])),
                    np.max(np.abs(s.b[trib] - before[2])))
            print(line)
    return s


if __name__ == "__main__":
    t0 = time.time()
    fs = [float(a) for a in sys.argv[1:]] or [1.0, 1e-3, 1e-6, 1e-9, 0.0]
    for f in fs:
        run(f)
    print("time %.1f s" % (time.time() - t0))
