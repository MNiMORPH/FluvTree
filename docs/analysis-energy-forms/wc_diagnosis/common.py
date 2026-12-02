"""Shared set-up for the Wilcock-Crowe law-face diagnosis: the gravel fill case
(as docs/analysis-energy-forms/fill_gravel.py and lawface_first_step.py), and
save / restore of the state before a Newton solve."""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/src')
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure
warnings.simplefilter("ignore")


def make(law="wilcock_crowe", rule="law", kappa=0.0, form="step"):
    r = RIVERS["gravel"]
    c = GravelClosure(D=0.03, transport_law=law)
    s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
    s._energy_form, s._face_rule, s._face_kappa = form, rule, kappa
    sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
    s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
    return s


def snapshot(s, dt):
    return dict(z_t=s.z_t.copy(), z_f=s.z_f.copy(), h=s.h.copy(), b=s.b.copy(),
                closed=s._closed_fixed.copy(), dt=dt)


def restore(s, st):
    s.z_t, s.z_f, s.h, s.b = (np.array(st[k], float) for k in ("z_t", "z_f", "h", "b"))
    s._closed = np.array(st["closed"], bool)
    s._closed_fixed = s._closed.copy()
    return float(st["dt"])
