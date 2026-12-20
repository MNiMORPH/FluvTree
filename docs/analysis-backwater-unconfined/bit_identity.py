"""Hashes of the beds (and depths) that existing paths produce, for a check that a
change leaves them bit-identical. Run before and after; the two outputs must be
the same line for line.

    PYTHONPATH=src python docs/analysis-backwater-unconfined/bit_identity.py
"""

import hashlib
import warnings

import numpy as np

from fluvtree.processes import SandBed, GravelBed, build_network

warnings.simplefilter("ignore")
YR = 3.15e7


def digest(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, float)).tobytes())
    return h.hexdigest()[:16]


def reach(Q, S, B, n=60, dx=2e3, rock=False):
    x = dx * np.arange(n)
    x_bl = x[-1] + dx
    rn = build_network([[]], [[]], [x], [S * (x_bl - x)], [Q * np.ones(n)],
                       [B * np.ones(n)], S0=S, x_bl=x_bl, z_bl=0.0)
    if rock:
        rn.set_segment_field(0, "z_floor", S * (x_bl - x) - 2.0)
    return rn


SAND = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
cases = {
    "sand confined backwater, level": lambda: SandBed(
        reach(12000.0, 1.5e-4, 1500.0), backwater=True, water_level=40.0, **SAND),
    "sand self-formed (wide valley) backwater, level": lambda: SandBed(
        reach(12000.0, 1.5e-4, 1e6), backwater=True, water_level=40.0, **SAND),
    "gravel confined backwater, normal": lambda: GravelBed(
        reach(100.0, 0.005, 60.0, dx=500.0), D=0.02, backwater=True,
        water_level="normal"),
    "sand rock backwater": lambda: SandBed(
        reach(12000.0, 1.5e-4, 1500.0, rock=True), backwater=True, water_level=40.0,
        rock_K=1e-12, floor_scale=1.0, **SAND),
    "sand unconfined normal flow (DiffusionSolver)": lambda: SandBed(
        reach(12000.0, 1.5e-4, 1500.0), valley_confined=False, **SAND),
    "gravel unconfined rock normal flow (FV)": lambda: GravelBed(
        reach(100.0, 0.005, 60.0, dx=500.0, rock=True), D=0.02,
        valley_confined=False, rock_K=1e-9, floor_scale=0.5),
}

for name, build in cases.items():
    p = build()
    p.step(10 * YR, nt=5)
    rn = p.network
    fields = [rn.get_segment_field(0, "z")]
    for f in ("h", "z_floor"):
        try:
            fields.append(rn.get_segment_field(0, f))
        except KeyError:
            pass
    print("%-50s %s" % (name, digest(*fields)))
