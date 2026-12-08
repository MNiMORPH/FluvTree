"""
The energy row of a node with no discharge in the scaled form, taken along
normal flow: does it have a root?

With h = h_ref eta and h_ref -> 0 at a fixed eta (depth as Q^(3/5), the path
of normal flow), the specific energy of a node with no discharge is 0, its
friction slope S_ref a^2 eta^(-10/3) (a reference slope S_ref, here the
floodplain's slope over the reach below, as ``_depth_scale``), and the standard
step from node i to the node below, d, reads

    G_i(eta_i) = z_t,i - (z_t,d + E_d) - L [psi S_ref,i eta_i^(-10/3) + (1 - psi) S_d] .

It has a root eta_i = (psi L S_ref,i / D_i)^(3/10) where

    D_i = z_t,i - (z_t,d + E_d) - (1 - psi) L S_d > 0 ,

and none where D_i <= 0: a pool, where the energy level below stands above
the node's bed (with psi = 1/2, above it less half the reach's friction).

Minimal example 1 (three nodes, no network): node d at depth 0.5 m with
friction slope 1e-3 (E_d = 0.5 m, the velocity head left out), L = 1,000 m,
S_ref 1e-3; the bed of node i above d's by 1.5 m (falls), by 0.3 m (below d's
energy level: pool), by -0.2 m (rises: pool).

Example 2: the network of small_discharge_check.py after two steps on and one
step with tributary 1 at Q = 0 (plain form), D_i and the root at every node of
tributary 1 with junction "energy", for psi = 1/2 (no fitted weight) and
psi = 1 (the fitted weight's limit at a reach whose upper node is dry);
and the depth that a small discharge gives there (one step at f = 1e-6 from
the same state): a pool is ponded water, eta = h / h_ref of the order of
the pond's depth over h_ref.

Columns (example 2)
  node      index in tributary 1 (19: its last node, above the junction)
  dz_t      z_t,i - z_t,d [m]
  E_d       specific energy of the node below [m] (the trunk's first node for 19)
  D(1/2), eta(1/2), D(1), eta(1)   as above; "pool" where D <= 0
  h(1e-6)   depth after one step at f = 1e-6 [m]; h_n the normal depth there
            at the floodplain's slope (Newton's h_ref unrounded) [m]

    PYTHONPATH=src python docs/analysis-scaled-depth/pool_example.py
"""
import warnings

import numpy as np

import small_discharge_check as Z

warnings.simplefilter("ignore")


def root(D, psi, L, S_ref):
    return np.where(D > 0, (psi * L * S_ref / np.where(D > 0, D, 1.0)) ** 0.3, np.nan)


print(__doc__)
print("Example 1: L 1000 m, S_ref 1e-3, node below at E_d = 0.5 m, S_d 1e-3")
print("  bed of i above d [m]   psi   D [m]      eta root")
for dz in (1.5, 0.3, -0.2):
    for psi in (0.5, 1.0):
        D = dz - 0.5 - (1.0 - psi) * 1000.0 * 1e-3
        r = root(np.array(D), psi, 1000.0, 1e-3)
        print("  %8.1f               %.1f   %+.3f     %s" % (dz, psi, D,
                                                            "pool (no root)" if D <= 0 else "%.4f" % r))

net = Z.network()
s = Z.EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W)
s.evolve(2, Z.DT)
Z.set_trib(net, 0.0)
s.evolve(1, Z.DT)
state = (s.z_t.copy(), s.z_f.copy(), s.b.copy(), s.h.copy())
H = s.z_f - s.z_t
sec = s._section(s.h, H, s.b)
trib = np.arange(s._starts[1], s._starts[1] + s._lengths[1])
d = s._down[trib]
L = s._Ldown[trib]
zf = s.z_f
z_d = np.where(s._down < 0, s.z_bl, zf[np.maximum(s._down, 0)])
S_ref = np.maximum((zf - z_d) / s._Ldown, 1e-9)[trib]
E_d = sec["E"][d]
S_d = sec["S"][d]
dz = s.z_t[trib] - s.z_t[d]
Z.set_trib(net, 1e-6)
s.evolve(1, Z.DT)
h6 = s.h[trib]
h_n = (1e-6 * Z.QT / (s._K * s.b[trib] * np.sqrt(S_ref))) ** 0.6
print("\nExample 2: tributary 1 at Q = 0 after one step off (junction energy)")
print("  node    dz_t [m]   E_d [m]    D(1/2) [m]  eta(1/2)    D(1) [m]   eta(1)     h(1e-6) [m]  h_n [m]")
for k in range(trib.size):
    row = []
    for psi in (0.5, 1.0):
        Dk = dz[k] - E_d[k] - (1.0 - psi) * L[k] * S_d[k]
        r = root(np.array(Dk), psi, L[k], S_ref[k])
        row += [Dk, "pool" if Dk <= 0 else "%.4f" % r]
    print("  %4d  %9.4f  %9.4f  %+10.4f  %-9s  %+10.4f  %-9s  %11.4e  %9.3e"
          % (k, dz[k], E_d[k], row[0], row[1], row[2], row[3], h6[k], h_n[k]))
