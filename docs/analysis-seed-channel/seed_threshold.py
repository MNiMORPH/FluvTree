"""Slope at which a seed channel under a valley-wide sheet reaches the threshold of
motion, against the slope at which the sheet itself does.

Inputs (all from tests/test_evolving_channel.py): gravel closure, D = 0.03 m;
Q = 100 m3/s; valley width B = 500 m. Resistance: the closure's own coefficient.
Sheet: uniform flow of Q over B at slope S, depth y. Seed: bank height H_seed,
width 2 H_seed, flow depth y + H_seed; its discharge is neglected in y.
Columns: 'wide' takes the seed's hydraulic radius as its flow depth (the
closure's default); 'radius' takes area / (bed + two banks) = (y + H)/2 for a
2:1 seed. Threshold: R S / (R_sub D) = tau_star_c. Root by bisection on S.
"""
import sys
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/src')
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/tests')
import test_evolving_channel as T

c, Q, B = T.GRAVEL, T.Q, T.B
K = c._resistance_coefficient()
D = c.D
print(f"D = {D} m, Q = {Q} m3/s, B = {B} m, tau_star_c = {c.tau_star_c}, K = {K:.4g}")

def y_sheet(S):
    return (Q / (K * B * S ** 0.5)) ** 0.6

def root(f, lo=1e-5, hi=0.5):
    for _ in range(200):
        mid = (lo * hi) ** 0.5
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return mid

def shields(R, S):
    return R * S / (c.R * D)

S_sheet = root(lambda S: shields(y_sheet(S), S) - c.tau_star_c)
print(f"sheet reaches threshold at S = {S_sheet:.5f}, depth {y_sheet(S_sheet):.4f} m")
print("seed bank height [grains]  [m]   S_thr wide  ratio to sheet   S_thr radius  ratio to sheet")
for ng in (1, 2, 5, 10, 30):
    H = ng * D
    Sw = root(lambda S: shields(y_sheet(S) + H, S) - c.tau_star_c)
    Sr = root(lambda S: shields(0.5 * (y_sheet(S) + H), S) - c.tau_star_c)
    print(f"{ng:>6} {H:>12.2f} {Sw:>12.5f} {Sw / S_sheet:>10.3f} {Sr:>16.5f} {Sr / S_sheet:>10.3f}")
