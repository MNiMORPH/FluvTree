"""Whitewater V2 constant-rate bedrock profile through FluvTree's public front end: a SandBed process with rock.

Setup, as scripts/72 and whitewater_check.py: scripts/68's Middle Fork nodes at DX 100 m (665 nodes), its starting profile, the
saved V2 constant-rate fit (model_fit_v2_rate.npz: K ratios and t0), its outlet history zout(t), and its time step
dt = CFL dx / max(K A^m), then dt = t0 / nstep (times kx for longer steps). Everything through the front end:
  - SandBed(valley_confined=False (SRLP), rock_K, rock_m = theta, rock_discharge="A", floor_scale H, base_level, tol);
  - the rock law on the drainage area A (segment field "A"), with K in m^(1-2m)/s; no scaling of Q or K;
  - per-node K reset before every step on the process (proc.rock_K), from the rock group at each node's rock elevation z_floor
    at the step's start (scripts/68 and 72 take it from the profile, which for bare rock is the rock);
  - the outlet history through base_level, a function of the network's time; the front end takes it at the step's end.
    bl = end:   base_level(t) = zout(t), the value at the step's end;
    bl = start: base_level(t) = zout(t - dt), so the step ending at t uses the outlet at its start, scripts/68's convention.
Time is in seconds (the closure is in SI); t_yr = t_s / YR. The closure's discharge Q = 1e-7 A [m^3/s] (PROVISIONAL, mine:
  83 m^3/s at the mouth); with bare rock it reaches the result only through the alluvium rows, which stay at h = 0.
SandBed's closure: D 0.5 mm, n 0.035, tau_crit_bank 6 Pa (docs/analysis-door3/common.py's sand).

Modes:
  bare   <kx> <bl>              bare rock (z_floor = z), Q_s_0 = 0
  veneer <kx> <bl> <Q_s_0>      a veneer h0 = 0.5 m on every node that scripts/68 does not score as on rock (there the lidar
                                floor is only an upper bound on the rock, so the fit lets the channel be covered), bare on the
                                15 on-rock nodes; Q_s_0 [m^3/s] of sand at the head
Diagnostics read from the solver, not set: the BDF2 weight c of every step (wrapping proc.solver._bdf2_weights; c = 0 is a
backward-Euler step), proc.solver.last_iterations and last_substeps after every step, and RuntimeWarnings of non-convergence.
The objective is scripts/68's misfit() on the ROCK profile (z_floor), mouth first, node 0 the outlet's z_bl at the end.
Writes profile_fe_<tag>.npy (rock, mouth first) and, for veneer, surface_fe_<tag>.npy, next to this script.
Run from the door-3 worktree root:
  PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-door3/whitewater/frontend_check.py bare 1 start
"""
import importlib.util
import os
import subprocess
import sys
import time
import types
import warnings

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
MBT = os.path.expanduser('~/projects/MississippiBedrockTopography')
WT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))

os.environ['V2'] = '1'; os.environ['BC'] = 'rate'
sys.modules['fastscapelib'] = types.ModuleType('fastscapelib')      # scripts/68's setup, outlet and misfit do not call it
cwd = os.getcwd(); os.chdir(MBT)
spec = importlib.util.spec_from_file_location('m68', 'scripts/68_whitewater_profile_model.py')
m = importlib.util.module_from_spec(spec); sys.modules['m68'] = m; spec.loader.exec_module(m)
m.OUT = os.path.join(MBT, m.OUT)
os.chdir(cwd)

import fluvtree                                                       # noqa: E402
from fluvtree.processes import SandBed, build_network                 # noqa: E402
from fluvtree.processes.alluvial import UnconfinedValleyWarning       # noqa: E402

YR = 365.25 * 86400.0
H, H0, QA = 0.5, 0.5, 1e-7                     # floor_scale [m], veneer [m], closure discharge per area [m^3/s per m^2]
mode, kx, bl = sys.argv[1], float(sys.argv[2]), sys.argv[3]
# a VERIFICATION tolerance for bare rock (reproducing StreamPower); with alluvium Newton stalls near 1e-10 m, so the
# veneer runs take the front end's default (1e-6 m). 1e-10 there cost hours of halved steps (NOTES, section 5).
TOL = 1e-10 if mode == 'bare' else None
qs0 = float(sys.argv[4]) if mode == 'veneer' else 0.0
tag = f'{mode}_x{kx:g}_{bl}' + (f'_qs{qs0:g}' if mode == 'veneer' else '')

commit = subprocess.run(['git', '-C', WT, 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()
src_dirty = subprocess.run(['git', '-C', WT, 'status', '--short', 'src'], capture_output=True, text=True).stdout.strip()
print(f'fluvtree from {os.path.dirname(fluvtree.__file__)}; worktree HEAD {commit}; src changes: {src_dirty or "none"}')

f = np.load(m.OUT + 'model_fit_v2_rate.npz')
x = np.r_[f['log10_ratios'], float(f['t_fall']) / 1e6]
nd = m.setup('Middle', 100.0)
n = len(nd['s']); dx = nd['s'][1] - nd['s'][0]
lr = np.clip(x[:m.NG], -m.LR_LIM, m.LR_LIM); Kg = m.K_CAMB * np.r_[10.0 ** lr, 1.0]
z0 = nd['z0'].copy()
zout, t_run, tf = m.outlet(x, z0[0])
dt = m.CFL * dx / (Kg.max() * nd['A'].max() ** m.THETA); nstep = max(int(np.ceil(t_run / dt)), 1)   # as scripts/68
nstep = max(int(np.ceil(nstep / kx)), 1); dt = t_run / nstep                                       # kx times longer
print(f'inputs: model_fit_v2_rate.npz (ratios {np.round(10 ** lr, 4)}, t0 {x[m.NG] * 1e6:.1f} yr); nodes_Middle.csv at '
      f'DX {dx:g} m, {n} nodes; step x{kx:g}: {nstep} steps of {dt:.2f} yr; theta {m.THETA}; K_Cambrian {m.K_CAMB:g} m^(1-2m)/yr')

# one segment: scripts/68's nodes n-1 .. 1, upstream to downstream; node 0 is base level
L = nd['s'][-1]
seg_x = (L - nd['s'][::-1])[:-1].copy()
seg_A = nd['A'][::-1][:-1].copy()
z_r0 = z0[::-1][:-1].copy()
cover = ~nd['onrock'][::-1][:-1] if mode == 'veneer' else np.zeros(n - 1, bool)
z_s0 = z_r0 + np.where(cover, H0, 0.0)
net = build_network([[]], [[]], x=[seg_x], z=[z_s0.copy()], Q=[QA * seg_A], B=[np.ones(n - 1)],
                    x_bl=float(L), z_bl=float(z0[0]), Q_s_0=qs0)
seg = net.segment_ids[0]
net.set_segment_field(seg, 'A', seg_A)
net.set_segment_field(seg, 'z_floor', z_r0.copy())


def k_nodes():
    """Per-node K [m^(1-2m)/s] from the rock group at each node's rock elevation, as scripts/68 (outlet first, then dropped)."""
    zc = np.r_[z0[0], np.asarray(net.get_segment_field(seg, 'z_floor'))[::-1]]
    return Kg[m.UG[(zc[:, None] < nd['B']).sum(1)]][::-1][:-1] / YR


if bl == 'end':
    def base_level(t):
        return float(zout(t / YR))
else:
    def base_level(t):
        return float(zout(t / YR - dt))

with warnings.catch_warnings():
    warnings.simplefilter('ignore', UnconfinedValleyWarning)
    proc = SandBed(net, D=0.5e-3, n=0.035, tau_crit_bank=6.0, valley_confined=False, rock_K=k_nodes(), rock_m=m.THETA,
                   rock_discharge='A', floor_scale=H, base_level=base_level, tol=TOL)
print(f'SandBed: valley_confined False, rock_discharge "A", rock_m {m.THETA}, floor_scale {H} m, tol {TOL if TOL else "default"} m; Q = {QA:g} A '
      f'(head {QA * seg_A[0]:.3g}, mouth {QA * seg_A[-1]:.3g} m^3/s); outlet at the step\'s {bl} via base_level; '
      f'solver {type(proc.solver).__name__}')
if mode == 'veneer':
    S_head = (z_s0[0] - z_s0[1]) / dx
    cap = proc.solver.supply_from_slope(S_head)[seg]
    print(f'veneer: h0 {H0} m on {int(cover.sum())} nodes, bare on {int((~cover).sum())}; head Q_s_0 {qs0:g} m^3/s; for scale, '
          f'the head\'s capacity at its starting slope {S_head:.4g}: {cap:.4g} m^3/s')

cs = []
orig_w = proc.solver._bdf2_weights
proc.solver._bdf2_weights = lambda d: (lambda w: (cs.append(w[2]), w)[1])(orig_w(d))
iters, subs, bad, kchanged = [], [], [], 0
Kprev = None
t0 = time.time()
for i in range(nstep):
    Kn = k_nodes()
    if Kprev is not None and np.any(Kn != Kprev):
        kchanged += 1
    Kprev = Kn
    proc.rock_K = [Kn]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        proc.step(dt * YR)
    bad += [float(str(x_.message).split('equivalent to ')[1].split(' m')[0]) for x_ in w if 'did not converge' in str(x_.message)]
    iters.append(proc.solver.last_iterations)
    subs.append(proc.solver.last_substeps)
    if mode == 'veneer' and (i + 1) % max(nstep // 10, 1) == 0:      # progress, to stderr
        hh = np.asarray(net.get_segment_field(seg, 'z')) - np.asarray(net.get_segment_field(seg, 'z_floor'))
        print(f'  step {i + 1}/{nstep}: {time.time() - t0:.0f} s, warnings {len(bad)}, sum h dx {np.sum(hh) * dx:.1f} m^2, '
              f'veneer nodes with h < 0.01 m {int((hh[cover] < 0.01).sum())}', file=sys.stderr, flush=True)
wall = time.time() - t0
z_bl_end = float(net.get_node_field(net.outlet_node(), 'z_bl'))
zr = np.asarray(net.get_segment_field(seg, 'z_floor'), float)
zs = np.asarray(net.get_segment_field(seg, 'z'), float)
rock = np.r_[z_bl_end, zr[::-1]]
surf = np.r_[z_bl_end, zs[::-1]]
h = zs - zr
cs = np.array(cs)
print(f'run: {wall:.1f} s; network time at the end {net.graph.graph.get("t", 0.0) / YR:.1f} yr; outlet z_bl at the end {z_bl_end:.4f} m')
print(f'Newton non-convergence warnings: {len(bad)}' + (f', largest imbalance {max(bad):.3e} m' if bad else ''))
print(f'Newton iterations per step (last solve of the step): max {max(iters)}, mean {np.mean(iters):.2f}, total {int(np.sum(iters))}; '
      f'sub-steps per step: max {max(subs)}, total {int(np.sum(subs))}')
print(f'steps where some node\'s K changed (BDF2 restarted): {kchanged} of {nstep - 1} after the first; solves taken as BDF2 '
      f'(c != 0): {int(np.sum(cs != 0))} of {len(cs)}, as backward Euler (c = 0): {int(np.sum(cs == 0))}')
print(f'alluvium h = z - z_floor at the end: min {h.min():.3e} m, max {h.max():.3e} m')
np.save(os.path.join(HERE, f'profile_fe_{tag}.npy'), rock)
if mode == 'veneer':
    np.save(os.path.join(HERE, f'surface_fe_{tag}.npy'), surf)
    sx = nd['s'][1:][::-1]                                         # s of the segment's nodes [m from the mouth]
    print(f'veneer, sum of h dx over the nodes [m^2]: start {np.sum(z_s0 - z_r0) * dx:.1f}, end {np.sum(h) * dx:.1f}')
    print('h at the end by 5 km of s from the mouth (veneer nodes): bin: median / min / max [m], nodes with h < 0.01 m')
    for a in range(0, 67, 5):
        k = cover & (sx >= a * 1e3) & (sx < (a + 5) * 1e3)
        if k.any():
            print(f'  {a:2d}-{a + 5:2d} km: {np.median(h[k]):.3f} / {h[k].min():.3f} / {h[k].max():.3f}, {int((h[k] < 0.01).sum())} of {int(k.sum())}')
    print(f'on-rock nodes (bare at the start): h at the end max {h[~cover].max():.3e} m')
    d = rock - np.load(os.path.join(HERE, f'profile_fe_bare_x{kx:g}_{bl}.npy')) if os.path.exists(
        os.path.join(HERE, f'profile_fe_bare_x{kx:g}_{bl}.npy')) else None
    if d is not None:
        print(f'rock against profile_fe_bare_x{kx:g}_{bl}.npy: max |dz| {np.abs(d).max():.4e} m, RMS {np.sqrt((d ** 2).mean()):.4e} m, '
              f'mean {d.mean():.4e} m (+ is higher with the veneer)')
else:
    print(f'max |z - z_floor| at the end {np.abs(h).max():.3e} m')
for other in dict.fromkeys(('sp_x1', f'sp_x{kx:g}' + ('' if bl == 'start' else '_end'), 'sp_x0.015625')):
    p = os.path.join(HERE, f'profile_{other}.npy')
    if os.path.exists(p):
        d = rock - np.load(p)
        print(f'rock against profile_{other}.npy (StreamPower): max |dz| {np.abs(d).max():.4e} m at s = {nd["s"][np.abs(d).argmax()]:.0f} m, '
              f'RMS {np.sqrt((d ** 2).mean()):.4e} m')
print(f'objective (scripts/68 misfit) on the rock: {m.misfit(nd, rock[None])[0][0]:.6f} m')
