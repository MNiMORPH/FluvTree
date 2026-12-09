"""Whitewater V2 constant-rate bedrock profile: the coupled FiniteVolumeSolver in bare-rock mode against FluvTree's
StreamPower and fastscapelib (MississippiBedrockTopography scripts/68 and 72).

Setup, as scripts/72: scripts/68's Middle Fork nodes at DX 100 m (665 nodes), its drainage areas as the discharge Q, its
starting profile, the saved V2 constant-rate fit (model_fit_v2_rate.npz: three K ratios and t0), its outlet history zout(t),
and its time step dt = CFL dx / max(K A^m), then dt = t0 / nstep. Every step, as scripts/68: the outlet is set to zout(t) at
the START of the step, and K at every node is reset from the rock group at the node's elevation at the start of the step.
Time is in years and K in m^(1-2m)/yr (K_Cambrian 1e-5), as scripts/68; the solvers do not depend on the unit of time.
The objective is scripts/68's misfit(), imported from it, applied to the profile mouth first, node 0 being the outlet
elevation of the last step (as scripts/72).

Modes:
  sp [K]                  StreamPower (the n = 1 sweep), with K x the step length (K = 1: scripts/72 exactly)
  fv [K] [bl] [hist]      FiniteVolumeSolver, rock = surface (h = 0), Q_s_0 = 0, floor_scale H = 0.5 m, rock_m = theta
                          bl   = start (outlet at the step's start, as scripts/68) or end (at its end)
                          hist = solver (as the solver is: a change of z_bl drops the BDF2 history, so every step is
                                 backward Euler) or keep (the z_bl change is hidden from the restart check, so BDF2 runs)
                          qscale c: the solver is given Q = c A and K c^(-m), the same rock rate K A^m S; the alluvium
                                 rows see the closure's flux at Q, which at Q = A (c = 1, ~1e8 "m^3/s") is ~1e12 m^3/s
Writes: profile_<tag>.npy (mouth first) next to this script; prints the comparison.
The MississippiBedrockTopography repository is only read (no bytecode is written there).
Run from the door-3 worktree root:
  PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-door3/whitewater/whitewater_check.py fv 1 start solver
"""
import importlib.util
import os
import subprocess
import sys
import time
import types
import warnings

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
MBT = os.path.expanduser('~/projects/MississippiBedrockTopography')
WT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))

os.environ['V2'] = '1'; os.environ['BC'] = 'rate'
sys.modules['fastscapelib'] = types.ModuleType('fastscapelib')      # scripts/68's setup and outlet do not call it
cwd = os.getcwd(); os.chdir(MBT)
spec = importlib.util.spec_from_file_location('m68', 'scripts/68_whitewater_profile_model.py')
m = importlib.util.module_from_spec(spec); sys.modules['m68'] = m; spec.loader.exec_module(m)
m.OUT = os.path.join(MBT, m.OUT)
os.chdir(cwd)

import fluvtree                                                       # noqa: E402
from fluvtree.processes import build_network                         # noqa: E402
from fluvtree.processes.stream_power import StreamPower              # noqa: E402
from fluvtree.solvers import FiniteVolumeSolver                      # noqa: E402
from fluvtree.closures.sand import SandClosure                       # noqa: E402

mode = sys.argv[1]
kx = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
bl = sys.argv[3] if len(sys.argv) > 3 else 'start'
hist = sys.argv[4] if len(sys.argv) > 4 else 'solver'
qs = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
tag = f'sp_x{kx:g}' + ('' if bl == 'start' else '_end') if mode == 'sp' else f'fv_x{kx:g}_{bl}_{hist}_q{qs:g}'

commit = subprocess.run(['git', '-C', WT, 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()
src_dirty = subprocess.run(['git', '-C', WT, 'status', '--short', 'src'], capture_output=True, text=True).stdout.strip()
print(f'fluvtree from {os.path.dirname(fluvtree.__file__)}; worktree HEAD {commit}; src changes: {src_dirty or "none"}')

f = np.load(m.OUT + 'model_fit_v2_rate.npz')
x = np.r_[f['log10_ratios'], float(f['t_fall']) / 1e6]
nd = m.setup('Middle', 100.0)
n = len(nd['s']); dx = nd['s'][1] - nd['s'][0]
lr = np.clip(x[:m.NG], -m.LR_LIM, m.LR_LIM); Kg = m.K_CAMB * np.r_[10.0 ** lr, 1.0]
z = nd['z0'].copy()
zout, t_run, tf = m.outlet(x, z[0])
dt = m.CFL * dx / (Kg.max() * nd['A'].max() ** m.THETA); nstep = max(int(np.ceil(t_run / dt)), 1)   # as scripts/68
nstep = max(int(np.ceil(nstep / kx)), 1); dt = t_run / nstep                                       # kx times longer
print(f'inputs: model_fit_v2_rate.npz (ratios {np.round(10 ** lr, 4)}, t0 {x[m.NG] * 1e6:.1f} yr); nodes_Middle.csv at '
      f'DX {dx:g} m, {n} nodes; step x{kx:g}: {nstep} steps of {dt:.2f} yr; theta {m.THETA}; K_Cambrian {m.K_CAMB:g}')

L = nd['s'][-1]
kw = dict(x=[(L - nd['s'][::-1])[:-1].copy()], z=[z[::-1][:-1].copy()], Q=[nd['A'][::-1][:-1].copy()],
          B=[np.ones(n - 1)], x_bl=float(L), z_bl=float(z[0]))
seg_of = lambda net: net.segment_ids[0]                                                  # noqa: E731
if mode == 'sp':
    net = build_network([[]], [[]], S0=1e-3, **kw)
    proc = StreamPower(net, K=m.K_CAMB, m=m.THETA)
else:
    H = 0.5
    kw['Q'] = [qs * q for q in kw['Q']]
    net = build_network([[]], [[]], Q_s_0=0.0, **kw)
    net.set_segment_field(seg_of(net), 'z_floor', z[::-1][:-1].copy())
    proc = FiniteVolumeSolver(net, SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0), floor_scale=H,
                              rock_K=m.K_CAMB * qs ** -m.THETA, rock_m=m.THETA)
    print(f'FiniteVolumeSolver: bare rock (z_floor = z), Q_s_0 = 0, floor_scale {H} m, rock_m {m.THETA}, outlet {bl} '
          f'of step, BDF2 history {hist}, tol 1e-10 m, step_control False; Q = {qs:g} A, K x {qs ** -m.THETA:.6g}')
    cs = []                                  # the BDF2 weight c of every step taken: 0 is a backward Euler step
    orig_w = proc._bdf2_weights
    proc._bdf2_weights = lambda d: (lambda w: (cs.append(w[2]), w)[1])(orig_w(d))
    if hist == 'keep':                       # hide the outlet's change from the restart check (z_bl is element 2)
        orig = proc._restart_where_changed

        def patched(Z, forcing=None):
            if proc._read_at_step is not None:
                r = list(proc._read_at_step); r[2] = proc.z_bl; proc._read_at_step = tuple(r)
            orig(Z, forcing)
        proc._restart_where_changed = patched
seg = seg_of(net)
outnode = net.edge_of(seg)[1]
iters, bad = [], []
t0 = time.time()
for i in range(nstep):
    t = i * dt
    zc = np.r_[zout(t), net.get_segment_field(seg, 'z')[::-1]]                    # scripts/68's order, outlet first
    Kn = Kg[m.UG[(zc[:, None] < nd['B']).sum(1)]]
    net.set_node_field(outnode, 'z_bl', float(zout(t) if bl == 'start' else zout(t + dt)))
    if mode == 'sp':
        proc.K = [Kn[::-1][:-1]]
        proc.step(dt)
    else:
        proc.rock_K = [qs ** -m.THETA * Kn[::-1][:-1]]
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            proc.evolve(nt=1, dt=dt, tol=1e-10, step_control=False)
        bad += [float(str(x.message).split('equivalent to ')[1].split(' m')[0]) for x in w if 'did not converge' in str(x.message)]
        iters.append(proc.last_iterations)
zf = np.r_[float(zout((nstep - 1) * dt)), net.get_segment_field(seg, 'z')[::-1]]
print(f'run: {time.time() - t0:.1f} s')
if mode == 'fv':
    zr = np.asarray(net.get_segment_field(seg, 'z_floor'))
    print(f'Newton non-convergence warnings: {len(bad)}' + (f', largest imbalance {max(bad):.3e} m' if bad else ''))
    print(f'Newton iterations per step: max {max(iters)}, mean {np.mean(iters):.2f}; steps taken as BDF2 (c != 0): '
          f'{int(np.sum(np.array(cs) != 0))} of {len(cs)}; max |z - z_r| at the end {np.abs(zf[1:] - zr[::-1]).max():.3e} m')
np.save(os.path.join(HERE, f'profile_{tag}.npy'), zf)

ref = pd.read_csv(m.OUT + 'model_Middle_v2_rate.csv').z_bedrock_model.values
d = zf - ref
print(f'against model_Middle_v2_rate.csv (fastscapelib, 2 decimals): max |dz| {np.abs(d).max():.4f} m, RMS {np.sqrt((d ** 2).mean()):.4f} m')
for other in dict.fromkeys(('sp_x1', f'sp_x{kx:g}', 'sp_x0.015625')):
    p = os.path.join(HERE, f'profile_{other}.npy')
    if os.path.exists(p) and other != tag:
        d = zf - np.load(p)
        print(f'against profile_{other}.npy (StreamPower): max |dz| {np.abs(d).max():.4e} m, RMS {np.sqrt((d ** 2).mean()):.4e} m')
p72 = m.OUT + 'fluvtree_check_v2_rate.npy'
d = zf - np.load(p72)
print(f'against scripts/72 fluvtree_check_v2_rate.npy: max |dz| {np.abs(d).max():.4e} m')
print(f'objective (scripts/68 misfit): {m.misfit(nd, zf[None])[0][0]:.6f} m; on the csv profile {m.misfit(nd, ref[None])[0][0]:.6f} m')
