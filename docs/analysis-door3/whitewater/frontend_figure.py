"""Figure: the Whitewater Middle Fork bedrock long profile at present. The 1/64-step StreamPower reference, the bare-rock run
through the front end (SandBed with rock, the fit's step, outlet at the step's start), and the veneer run (its rock), with the
data the objective uses (scripts/68 misfit): the on-rock nodes (rock at the lidar floor), the wells' rock tops and the lidar
floor (both upper bounds on the rock). Lower panel: each run's rock less the reference.

Run from the door-3 worktree root (the veneer run's tag as argument):
  /home/awickert/anaconda3/bin/python docs/analysis-door3/whitewater/frontend_figure.py veneer_x1_start_qs<Q_s_0>
Writes frontend_profile.pdf and .png next to this script.
"""
import importlib.util
import os
import sys
import types

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                                       # noqa: E402

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
MBT = os.path.expanduser('~/projects/MississippiBedrockTopography')
os.environ['V2'] = '1'; os.environ['BC'] = 'rate'
sys.modules['fastscapelib'] = types.ModuleType('fastscapelib')
cwd = os.getcwd(); os.chdir(MBT)
spec = importlib.util.spec_from_file_location('m68', 'scripts/68_whitewater_profile_model.py')
m = importlib.util.module_from_spec(spec); sys.modules['m68'] = m; spec.loader.exec_module(m)
m.OUT = os.path.join(MBT, m.OUT)
os.chdir(cwd)
sys.path.insert(0, os.path.expanduser('~/.claude/skills/wickert-figures/scripts'))
from figstyle import use_style, along, BLACK, GRAY                    # noqa: E402
try:
    from figcheck import check_figure                                 # noqa: E402
except ImportError:
    check_figure = None

vtag = sys.argv[1]
nd = m.setup('Middle', 100.0)
s = nd['s'] / 1e3
ref = np.load(os.path.join(HERE, 'profile_sp_x0.015625.npy'))
bare = np.load(os.path.join(HERE, 'profile_fe_bare_x1_start.npy'))
ven = np.load(os.path.join(HERE, f'profile_fe_{vtag}.npy'))
for name, z in (('reference', ref), ('bare rock', bare), ('veneer', ven)):
    print(f'{name}: objective {m.misfit(nd, z[None])[0][0]:.6f} m')

use_style(fontsize=8)
fig, (ax, bx) = plt.subplots(2, 1, figsize=(6.5, 5.2), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1]),
                             constrained_layout=True)
ax.plot(s, nd['floor'], color=GRAY, lw=1.0)
ax.plot(s, ref, color=GRAY, lw=4.0)
ax.plot(s, bare, color=BLACK, lw=1.6)
ax.plot(s, ven, color=BLACK, lw=1.6, ls=(0, (4, 2)))
ax.plot(s[nd['w_i']], nd['w_z'], 'v', ms=4, color=GRAY, mec=BLACK, mew=0.5, ls='none')
ax.plot(s[nd['onrock']], nd['floor'][nd['onrock']], 'o', ms=4.5, color=BLACK, ls='none')
ys = np.r_[nd['floor'], ref, bare, ven, nd['w_z']]
ax.set_xlim(0, s[-1] + 0.5)
ax.set_ylim(np.floor(ys.min() / 10) * 10 - 40, np.ceil(ys.max() / 10) * 10 + 10)
ax.set_ylabel('Elevation [m]', fontweight='bold')

along(ax, s, nd['floor'], 12.5, 'Lidar valley floor', side=-1, gap=8, span=6, color=GRAY)
along(ax, s, ref, 14.5, 'Bedrock: reference (gray), runs (black)', side=-1, gap=13, span=10)
ax.annotate('Wells: rock top\nor hole bottom', (47.0, 342.0), fontsize=8, fontweight='bold', ha='right', va='center',
            color=GRAY)
k = np.where(nd['onrock'])[0]
ax.annotate('Channel on rock', (s[k[0]], nd['floor'][k[0]]), (-4, 16), textcoords='offset points', fontsize=8,
            fontweight='bold', ha='right', va='bottom')

bx.axhline(0, color=GRAY, lw=4.0)
bx.plot(s, bare - ref, color=BLACK, lw=1.6)
bx.plot(s, ven - ref, color=BLACK, lw=1.6, ls=(0, (4, 2)))
d = np.r_[bare - ref, ven - ref]
pad = 0.1 * np.ptp(d)
bx.set_ylim(d.min() - 3 * pad, d.max() + pad)
bx.set_xlim(ax.get_xlim())
along(bx, s, bare - ref, 25.0, 'Bare rock, SandBed', side=+1, gap=8, span=10)
along(bx, s, ven - ref, 53.0, 'Rock under 0.5 m veneer,\nno supply (dashed)', side=+1 if np.median(ven - bare) >= 0 else -1, gap=16,
      span=10)
along(bx, s, 0 * s, 12.0, 'Reference', side=-1, gap=10, span=10, color=GRAY)
bx.set_xlabel('Distance upstream from the mouth [km]', fontweight='bold')
bx.set_ylabel('Rock less\nreference [m]', fontweight='bold')

fig.savefig(os.path.join(HERE, 'frontend_profile.png'), dpi=200)
fig.savefig(os.path.join(HERE, 'frontend_profile.pdf'))
if check_figure is not None:
    probs = check_figure(fig, pad_px=5)
    print(f'figcheck: {len(probs)} problem(s)')
