"""Selftest check 5 of the river-valley-network skill (pure St. Croix spillway, 20,000 m3/s clear-water onset at 13.5 ka,
dt 10 yr, adaptive halving) against a chosen FluvTree source tree. Reads AW's MississippiTerraces repo (read-only; run
with it as the working directory) and writes only to a temporary folder.
Usage (cwd = MississippiTerraces repo root): python stcroix_check5.py <fluvtree src dir>"""
import json, os, subprocess, sys, tempfile, time
SRC = os.path.abspath(sys.argv[1]); sys.path.insert(0, SRC)
import fluvtree.solvers.diffusion as D                        # pin this tree before the runner adds the frozen one
import numpy as np
R = '/home/awickert/.claude/skills/river-valley-network/scripts/'
sys.path.insert(0, R); import run_network as RN
assert D.__file__.startswith(SRC), D.__file__
T = tempfile.mkdtemp()
cfg5 = json.load(open('paleoflow/st_croix/network_test.json')); cfg5['tributaries'][0]['Q_bg'] = 0.0
json.dump(cfg5, open(T + '/cfg5.json', 'w'))
subprocess.run([sys.executable, R + 'assemble_network.py', T + '/cfg5.json', T + '/net5.json'], check=True, capture_output=True,
               env=dict(os.environ, PYTHONPATH=SRC))
S = json.load(open(T + '/net5.json'))['segments']
rc = dict(network=T + '/net5.json', t_start=14500, t_end=13300, dt_yr=10, piece_yr=100, phi=1.0, f=4.777e-5,
          closure=dict(D=5e-4, n=0.035, tau_crit_bank=6.0), width_mode='capped', floor_scale=1.0,
          inputs=[dict(name='duluth', path='st_croix', Q=[[14500, 0], [13500, 0], [13500, 20000], [13300, 20000]])], snapshots=[13600])
t0 = time.time(); Rr = RN.run(rc)
low = min(float(np.min(np.array(z) - np.array(s['floor']))) for z, s in zip(Rr['z_end'], S))
print(f"tree {D.__file__}\nstats {Rr['stats'] if 'budget' not in Rr['stats'] else {k: v for k, v in Rr['stats'].items() if k != 'budget'}}; "
      f"min(z - floor) at end {low:+.4f} m; wall {time.time() - t0:.0f} s")
