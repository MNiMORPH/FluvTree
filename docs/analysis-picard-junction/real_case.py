"""Build the real hanging-junction step (repro_picard_divergence.py state) and return the solver.
Needs MT_ROOT: a directory holding paleoflow/moose_lake_outlet/{run_outlets_demo.json,.npz,network_outlets_net.json}
(copied read-only from AW's MississippiTerraces repo), and the river-valley-network skill scripts."""
import json, os, sys
import numpy as np
sys.path.insert(0, '/home/awickert/.claude/skills/river-valley-network/scripts')
import run_network as RN
from assemble_network import to_fluvtree
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

MT_ROOT = os.environ.get('MT_ROOT', '/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/scratchpad/mt')


def build(Q_kettle=20000.0):
    cwd = os.getcwd(); os.chdir(MT_ROOT)
    try:
        cfg = json.load(open('paleoflow/moose_lake_outlet/run_outlets_demo.json'))
        R = np.load(cfg['out']); S = json.load(open(cfg['network']))['segments']
        c = SandClosure(**cfg['closure']); Qadd = np.zeros(len(S))
        mk = [s for s in S if s['path'] == 'moose_lake_kettle'][0]
        for sid in RN._downstream_chain(S, mk['id']):
            Qadd[sid] += Q_kettle
        heads = sorted(s['id'] for s in S if not s['up'])
        S0 = [RN.head_S0(c, S[h]['Q'][0] + Qadd[h], S[h]['B'][0], cfg['phi'] * cfg['f'] * S[h]['Q'][0])
              for h in heads]
        rn = to_fluvtree(cfg['network'], S0=S0)
        for s in S:
            rn.set_segment_field(s['id'], 'z', R[f"snap_13900_{s['id']}"].copy())
            rn.set_segment_field(s['id'], 'Q', np.array(s['Q']) + Qadd[s['id']])
        sv = DiffusionSolver(rn, c, width_mode='capped', floor_scale=1.0)
    finally:
        os.chdir(cwd)
    names = np.concatenate([[s['name']] * len(s['x']) for s in S])
    idx = np.concatenate([np.arange(len(s['x'])) for s in S])
    return sv, rn, S, names, idx
