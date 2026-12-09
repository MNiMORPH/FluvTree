"""
Checkpoint and restart (FluvTree.save / FluvTree.load).

The decisive check: 2N steps in one run equal, bit for bit, N steps, a save,
a load into a new model object and N more steps -- for each kind of solver
(the FiniteVolumeSolver confined, with rock, and with backwater; the
DiffusionSolver of GRLP and SRLP; StreamPower). The saved state must carry
the solvers' BDF2 history: a restart without it takes a first-order step and
differs (test_checkpoint_without_history_differs shows that the check sees it).
"""

import warnings

import numpy as np
import pytest

import fluvtree as ft
from fluvtree.processes.alluvial import UnconfinedValleyWarning

DT = 3.15576e7          # one year [s]
N = 3


def _y_network(rock=False):
    """A Y network: two tributaries and a trunk, 1 km spacing."""
    x = [np.arange(4) * 1000.0, np.arange(4) * 1000.0,
         4000.0 + np.arange(4) * 1000.0]
    z = [np.array([1.32, 1.12, 0.94, 0.78]), np.array([1.30, 1.10, 0.93, 0.77]),
         np.array([0.60, 0.45, 0.30, 0.15])]
    net = ft.RiverNetwork.from_arrays(
        [[], [], [0, 1]], [[2], [2], []], x=x, z=z,
        Q=[np.full(4, 50.0), np.full(4, 50.0), np.full(4, 100.0)],
        B=[np.full(4, 300.0), np.full(4, 300.0), np.full(4, 400.0)],
        x_bl=8000.0, z_bl=0.0, S0=2.0e-4)
    if rock:
        for s, zs in zip(net.segment_ids, z):
            net.set_segment_field(s, "z_floor", zs - 0.5)
    return net


SAND = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
CASES = {
    "confined": lambda: ft.SandBed(**SAND),
    "rock": lambda: ft.SandBed(rock_K=4.0e-9, floor_scale=0.5, **SAND),
    "backwater": lambda: ft.SandBed(backwater=True, water_level="normal", **SAND),
    "unconfined": lambda: ft.SandBed(valley_confined=False, **SAND),
    "stream_power": lambda: ft.StreamPower(K=1.0e-9),
}


def _model(case):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UnconfinedValleyWarning)
        return ft.FluvTree(_y_network(rock=(case == "rock")), [CASES[case]()])


def _state(model):
    """Every node field the run changes, and the clock."""
    net = model.network
    out = [net.get_flat_field("z"), np.array([model.t])]
    for name in ("z_floor", "b", "h"):
        try:
            out.append(net.get_flat_field(name))
        except KeyError:
            pass
    return np.concatenate(out)


@pytest.mark.parametrize("case", sorted(CASES))
def test_restart_is_bit_for_bit(case, tmp_path):
    """2N steps equal N steps, save, load, N steps, bit for bit."""
    whole = _model(case)
    whole.run(DT, nt=2 * N)
    first = _model(case)
    first.run(DT, nt=N)
    path = tmp_path / "model.ckpt"
    first.save(path)
    restored = ft.FluvTree.load(path)
    assert restored is not first
    assert restored.processes[0].network is restored.network
    restored.run(DT, nt=N)
    assert np.array_equal(_state(restored), _state(whole))


@pytest.mark.parametrize("case", ["confined", "rock", "unconfined"])
def test_checkpoint_without_history_differs(case, tmp_path):
    """The bite: drop the BDF2 history from the saved state (the bed of the
    step before last and that step's length); the restored run then takes a
    first-order step and differs from the whole run."""
    whole = _model(case)
    whole.run(DT, nt=2 * N)
    first = _model(case)
    first.run(DT, nt=N)
    first.save(tmp_path / "model.ckpt")
    restored = ft.FluvTree.load(tmp_path / "model.ckpt")
    solver = restored.processes[0].solver
    assert solver._zold2 is not None
    solver._zold2, solver._dt_prev = None, None
    restored.run(DT, nt=N)
    assert not np.array_equal(_state(restored), _state(whole))


def test_unpicklable_attribute_is_named(tmp_path):
    """A lambda on a process (base_level as a function of time) cannot be
    saved; the error names it, and no file is left behind."""
    model = _model("confined")
    model.processes[0].base_level = lambda t: 0.0
    with pytest.raises(TypeError, match=r"processes\[0\]\.base_level"):
        model.save(tmp_path / "model.ckpt")
    assert not list(tmp_path.iterdir())


def test_not_a_checkpoint(tmp_path):
    """A pickle that is not a FluvTree checkpoint is refused."""
    import pickle
    path = tmp_path / "other.pkl"
    path.write_bytes(pickle.dumps({"a": 1}))
    with pytest.raises(ValueError, match="not a FluvTree checkpoint"):
        ft.FluvTree.load(path)
