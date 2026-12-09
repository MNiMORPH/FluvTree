"""
Tests for the BMI wrapper (fluvtree.bmi.BmiFluvTree) and its Landlab grid.

The identity check: a model run through the BMI -- initialized from a YAML
file, its bed set and read through set_value / get_value in the BMI's node
order -- is bit for bit the same model built and run directly in Python from
the same numbers. The expected arrays here are assembled from the YAML's own
per-segment lists, not through the wrapper's or the network's node order.
"""

import os
import warnings

import numpy as np
import pytest

pytest.importorskip("bmipy")
yaml = pytest.importorskip("yaml")

import fluvtree as ft                                          # noqa: E402
from fluvtree.processes.alluvial import UnconfinedValleyWarning  # noqa: E402
from fluvtree.bmi import BmiFluvTree                           # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLES = os.path.join(os.path.dirname(HERE), "examples", "bmi")
Y_CONFIG = os.path.join(EXAMPLES, "sand_Y.yaml")
TABLE_CONFIG = os.path.join(EXAMPLES, "sand_rock_table.yaml")
Z = "channel_bottom__elevation"


def _config():
    with open(Y_CONFIG) as f:
        return yaml.safe_load(f)


def _bmi(config=Y_CONFIG):
    bmi = BmiFluvTree()
    bmi.initialize(config)
    return bmi


def _direct(cfg):
    """The same model as the Y configuration, built directly."""
    net_cfg = cfg["input"]["network"]
    segs = net_cfg["segments"]
    net = ft.RiverNetwork.from_arrays(
        net_cfg["upstream_segment_ids"], net_cfg["downstream_segment_ids"],
        x=[np.array(s["x"]) for s in segs], z=[np.array(s["z"]) for s in segs],
        Q=[np.full(len(s["x"]), float(s["Q"])) for s in segs],
        B=[np.full(len(s["x"]), float(s["B"])) for s in segs],
        x_bl=net_cfg["base_level"]["x"], z_bl=net_cfg["base_level"]["z"],
        S0=cfg["input"]["head_slope"])
    return ft.FluvTree(net, [ft.SandBed(**cfg["parameter"])])


def _expected_z(model, cfg):
    """Bed of every node in the BMI's order, assembled from the YAML's
    segment list: segment 0, 1, 2 (each upstream to downstream), then base
    level."""
    net = model.network
    n_segs = len(cfg["input"]["network"]["segments"])
    return np.r_[np.concatenate([net.get_segment_field(s, "z")
                                 for s in range(n_segs)]),
                 net.get_node_field(net.outlet_node(), "z_bl")]


def test_grid_is_the_network():
    """Nodes: the segments' nodes in segment order, then base level; edge k
    runs from node k to the node below it; x, y the configuration's planform."""
    bmi, cfg = _bmi(), _config()
    segs = cfg["input"]["network"]["segments"]
    assert bmi.get_grid_type(0) == "unstructured"
    assert bmi.get_grid_node_count(0) == 13
    assert bmi.get_grid_edge_count(0) == 12
    edges = bmi.get_grid_edge_nodes(0, np.empty(24, dtype=int)).reshape(12, 2)
    assert np.array_equal(edges[:, 0], np.arange(12))
    # the tributaries' last nodes (3, 7) join the trunk's first (8); the
    # trunk's last (11) drains to base level (12)
    assert np.array_equal(edges[:, 1], [1, 2, 3, 8, 5, 6, 7, 8, 9, 10, 11, 12])
    x = bmi.get_grid_x(0, np.empty(13))
    y = bmi.get_grid_y(0, np.empty(13))
    bl = cfg["input"]["network"]["base_level"]
    assert np.array_equal(x, np.r_[np.concatenate([s["map_x"] for s in segs]),
                                   bl["map_x"]])
    assert np.array_equal(y, np.r_[np.concatenate([s["map_y"] for s in segs]),
                                   bl["map_y"]])
    # the channel heads: grid 1, at each head segment's first node
    assert bmi.get_grid_node_count(1) == 2
    assert np.array_equal(bmi.get_grid_x(1, np.empty(2)), [0.0, 0.0])
    assert np.array_equal(bmi.get_grid_y(1, np.empty(2)), [3000.0, -3000.0])


def test_get_set_round_trip():
    """set_value writes each value to its own node of the network, and
    get_value reads it back; the pointer follows."""
    bmi, cfg = _bmi(), _config()
    z = bmi.get_value(Z, np.empty(13))
    ptr = bmi.get_value_ptr(Z)
    new = z + 0.01 * np.arange(13)
    bmi.set_value(Z, new)
    assert np.array_equal(bmi.get_value(Z, np.empty(13)), new)
    assert np.array_equal(ptr, new)
    assert not ptr.flags.writeable
    assert np.array_equal(_expected_z(bmi.model, cfg), new)
    bmi.set_value_at_indices(Z, np.array([2, 12]), np.array([5.0, -1.0]))
    assert bmi.get_value_at_indices(Z, np.empty(2), np.array([2, 12])).tolist() \
        == [5.0, -1.0]
    assert bmi.model.network.get_segment_field(0, "z")[2] == 5.0


def test_bmi_run_is_the_direct_run():
    """Identity: set the bed through the BMI, take three steps, read it back;
    the same bed set per segment and three steps of the model built directly
    give the same numbers, bit for bit."""
    cfg = _config()
    bmi = _bmi()
    model = _direct(cfg)
    bump = 0.02 * np.sin(np.arange(13.0))
    bump[-1] = 0.0
    z_set = bmi.get_value(Z, np.empty(13)) + bump
    bmi.set_value(Z, z_set)
    start = 0
    for s, seg in enumerate(cfg["input"]["network"]["segments"]):
        n = len(seg["x"])
        model.network.set_segment_field(
            s, "z", np.array(seg["z"]) + bump[start:start + n])
        start += n
    dt = float(cfg["numerical"]["time_step"])     # 3.15576e7: text to PyYAML
    for _ in range(3):
        bmi.update()
    model.run(dt, nt=3)
    assert bmi.get_current_time() == model.t == 3 * dt
    z_bmi = bmi.get_value(Z, np.empty(13))
    assert np.array_equal(z_bmi, _expected_z(model, cfg))
    assert np.abs(z_bmi - z_set)[:-1].min() > 0      # every node has moved


def test_exponent_without_sign_is_a_number(tmp_path):
    """A parameter written 6e0 (YAML 1.1 reads it as text) runs as 6.0."""
    with open(Y_CONFIG) as f:
        text = f.read()
    assert "tau_crit_bank: 6.0 " in text
    path = tmp_path / "sand_Y_6e0.yaml"
    path.write_text(text.replace("tau_crit_bank: 6.0 ", "tau_crit_bank: 6e0 "))
    a, b = _bmi(), _bmi(str(path))
    a.update()
    b.update()
    assert np.array_equal(a.get_value(Z, np.empty(13)), b.get_value(Z, np.empty(13)))


def test_cell_length():
    """FluvTree's own cell length, per node: 1 km at every node of a 1 km
    spacing (a head's cell takes half the ghost spacing); below the confluence
    the two tributaries' half gaps (500 m x 300 m each) and the trunk's own
    half cell (500 m x 400 m) over the trunk's width, 400 m: 1250 m. Base
    level has no cell."""
    bmi = _bmi()
    L = bmi.get_value("channel_cell__length", np.empty(13))
    assert L[8] == pytest.approx((2 * 500.0 * 300.0 + 500.0 * 400.0) / 400.0,
                                 rel=1e-14)
    assert np.allclose(np.delete(L[:12], 8), 1000.0, rtol=1e-14, atol=0)
    assert np.isnan(L[12])


def test_update_until():
    """update_until lands on the target, its last step shortened, as
    FluvTree.run(until=...)."""
    cfg = _config()
    bmi = _bmi()
    model = _direct(cfg)
    dt = bmi.get_time_step()
    bmi.update_until(2.5 * dt)
    model.run(dt, until=2.5 * dt)
    assert bmi.get_current_time() == pytest.approx(2.5 * dt, rel=1e-12)
    assert np.array_equal(bmi.get_value(Z, np.empty(13)), _expected_z(model, cfg))
    with pytest.raises(ValueError):
        bmi.update_until(dt)


def test_variables_and_table_config():
    """From a nodes table: one segment, the mouth row as base level, rock
    offered; every variable's size matches its grid."""
    bmi = _bmi(TABLE_CONFIG)
    assert bmi.get_grid_node_count(0) == 13          # 25 rows, every second
    assert "bedrock_surface__elevation" in bmi.get_output_var_names()
    for name in set(bmi.get_input_var_names()) | set(bmi.get_output_var_names()):
        grid = bmi.get_var_grid(name)
        size = (bmi.get_grid_edge_count(grid)
                if bmi.get_var_location(name) == "edge"
                else bmi.get_grid_node_count(grid))
        assert bmi.get_var_nbytes(name) == 8 * size
    z = bmi.get_value(Z, np.empty(13))
    assert z[-1] == 300.0                            # the mouth row
    supply = "channel_entrance_water_sediment~bedload__volume_flow_rate"
    assert bmi.get_value(supply, np.empty(1))[0] == 1.0e-4


def test_landlab_network_model_grid():
    """The Landlab grid holds the BMI's nodes and edges under its own
    numbering; values map through the returned indices, and flow runs along
    the BMI's edges."""
    pytest.importorskip("landlab")
    from fluvtree.bmi import network_model_grid
    bmi = _bmi()
    mg, node, link = network_model_grid(bmi)
    x = bmi.get_grid_x(0, np.empty(13))
    assert np.array_equal(mg.x_of_node[node], x)
    edges = bmi.get_grid_edge_nodes(0, np.empty(24, dtype=int)).reshape(12, 2)
    assert np.array_equal(mg.at_node["flow__receiver_node"][node[edges[:, 0]]],
                          node[edges[:, 1]])
    assert mg.status_at_node[node[12]] == mg.BC_NODE_IS_FIXED_VALUE
    L = bmi.get_value("channel_cell__length", np.empty(13))
    assert np.array_equal(mg.at_node["channel_cell_length"][node], L,
                          equal_nan=True)
    assert np.array_equal(mg.at_link["channel_node_spacing"][link],
                          bmi.get_value("channel_centerline__node_spacing", np.empty(12)))


TWO_CONFIG = os.path.join(EXAMPLES, "sand_streampower_Y.yaml")


def test_two_processes_run_in_order():
    """The list form: SandBed then StreamPower each step, as FluvTree.add in
    that order, bit for bit; the variables are the union of the two, each
    once; and the second process does act (SandBed alone gives another bed)."""
    cfg = _config()
    bmi = _bmi(TWO_CONFIG)
    assert [type(p).__name__ for p in bmi.model.processes] == \
        ["SandBed", "StreamPower"]
    model = _direct(cfg)
    model.add(ft.StreamPower(K=1.0e-9, m=0.5))
    alone = _direct(cfg)
    dt = bmi.get_time_step()
    for _ in range(3):
        bmi.update()
    model.run(dt, nt=3)
    alone.run(dt, nt=3)
    z = bmi.get_value(Z, np.empty(13))
    assert np.array_equal(z, _expected_z(model, cfg))
    assert not np.array_equal(z, _expected_z(alone, cfg))
    one = _bmi()
    for names in ("get_input_var_names", "get_output_var_names"):
        got = getattr(bmi, names)()
        assert len(set(got)) == len(got)
        assert set(got) == set(getattr(one, names)())   # StreamPower adds none


def test_process_list_and_single_form_not_both():
    """A configuration gives the processes one way or the other."""
    cfg = _config()
    cfg["processes"] = [{"process": "StreamPower", "parameter": {"K": 1e-9}}]
    with pytest.raises(ValueError, match="not both"):
        BmiFluvTree().initialize(cfg)


@pytest.mark.parametrize("config", [Y_CONFIG, TABLE_CONFIG, TWO_CONFIG])
def test_checkpoint_restart_is_bit_for_bit(config, tmp_path):
    """N steps, save_state, a NEW BmiFluvTree, load_state, N steps: the
    numbers of 2N steps in one run, bit for bit, for every output; the same
    through initialize with input: checkpoint."""
    n = 3
    whole = _bmi(config)
    for _ in range(2 * n):
        whole.update()
    first = _bmi(config)
    for _ in range(n):
        first.update()
    path = tmp_path / "run.ckpt"
    first.save_state(str(path))
    restored = BmiFluvTree()
    restored.load_state(str(path))
    via_yaml = BmiFluvTree()
    via_yaml.initialize({"input": {"checkpoint": str(path)}})
    for bmi in (restored, via_yaml):
        assert bmi.get_current_time() == n * first.get_time_step()
        assert bmi.get_time_step() == whole.get_time_step()
        assert bmi.get_end_time() == whole.get_end_time()
        for _ in range(n):
            bmi.update()
        assert bmi.get_current_time() == whole.get_current_time()
        assert bmi.get_output_var_names() == whole.get_output_var_names()
        for name in whole.get_output_var_names():
            size = whole.get_var_nbytes(name) // 8
            assert np.array_equal(bmi.get_value(name, np.empty(size)),
                                  whole.get_value(name, np.empty(size)),
                                  equal_nan=True), name


def test_checkpoint_without_history_differs(tmp_path):
    """The bite: the same restart with the BDF2 history dropped from the
    restored solver (the bed of the step before last and that step's length)
    differs from the whole run."""
    whole, first = _bmi(TABLE_CONFIG), _bmi(TABLE_CONFIG)
    for _ in range(6):
        whole.update()
    for _ in range(3):
        first.update()
    first.save_state(str(tmp_path / "run.ckpt"))
    restored = BmiFluvTree()
    restored.load_state(str(tmp_path / "run.ckpt"))
    solver = restored.model.processes[0].solver
    assert solver._zold2 is not None
    solver._zold2, solver._dt_prev = None, None
    for _ in range(3):
        restored.update()
    assert not np.array_equal(restored.get_value(Z, np.empty(13)),
                              whole.get_value(Z, np.empty(13)))


def test_checkpoint_config_takes_nothing_else(tmp_path):
    """A configuration with a checkpoint gives no network or processes."""
    bmi = _bmi()
    bmi.save_state(str(tmp_path / "run.ckpt"))
    cfg = {"input": {"checkpoint": str(tmp_path / "run.ckpt")},
           "processes": [{"process": "SandBed"}]}
    with pytest.raises(ValueError, match="restores the whole model"):
        BmiFluvTree().initialize(cfg)


def test_time_units_in_the_configuration():
    """time_step and end_time in years (time_units: yr, or "1 yr" as text)
    are read as seconds; the BMI's time stays in seconds."""
    from fluvtree.bmi import from_seconds, to_seconds
    seconds = _bmi()
    for numerical in ({"time_units": "yr", "time_step": 1, "end_time": 100},
                      {"time_step": "1 yr", "end_time": "0.1 kyr"},
                      {"time_units": "d", "time_step": "1 yr",
                       "end_time": 36525}):
        cfg = _config()
        cfg["numerical"] = numerical
        bmi = BmiFluvTree()
        bmi.initialize(cfg)
        assert bmi.get_time_units() == "s"
        assert bmi.get_time_step() == 3.15576e7
        assert bmi.get_end_time() == pytest.approx(3.15576e9, rel=1e-15)
    bmi.update()
    seconds.update()
    assert np.array_equal(bmi.get_value(Z, np.empty(13)),
                          seconds.get_value(Z, np.empty(13)))
    assert to_seconds(10, "kyr") == 3.15576e11
    assert from_seconds(bmi.get_current_time(), "yr") == 1.0
    with pytest.raises(ValueError, match="time unit"):
        to_seconds("3 fortnights")


def test_cell_length_for_every_process_kind():
    """channel_cell__length for the FiniteVolumeSolver (confined), the
    DiffusionSolver (unconfined: GRLP's stencil) and StreamPower (the same
    geometry from the network): one definition, the same lengths on the Y
    network; and in the SandBed + StreamPower pair, the solver's lengths."""
    confined = _bmi().get_value("channel_cell__length", np.empty(13))
    for process in ({"process": "SandBed",
                     "parameter": dict(_config()["parameter"],
                                       valley_confined=False)},
                    {"process": "StreamPower", "parameter": {"K": 1.0e-9}}):
        cfg = _config()
        del cfg["mode"], cfg["parameter"]
        cfg["processes"] = [process]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UnconfinedValleyWarning)
            bmi = BmiFluvTree()
            bmi.initialize(cfg)
        assert "channel_cell__length" in bmi.get_output_var_names()
        L = bmi.get_value("channel_cell__length", np.empty(13))
        assert np.allclose(L[:12], confined[:12], rtol=1e-14, atol=0)
        assert np.isnan(L[12])
    pair = _bmi(TWO_CONFIG)
    assert pair._owner["channel_cell__length"] == 0          # SandBed's solver
    assert np.array_equal(pair.get_value("channel_cell__length", np.empty(13)),
                          confined, equal_nan=True)


def test_setting_one_head_supply_keeps_the_others_slope():
    """A head that takes its supply from a slope reads NaN; setting another
    head's supply leaves it alone, and the model still steps."""
    bmi = _bmi()
    name = "channel_entrance_water_sediment~bedload__volume_flow_rate"
    bmi.set_value_at_indices(name, np.array([0]), np.array([0.01]))
    net = bmi.model.network
    supplies = [net.graph.nodes[n].get("S0") for n in net.graph.nodes
                if net.graph.in_degree(n) == 0]
    assert sum(s is not None and np.isfinite(s) for s in supplies) == 1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UnconfinedValleyWarning)
        bmi.update()
    assert np.isfinite(bmi.get_current_time())


def test_signed_exponents_are_numbers():
    from fluvtree.bmi import _exponents_as_numbers
    out = _exponents_as_numbers({"a": "3.15576e7", "b": "1e-3", "c": "5e+2",
                                 "d": "text"})
    assert out == {"a": 3.15576e7, "b": 1e-3, "c": 500.0, "d": "text"}
