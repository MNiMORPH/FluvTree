"""
CSDMS Basic Model Interface (BMI) v2.0 for FluvTree.

``BmiFluvTree`` drives one :class:`~fluvtree.model.FluvTree` model -- a
:class:`~fluvtree.network.RiverNetwork` and the processes that run on it, in
order, each step -- through the BMI: ``initialize`` reads a YAML file in sections (as gFlex's), ``update``
takes one time step, and ``get_value`` / ``set_value`` read and write the
network's fields in one fixed, public node order. The wrapper holds no physical
state: every value it returns is read off the network, and every value it sets
is written there, where the processes read it before their next step (the
read-field / write-field contract, docs/fluvtree-engine-architecture.md).

Style follows gFlex's BMI: it subclasses ``bmipy.Bmi`` when bmipy is installed
and otherwise raises on construction, so FluvTree itself does not need bmipy.
Landlab is optional too: :func:`network_model_grid` builds a Landlab
``NetworkModelGrid`` from the BMI's own grid functions.

Grids
-----
Grid 0 -- the river network, BMI type ``"unstructured"`` (rank 2).
    Nodes: every segment's interior nodes, segment by segment in ``segment_ids``
    order and each segment upstream to downstream
    (:meth:`RiverNetwork.node_order`, the order the solvers concatenate in),
    then ONE more node, last: base level, the outlet junction, which carries
    ``x_bl`` and ``z_bl``. Channel heads and confluences hold no ``x`` or
    ``z`` in FluvTree and are not nodes: a confluence is the edge from each
    tributary's last node to the first node of the segment below.
    Edges: edge ``k`` runs from node ``k`` to the node below it (the next node
    of its segment; the first node of the segment below; base level from the
    mouth's last node). There are as many edges as interior nodes, and edge
    ``k``'s tail is node ``k``: an array held per node for the face below it
    (FluvTree's channel width ``b``) is an edge array as it stands.
    Coordinates: planform ``x``, ``y`` [m] where the network carries them
    (the optional segment fields ``map_x`` and ``map_y``, and the same names on
    the outlet node for base level, else extrapolated from the last two
    nodes); otherwise ``x`` is the downstream distance and ``y`` a schematic lane for
    each segment (the layout of ``fluvtree.plot.planform``, lanes one median
    node spacing apart), because with ``y = 0`` the nodes of two tributaries
    would lie on top of one another.

Grid 1 -- the channel heads, BMI type ``"unstructured"`` with nodes and no
    edges (only for the alluvial processes, which read a sediment supply): one
    node per head segment, in ascending head-segment order, at the head
    segment's first node. (BMI also names a ``"points"`` type, but the CSDMS
    bmi-tester does not accept it.)

Variables
---------
One table, :data:`VARIABLES`, maps each BMI name to its FluvTree field, its
units, and where it lives. Which of them a model offers depends on its
processes (:meth:`BmiFluvTree.get_input_var_names`): the union of what each
offers, each name once. All the processes share the one network, so there is
no conflict to resolve in a value: an input set through the BMI is written to
the network and read by every process that reads that field, and an output is
read off the network after the step, where it holds what the last process in
run order to write that field left there. The cell length
(``channel_cell__length``), which no process writes to the network, is read
from the last process in run order whose solver stores sediment in cells (the
:class:`~fluvtree.solvers.FiniteVolumeSolver` or the
:class:`~fluvtree.solvers.DiffusionSolver`), and only where none does from
StreamPower, which stores no sediment and offers the same geometry computed
from the network (meaningful to a coupler as the length a node stands for,
not as a store of StreamPower's). At the base-level node, FluvTree
holds only the bed elevation (``z_bl``) and, with a backwater, the water
surface (``water_surface_bl``); every other node variable reads NaN there, and
a value set there is not used. A field the network does not hold (yet) reads
NaN (``source`` reads 0: none is no source).

``get_value_ptr`` returns a read-only array that the wrapper refreshes in
place after ``initialize``, after every ``update`` and after every
``set_value``: a reference that stays valid and follows the model. FluvTree
replaces a field's array whenever it writes it (``set_segment_field``), so no
array of the network itself could serve as a lasting pointer; writing goes
through ``set_value``, which writes the network.

Time is in seconds (``get_time_units`` is ``"s"``), starts at 0, and steps by
the configuration's ``time_step``; ``update_until(t)`` is ``FluvTree.run(dt,
until=t)``, whose last step is shortened to land on ``t``. FluvTree works in
seconds, and so does every rate in :data:`VARIABLES` (``m s-1``, ``m3 s-1``).
The configuration's ``numerical`` section may state the time step and the end
time in other units (``time_units: yr``, or ``time_step: "100 yr"``); they
are converted to seconds as they are read, and nothing else is: process
parameters (an ``uplift`` rate, an erodibility) stay in SI units, per second.
A coupler that counts in years converts with :func:`to_seconds` and
:func:`from_seconds` (``bmi.update_until(to_seconds(10, "kyr"))``).

Configuration (YAML; units SI, time in seconds unless stated)
-------------------------------------------------------------
::

    mode:
      process: SandBed           # SandBed | GravelBed | StreamPower
    parameter:                   # the process's keyword arguments, as in Python
      D: 0.5e-3
      n: 0.035
      tau_crit_bank: 6.0
    # ... OR several processes, run in this order each step (in place of
    # mode: process and parameter):
    processes:
      - {process: SandBed, parameter: {D: 0.5e-3, n: 0.035, tau_crit_bank: 6.0}}
      - {process: StreamPower, parameter: {K: 1.0e-9}}
    input:
      # EITHER a network from arrays (as RiverNetwork.from_arrays) ...
      network:
        upstream_segment_ids: [[], [], [0, 1]]
        downstream_segment_ids: [[2], [2], []]
        segments:                # one entry per segment, in segment-id order
          - {x: [...], z: [...], Q: [...], B: [...]}   # Q, B: array or scalar
          # optional per segment: z_floor (rock), map_x, map_y (planform)
        base_level: {z: 0.0}     # optional x, map_x, map_y
      # ... OR one river from a table of nodes (a CSV with a header row)
      nodes_file: nodes_Middle.csv          # relative to this file
      columns: {distance: s_m, elevation: z, area: area_m2, x: x, y: y}
      distance_measured: upstream           # from the mouth; or downstream
      every: 10                             # every 10th row, counted from the mouth
      discharge_per_area: 1.0e-7            # Q = this * area (or columns: discharge)
      valley_width: 100.0                   # a value, or a column name
      alluvium_thickness: 0.5               # with rock: z_floor = z - this
      # the head boundary: one of these two (network-wide)
      head_sediment_supply: 0.0             # [m3/s]; or head_slope: 0.001
      # ... OR the whole model from a checkpoint (BmiFluvTree.save_state),
      # in place of everything above and of the processes:
      checkpoint: run.ckpt                  # relative to this file
    numerical:
      time_step: 3.15576e7       # [s]; or with its unit, as "100 yr"
      end_time: .inf             # [s], optional; or as "1 Myr"
      time_units: s              # optional: the unit of the plain numbers
                                 # above (s, min, h, d, yr, kyr, Myr; a year
                                 # is 365.25 days); converted to seconds
    output: {}                   # reserved

In the table form the most downstream row is base level and the others are the
one segment's nodes.

Checkpoint and restart
----------------------
``save_state(path)`` writes the whole model -- the network, the processes and
their solvers' private state, the BDF2 history and the step control among it --
with the BMI's time step, start time and end time, to one file
(:meth:`FluvTree.save <fluvtree.model.FluvTree.save>`, a tagged, versioned
pickle). ``load_state(path)`` on a new ``BmiFluvTree``, in place of
``initialize``, or ``initialize`` from a configuration whose ``input`` is only
``checkpoint: path`` (a ``numerical`` section there overrides the saved time
step and end time), restores it: N steps, save, restore, N steps give the
numbers of 2N steps, bit for bit. BMI 2.0 has no functions for this; these two
are FluvTree's. A process attribute that is a ``lambda`` cannot be saved, and
the error names it. Load only checkpoints you trust: unpickling runs code. Only scalars and lists come from YAML: a process argument
that must be a function (``uplift=lambda x: ...``, ``base_level``, a
``water_level`` in time) is set on
the process after ``initialize`` (``bmi.model.processes[k]``, in run order).
"""

import csv
import os
import re

import numpy as np

try:
    from bmipy import Bmi as _BmiBase
except ImportError as _err:          # usable without bmipy, just not a Bmi
    _BmiBase = object
    _bmipy_import_error = _err
else:
    _bmipy_import_error = None


#: BMI name -> (FluvTree field, units, location, grid). The single table of
#: names. Standard names from the CSDMS list where one fits (names 2.0.0 and
#: 0.8.x, as shipped with the ``standard-names`` package); the others follow
#: its pattern and AW's TerraPIN BMI (``channel_bottom__elevation``,
#: ``valley__width``).
VARIABLES = {
    # bed elevation: the valley floor of a long-profile model
    "channel_bottom__elevation": ("z", "m", "node", 0),
    # the rock under the alluvium (processes with rock_K)
    "bedrock_surface__elevation": ("z_floor", "m", "node", 0),
    # water discharge
    "channel_water_x-section__volume_flow_rate": ("Q", "m3 s-1", "node", 0),
    # valley width, wall to wall
    "valley__width": ("B", "m", "node", 0),
    # rate of rise of the valley floor from bed material added there
    # (network.set_source; no standard name fits)
    "valley_floor_sediment__source_rate": ("source", "m s-1", "node", 0),
    # channel width of the face below each node: an edge quantity
    "channel_x-section_top__width": ("b", "m", "edge", 0),
    # FluvTree's spacing along the river from each node to the node below
    # (from x and x_bl; the face length of the solvers): longer than the
    # straight chord between planform coordinates on a winding river. Not
    # Landlab's "reach_length", which is the length of a link that stores
    # sediment (NetworkSedimentTransporter): here the sediment is stored in
    # the nodes' cells, and an edge is only the distance between two of them
    "channel_centerline__node_spacing": ("x", "m", "edge", 0),
    # the length of each node's cell, FluvTree's own (the solver's
    # cell_length: half the spacing to each neighbor, the full ghost half-cell
    # at a head, width-weighted below a confluence; for StreamPower, which
    # stores no sediment, the same geometry from the network); NaN at base
    # level, which has no cell
    "channel_cell__length": ("cell_length", "m", "node", 0),
    # flow depth and water surface (backwater)
    "channel_water_x-section__mean_of_depth": ("h", "m", "node", 0),
    "channel_water_surface__elevation": ("water_surface", "m", "node", 0),
    # sediment supply at each channel head, volume of grains
    "channel_entrance_water_sediment~bedload__volume_flow_rate":
        ("Q_s_0", "m3 s-1", "node", 1),
}

#: the processes a configuration may name
PROCESSES = ("SandBed", "GravelBed", "StreamPower")


def _names_for_processes(processes):
    """The BMI input and output names of a model that runs ``processes`` in
    order: the union of each process's own (:func:`_names_for`), each name
    once, in the order first met. Returns ``(inputs, outputs, owner)``,
    ``owner[name]`` the index of the process an output is read from: the last
    in run order that offers it, since the network holds what that process
    wrote last in each step. ``channel_cell__length``, which no process
    writes, is read from the last process whose solver holds one (the lengths
    it stores sediment in), and from a StreamPower's geometry only where no
    solver holds one."""
    inputs, outputs, owner = [], [], {}
    for k, process in enumerate(processes):
        ins, outs = _names_for(process)
        inputs += [n for n in ins if n not in inputs]
        outputs += [n for n in outs if n not in outputs]
        for n in outs:
            if n == "channel_cell__length" and n in owner and \
                    _solver_cell_length(processes[owner[n]]) and \
                    not _solver_cell_length(process):
                continue
            owner[n] = k
    return tuple(inputs), tuple(outputs), owner


def _solver_cell_length(process):
    """Whether ``process`` has a solver that holds its cell lengths."""
    return hasattr(getattr(process, "solver", None), "cell_length")


def _names_for(process):
    """The BMI input and output names that ``process`` offers, from what it
    reads and writes and how it is set up."""
    from fluvtree.processes.alluvial import DiffusionProcess
    from fluvtree.solvers.finite_volume import FiniteVolumeSolver
    inputs = ["channel_bottom__elevation",
              "channel_water_x-section__volume_flow_rate",
              "valley_floor_sediment__source_rate"]
    outputs = ["channel_bottom__elevation", "channel_centerline__node_spacing"]
    if isinstance(process, DiffusionProcess):
        inputs.insert(2, "valley__width")
        inputs.append("channel_entrance_water_sediment~bedload__volume_flow_rate")
        if process._rock is not None:
            inputs.insert(1, "bedrock_surface__elevation")
            outputs.append("bedrock_surface__elevation")
        if isinstance(process.solver, FiniteVolumeSolver) and \
                process.valley_confined:
            outputs.append("channel_x-section_top__width")
        if process.backwater:
            outputs += ["channel_water_x-section__mean_of_depth",
                        "channel_water_surface__elevation"]
    from fluvtree.processes.stream_power import StreamPower
    if _solver_cell_length(process) or isinstance(process, StreamPower):
        outputs.append("channel_cell__length")
    return tuple(inputs), tuple(outputs)


# --------------------------------------------------------------------------- #
# Building the model from a configuration
# --------------------------------------------------------------------------- #

def _read_config(config_file):
    """The configuration as a dict, and the directory its paths are relative
    to. ``config_file``: a path to a YAML file, or a dict of the same form."""
    if isinstance(config_file, dict):
        return config_file, os.getcwd()
    import yaml
    with open(config_file) as f:
        cfg = _exponents_as_numbers(yaml.safe_load(f))
    return cfg, os.path.dirname(os.path.abspath(config_file))


#: a number in exponent form whose exponent has no sign (``3.15576e7``):
#: YAML 1.1, which PyYAML follows, reads it as a string
_UNSIGNED_EXPONENT = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)[eE][-+]?\d+$")


def _exponents_as_numbers(item):
    """``item`` with every string of the form ``3.15576e7`` or ``1e-3`` made a
    float (YAML 1.1 reads an exponent without a decimal point as text)."""
    if isinstance(item, dict):
        return {k: _exponents_as_numbers(v) for k, v in item.items()}
    if isinstance(item, list):
        return [_exponents_as_numbers(v) for v in item]
    if isinstance(item, str) and _UNSIGNED_EXPONENT.match(item):
        return float(item)
    return item


#: seconds in each time unit a configuration may name; the year is the
#: Julian year, 365.25 days (3.15576e7 s), as in FluvTree's own scripts
TIME_UNITS = {"s": 1.0, "min": 60.0, "h": 3600.0, "hr": 3600.0,
              "d": 86400.0, "day": 86400.0,
              "yr": 3.15576e7, "a": 3.15576e7, "year": 3.15576e7,
              "kyr": 3.15576e10, "ka": 3.15576e10,
              "Myr": 3.15576e13, "Ma": 3.15576e13}


def _seconds_in(unit):
    try:
        return TIME_UNITS[unit]
    except KeyError:
        raise ValueError("time unit %r: one of %s" % (unit, ", ".join(TIME_UNITS))) \
            from None


def to_seconds(value, unit="s"):
    """A duration in seconds, FluvTree's unit of time: ``value`` a number in
    ``unit`` (default ``"s"``; see :data:`TIME_UNITS`), or text that carries
    its own unit, ``"100 yr"`` (which ``unit`` then does not apply to). For a
    coupler that counts time in years: ``bmi.update_until(to_seconds(t,
    "yr"))``."""
    if isinstance(value, str):
        parts = value.split()
        if len(parts) == 2:
            return float(parts[0]) * _seconds_in(parts[1])
        if len(parts) == 1:
            return float(parts[0]) * _seconds_in(unit)
        raise ValueError("%r: a number and a time unit, as '100 yr'" % value)
    return float(value) * _seconds_in(unit)


def from_seconds(seconds, unit):
    """A duration ``seconds`` [s] in ``unit`` (see :data:`TIME_UNITS`), the
    inverse of :func:`to_seconds`: ``from_seconds(bmi.get_current_time(),
    "yr")``."""
    return float(seconds) / _seconds_in(unit)


def _numerical_in_seconds(numerical):
    """The ``numerical`` section with ``time_step`` and ``end_time`` in
    seconds: each a number in the section's ``time_units`` (default ``s``),
    or text with its own unit (``"100 yr"``)."""
    out = dict(numerical)
    unit = out.pop("time_units", "s")
    for key in ("time_step", "end_time"):
        if key in out:
            out[key] = to_seconds(out[key], unit)
    return out


def _per_node(value, n):
    """A value or an array, as an array of ``n`` floats."""
    return np.broadcast_to(np.asarray(value, float), (n,)).copy()


def _network_from_arrays(spec, heads):
    """A RiverNetwork from the ``input: network:`` block, with its planform
    coordinates as the fields ``map_x``, ``map_y`` where they are given."""
    from fluvtree.network import RiverNetwork
    segs = spec["segments"]
    x = [np.asarray(s["x"], float) for s in segs]
    bl = spec.get("base_level", {})
    net = RiverNetwork.from_arrays(
        spec["upstream_segment_ids"], spec["downstream_segment_ids"],
        x=x, z=[np.asarray(s["z"], float) for s in segs],
        Q=[_per_node(s["Q"], len(xi)) for s, xi in zip(segs, x)],
        B=[_per_node(s["B"], len(xi)) for s, xi in zip(segs, x)],
        x_bl=bl.get("x"), z_bl=bl["z"], **heads)
    for sid, s, xi in zip(net.segment_ids, segs, x):
        if "z_floor" in s:
            net.set_segment_field(sid, "z_floor", _per_node(s["z_floor"], len(xi)))
        for name in ("map_x", "map_y"):
            if name in s:
                net.set_segment_field(sid, name, _per_node(s[name], len(xi)))
    for name in ("map_x", "map_y"):
        if name in bl:
            net.set_node_field(net.outlet_node(), name, float(bl[name]))
    return net


def _network_from_table(inp, root, heads):
    """A one-segment RiverNetwork from a table of nodes (``input:
    nodes_file``). The most downstream row is base level. The planform
    columns, where named, become the fields ``map_x``, ``map_y``."""
    from fluvtree.network import RiverNetwork
    with open(os.path.join(root, inp["nodes_file"])) as f:
        rows = list(csv.DictReader(f))
    cols = dict(distance="s_m", elevation="z")
    cols.update(inp.get("columns", {}))

    def column(name):
        return np.array([float(r[name]) for r in rows])

    s = column(cols["distance"])
    # downstream distance, increasing downstream
    x = s.max() - s if inp.get("distance_measured", "upstream") == "upstream" else s
    order = np.argsort(x, kind="stable")[::-1]          # mouth first
    order = order[::int(inp.get("every", 1))][::-1]     # every n-th, mouth kept
    x = x[order]
    z = column(cols["elevation"])[order]
    if "discharge" in cols:
        Q = column(cols["discharge"])[order]
    else:
        Q = float(inp["discharge_per_area"]) * column(cols["area"])[order]
    B = inp.get("valley_width", 1.0)
    B = column(B)[order] if isinstance(B, str) else _per_node(B, len(x))
    net = RiverNetwork.from_arrays([[]], [[]], x=[x[:-1]], z=[z[:-1]], Q=[Q[:-1]],
                                   B=[B[:-1]], x_bl=float(x[-1]), z_bl=float(z[-1]),
                                   **heads)
    seg = net.segment_ids[0]
    if "area" in cols:
        net.set_segment_field(seg, "A", column(cols["area"])[order][:-1])
    if "bedrock_elevation" in cols:
        net.set_segment_field(seg, "z_floor",
                              column(cols["bedrock_elevation"])[order][:-1])
    elif "alluvium_thickness" in inp:
        net.set_segment_field(seg, "z_floor",
                              z[:-1] - float(inp["alluvium_thickness"]))
    for name, key in (("map_x", "x"), ("map_y", "y")):
        if key in cols:
            values = column(cols[key])[order]
            net.set_segment_field(seg, name, values[:-1])
            net.set_node_field(net.outlet_node(), name, float(values[-1]))
    return net


def _process_specs(cfg):
    """The processes a configuration names, in run order, as ``(name,
    parameters)``: from ``processes:`` (a list of ``{process:, parameter:}``)
    or from the one-process form, ``mode: process`` and ``parameter``."""
    if "processes" in cfg:
        if "process" in (cfg.get("mode") or {}) or "parameter" in cfg:
            raise ValueError("give the processes either as a list (processes:) or "
                             "as one (mode: process, and parameter:), not both")
        entries = cfg["processes"]
        if not isinstance(entries, list) or not entries:
            raise ValueError("processes: a list of {process: Name, parameter: "
                             "{...}}, at least one")
    else:
        entries = [{"process": (cfg.get("mode") or {}).get("process", "SandBed"),
                    "parameter": cfg.get("parameter")}]
    specs = []
    for k, entry in enumerate(entries):
        unknown = set(entry) - {"process", "parameter"}
        if unknown:
            raise ValueError("processes[%d]: unknown key(s) %s; each entry has "
                             "process and parameter" % (k, sorted(unknown)))
        name = entry.get("process")
        if name not in PROCESSES:
            raise ValueError("process must be one of %s, not %r"
                             % (", ".join(PROCESSES), name))
        specs.append((name, entry.get("parameter") or {}))
    return specs


def build_from_config(config_file):
    """
    A :class:`~fluvtree.model.FluvTree` model from a configuration (a path to
    a YAML file, or a dict of the same form; see the module docstring).
    Returns ``(model, numerical)``: the model with its processes added in
    run order, and the ``numerical`` section.
    """
    return _build(*_read_config(config_file))


def _build(cfg, root):
    """``build_from_config`` on a configuration already read: the dict
    ``cfg``, its paths relative to the directory ``root``."""
    import fluvtree
    specs = _process_specs(cfg)
    inp = cfg["input"]
    heads = {}
    if "head_sediment_supply" in inp:
        heads["Q_s_0"] = float(inp["head_sediment_supply"])
    if "head_slope" in inp:
        heads["S0"] = float(inp["head_slope"])
    if not heads:
        raise ValueError("input: give the channel heads a boundary, "
                         "head_sediment_supply [m3/s] or head_slope")
    if ("network" in inp) == ("nodes_file" in inp):
        raise ValueError("input: give exactly one of network or nodes_file")
    if "network" in inp:
        net = _network_from_arrays(inp["network"], heads)
    else:
        net = _network_from_table(inp, root, heads)
    model = fluvtree.FluvTree(net, [getattr(fluvtree, name)(**parameter)
                                    for name, parameter in specs])
    numerical = _numerical_in_seconds(cfg.get("numerical") or {})
    if "time_step" not in numerical:
        raise ValueError("numerical: time_step [s] is required")
    return model, numerical


# --------------------------------------------------------------------------- #
# The BMI
# --------------------------------------------------------------------------- #

class BmiFluvTree(_BmiBase):
    """BMI wrapper for a FluvTree river-network model; see the module
    docstring for the grids, the variables and the configuration file."""

    _name = "FluvTree river-network long-profile model"

    def __init__(self):
        if _bmipy_import_error is not None:
            raise ImportError(
                "bmipy is required to use BmiFluvTree. "
                "Install it with: pip install bmipy") from _bmipy_import_error
        self.model = None
        self._dt = None
        self._start_time = 0.0
        self._end_time = float("inf")
        self._inputs = self._outputs = ()
        self._owner = {}
        self._mirror = {}

    # ------------------------------------------------------------------ #
    # Control functions
    # ------------------------------------------------------------------ #

    def initialize(self, config_file):
        """Build the network and its processes from a configuration file (a
        path to YAML, or a dict of the same form; see the module docstring),
        or restore them from the checkpoint it names (``input: checkpoint``)."""
        cfg, root = _read_config(config_file)
        if "checkpoint" in (cfg.get("input") or {}):
            others = (set(cfg) - {"input", "numerical", "output"}) | (
                set(cfg["input"]) - {"checkpoint"})
            if others:
                raise ValueError(
                    "input: checkpoint restores the whole model; the "
                    "configuration may give only numerical (to change the time "
                    "step or end time) and output, not %s" % sorted(others))
            self._restore(os.path.join(root, cfg["input"]["checkpoint"]),
                          cfg.get("numerical") or {})
            return
        model, numerical = _build(cfg, root)
        self._setup(model, float(numerical["time_step"]),
                    float(numerical.get("end_time", float("inf"))), model.t)

    def save_state(self, path):
        """Save the model to the checkpoint file ``path``
        (:meth:`FluvTree.save <fluvtree.model.FluvTree.save>`, with this BMI's
        time step, start time and end time): the network, the processes and
        every solver's history, so that :meth:`load_state` (or ``initialize``
        from a configuration with ``input: checkpoint: path``), in this or a new
        ``BmiFluvTree``, runs on bit for bit as if never stopped. Not a BMI
        2.0 function: BMI has none for saving state."""
        self.model.save(path, extra={"bmi": {
            "time_step": self._dt, "start_time": self._start_time,
            "end_time": self._end_time}})

    def load_state(self, path):
        """Restore the model, its time step, start time and end time from
        the checkpoint ``path`` written by :meth:`save_state`, in place of any
        model this BMI holds; the time is the time at which it was saved. In
        place of ``initialize``. Load only checkpoints you trust: unpickling
        runs code."""
        self._restore(path, {})

    def _restore(self, path, numerical):
        """Set up from the checkpoint ``path``; ``numerical`` (time_step,
        end_time) overrides what it holds."""
        from fluvtree.model import read_checkpoint
        model, extra = read_checkpoint(path)
        saved = dict(extra.get("bmi", {}))
        saved.update(_numerical_in_seconds(numerical))
        if "time_step" not in saved:
            raise ValueError("%s holds no BMI time step (saved by FluvTree.save, "
                             "not BmiFluvTree.save_state): give numerical: "
                             "time_step" % path)
        self._setup(model, float(saved["time_step"]),
                    float(saved.get("end_time", float("inf"))),
                    float(saved.get("start_time", model.t)))

    def _setup(self, model, dt, end_time, start_time):
        """Take ``model`` and build the grid, the variables and the pointer
        arrays from it."""
        self.model = model
        net = self.model.network
        self._dt = dt
        self._end_time = end_time
        self._start_time = start_time
        self._inputs, self._outputs, self._owner = _names_for_processes(
            self.model.processes)
        self._has_heads = any(
            VARIABLES[n][3] == 1 for n in self._inputs + self._outputs)

        # The grid. Topology is fixed, so it is built once.
        order = net.node_order()
        self._order = order
        self._n_interior = sum(n for _, _, n in order)
        start_of = {s: start for s, start, _ in order}
        below = np.empty(self._n_interior, dtype=int)
        for s, start, n in order:
            below[start:start + n - 1] = np.arange(start + 1, start + n)
            d = net.downstream_segment(s)
            below[start + n - 1] = self._n_interior if d is None else start_of[d]
        self._edge_nodes = np.column_stack(
            (np.arange(self._n_interior), below)).ravel()
        self._xy = self._coordinates()
        self._heads = sorted(net.head_segments())
        self._head_index = np.array([start_of[s] for s in self._heads], dtype=int)

        self._mirror = {}
        for name in set(self._inputs + self._outputs):
            dest = np.empty(self._size(name))
            self._mirror[name] = dest
        self._refresh()

    def _coordinates(self):
        """``(x, y)`` of every grid node: the network's planform coordinates
        (``map_x``, ``map_y``) where every segment carries them, else
        downstream distance and a schematic lane for each segment."""
        net = self.model.network
        try:
            px, py = net.get_flat_field("map_x"), net.get_flat_field("map_y")
        except KeyError:
            px = None
        if px is not None:
            outlet = net.graph.nodes[net.outlet_node()]
            if "map_x" in outlet and "map_y" in outlet:
                return (np.r_[px, float(outlet["map_x"])],
                        np.r_[py, float(outlet["map_y"])])
            mouth = [start + n - 1 for s, start, n in self._order
                     if s == net.mouth_segments()[0]][0]
            return (np.r_[px, 2 * px[mouth] - px[mouth - 1]],     # extrapolated
                    np.r_[py, 2 * py[mouth] - py[mouth - 1]])
        x = net.get_flat_field("x")
        mouth = net.mouth_segments()[0]
        x_bl = self._x_bl()
        dx = np.concatenate([np.diff(np.asarray(net.get_segment_field(s, "x"),
                                                float))
                             for s, _, _ in self._order])
        spacing = float(np.median(dx)) if dx.size else 1.0
        lane = _schematic_lanes(net, spacing)
        y = np.concatenate([np.full(n_s, lane[s]) for s, _, n_s in self._order])
        return np.r_[x, x_bl], np.r_[y, lane[mouth]]

    def _x_bl(self):
        """Position of base level along the river [m]: the outlet's ``x_bl``,
        else the solvers' default, one node spacing below the last node."""
        net = self.model.network
        try:
            return float(net.get_node_field(net.outlet_node(), "x_bl"))
        except KeyError:
            xm = np.asarray(net.get_segment_field(net.mouth_segments()[0], "x"),
                            float)
            return xm[-1] + (xm[-1] - xm[-2] if xm.size > 1 else 1.0)

    def restart_history(self):
        """Not a BMI function: drop the model's time history before the next
        update, where a forcing set with set_value jumps rather than changes
        smoothly (:meth:`fluvtree.model.FluvTree.restart_history`)."""
        self.model.restart_history()

    def update(self):
        """Advance the model one time step."""
        self.model.run(self._dt, nt=1)
        self._refresh()

    def update_until(self, time):
        """Advance the model to ``time`` [s] in steps of the time step, the
        last shortened to land on it (``FluvTree.run(dt, until=time)``)."""
        if time < self.model.t - 1.0e-9 * max(abs(time), 1.0):
            raise ValueError("update_until: %g s is before the model's time, %g s"
                             % (time, self.model.t))
        self.model.run(self._dt, until=time)
        self._refresh()

    def finalize(self):
        """Release the model (FluvTree holds no files or other resources)."""
        self.model = None

    # ------------------------------------------------------------------ #
    # Info functions
    # ------------------------------------------------------------------ #

    def get_component_name(self):
        return self._name

    def get_input_item_count(self):
        return len(self._inputs)

    def get_output_item_count(self):
        return len(self._outputs)

    def get_input_var_names(self):
        """The BMI names this model takes (a subset of :data:`VARIABLES`)."""
        return self._inputs

    def get_output_var_names(self):
        """The BMI names this model gives (a subset of :data:`VARIABLES`)."""
        return self._outputs

    # ------------------------------------------------------------------ #
    # Variable info functions
    # ------------------------------------------------------------------ #

    def _check(self, name):
        if name not in self._mirror:
            raise KeyError("%r is not a variable of this model; it has %s"
                           % (name, sorted(self._mirror)))

    def get_var_grid(self, name):
        self._check(name)
        return VARIABLES[name][3]

    def get_var_type(self, name):
        self._check(name)
        return "float64"

    def get_var_units(self, name):
        self._check(name)
        return VARIABLES[name][1]

    def get_var_itemsize(self, name):
        self._check(name)
        return np.dtype("float64").itemsize

    def get_var_nbytes(self, name):
        self._check(name)
        return self._size(name) * self.get_var_itemsize(name)

    def get_var_location(self, name):
        self._check(name)
        return VARIABLES[name][2]

    def _size(self, name):
        """Number of values of variable ``name``."""
        _, _, loc, grid = VARIABLES[name]
        if grid == 1:
            return len(self._heads)
        return self._n_interior if loc == "edge" else self._n_interior + 1

    # ------------------------------------------------------------------ #
    # Time functions
    # ------------------------------------------------------------------ #

    def get_start_time(self):
        return self._start_time

    def get_end_time(self):
        return self._end_time

    def get_current_time(self):
        return self.model.t

    def get_time_step(self):
        return self._dt

    def get_time_units(self):
        return "s"

    # ------------------------------------------------------------------ #
    # Getters and setters
    # ------------------------------------------------------------------ #

    def _read(self, name):
        """The current values of variable ``name``, read off the network: a
        new array."""
        net = self.model.network
        field, _, loc, grid = VARIABLES[name]
        if grid == 1:                       # the channel heads
            everywhere = net.graph.graph.get("Q_s_0")
            out = np.empty(len(self._heads))
            for i, s in enumerate(self._heads):
                v = net.graph.nodes[net.head_node(s)].get(field, everywhere)
                out[i] = np.nan if v is None else float(v)
            return out
        if name == "channel_cell__length":
            owner = self.model.processes[self._owner[name]]
            if _solver_cell_length(owner):
                return np.r_[owner.solver.cell_length, np.nan]
            return np.r_[_geometric_cell_length(net, self._x_bl()), np.nan]
        if name == "channel_centerline__node_spacing":
            x = net.get_flat_field("x")
            return np.r_[x, self._x_bl()][self._edge_nodes[1::2]] - x
        try:
            interior = net.get_flat_field(field)
        except KeyError:                    # not (yet) on the network
            interior = np.full(self._n_interior, 0.0 if field == "source"
                               else np.nan)
        if loc == "edge":
            return interior
        outlet = net.graph.nodes[net.outlet_node()]
        at_bl = np.nan
        if field == "z":
            at_bl = float(outlet["z_bl"])
        elif field == "water_surface" and not isinstance(
                outlet.get("water_surface_bl"), (str, type(None))):
            at_bl = float(outlet["water_surface_bl"])
        return np.r_[interior, at_bl]

    def _refresh(self):
        """Bring every pointer array up to date with the network, in place."""
        for name, dest in self._mirror.items():
            dest.flags.writeable = True
            dest[:] = self._read(name)
            dest.flags.writeable = False

    def _write(self, name, values):
        """Write the full array ``values`` of input ``name`` to the network."""
        net = self.model.network
        field, _, loc, grid = VARIABLES[name]
        if grid == 1:
            # a head that takes its supply from a slope reads NaN: leave it
            for s, v in zip(self._heads, values):
                if np.isfinite(v):
                    net.set_Q_s_0(float(v), head=s)
            return
        net.set_flat_field(field, values[:self._n_interior])
        if field == "z" and values[-1] != float(
                net.get_node_field(net.outlet_node(), "z_bl")):
            net.set_z_bl(values[-1])

    def get_value(self, name, dest):
        """Copy the values of ``name`` (in the grid's node order, or edge
        order, or head order) into ``dest`` and return it."""
        self._check(name)
        dest[:] = self._read(name)
        return dest

    def get_value_ptr(self, name):
        """A read-only reference to the values of ``name``, refreshed in place
        after every update and set_value (see the module docstring)."""
        self._check(name)
        return self._mirror[name]

    def get_value_at_indices(self, name, dest, inds):
        self._check(name)
        dest[:] = self._read(name)[np.asarray(inds, dtype=int)]
        return dest

    def set_value(self, name, src):
        """Write ``src``, one value per node of ``name``'s grid, to the
        network. Values at the base-level node other than the bed elevation
        are not used."""
        if name not in self._inputs:
            raise KeyError("%r is not an input of this model; its inputs are %s"
                           % (name, list(self._inputs)))
        src = np.asarray(src, float).ravel()
        if src.size != self._size(name):
            raise ValueError("%s: %d values for %d" % (name, src.size,
                                                       self._size(name)))
        self._write(name, src)
        self._refresh()

    def set_value_at_indices(self, name, inds, src):
        if name not in self._inputs:
            raise KeyError("%r is not an input of this model; its inputs are %s"
                           % (name, list(self._inputs)))
        values = self._read(name)
        values[np.asarray(inds, dtype=int)] = np.asarray(src, float).ravel()
        self._write(name, values)
        self._refresh()

    # ------------------------------------------------------------------ #
    # Grid functions: grid 0 the network, grid 1 the channel heads
    # ------------------------------------------------------------------ #

    def _check_grid(self, grid):
        if grid not in ((0, 1) if self._has_heads else (0,)):
            raise KeyError("no grid %r" % (grid,))

    def get_grid_type(self, grid):
        self._check_grid(grid)
        return "unstructured"

    def get_grid_rank(self, grid):
        self._check_grid(grid)
        return 2

    def get_grid_size(self, grid):
        return self.get_grid_node_count(grid)

    def get_grid_node_count(self, grid):
        self._check_grid(grid)
        return self._n_interior + 1 if grid == 0 else len(self._heads)

    def get_grid_edge_count(self, grid):
        self._check_grid(grid)
        return self._n_interior if grid == 0 else 0

    def get_grid_face_count(self, grid):
        self._check_grid(grid)
        return 0

    def get_grid_x(self, grid, x):
        self._check_grid(grid)
        x[:] = self._xy[0] if grid == 0 else self._xy[0][self._head_index]
        return x

    def get_grid_y(self, grid, y):
        self._check_grid(grid)
        y[:] = self._xy[1] if grid == 0 else self._xy[1][self._head_index]
        return y

    def get_grid_z(self, grid, z):
        raise NotImplementedError("get_grid_z: the grids are rank 2")

    def get_grid_edge_nodes(self, grid, edge_nodes):
        """Tail then head of each edge: node ``k``, then the node below it."""
        self._check_grid(grid)
        if grid == 0:
            edge_nodes[:] = self._edge_nodes
        return edge_nodes

    def get_grid_face_edges(self, grid, face_edges):
        self._check_grid(grid)
        return face_edges                       # no faces

    def get_grid_face_nodes(self, grid, face_nodes):
        self._check_grid(grid)
        return face_nodes                       # no faces

    def get_grid_nodes_per_face(self, grid, nodes_per_face):
        self._check_grid(grid)
        return nodes_per_face                   # no faces

    def get_grid_shape(self, grid, shape):
        raise NotImplementedError("get_grid_shape: the grids are unstructured")

    def get_grid_spacing(self, grid, spacing):
        raise NotImplementedError("get_grid_spacing: the grids are unstructured")

    def get_grid_origin(self, grid, origin):
        raise NotImplementedError("get_grid_origin: the grids are unstructured")


def _geometric_cell_length(network, x_bl):
    """The length of each node's cell [m] in the network's node order, from
    the network alone (for StreamPower, which has no solver that stores
    sediment): the definition of :attr:`FiniteVolumeSolver.cell_length` --
    half the distance to each neighbor, the full ghost half-cell (one spacing
    above the head) at a head, base level ``x_bl`` below the outlet, and below
    a confluence the tributaries' half gaps times their end widths plus the
    cell's own half cell times its width, over its width (the valley width
    ``B``)."""
    x = {s: np.asarray(network.get_segment_field(s, "x"), float)
         for s in network.segment_ids}
    out = []
    for s in network.segment_ids:
        xs = x[s]
        ups = sorted(network.upstream_segments(s))
        down = network.downstream_segment(s)
        x_up = x[ups[0]][-1] if ups else 2 * xs[0] - xs[1]
        x_down = x_bl if down is None else x[down][0]
        L = 0.5 * (np.r_[xs[1:], x_down] - np.r_[x_up, xs[:-1]])
        if len(ups) > 1:
            B = np.asarray(network.get_segment_field(s, "B"), float)
            above = sum(0.5 * (xs[0] - x[u][-1])
                        * float(np.asarray(network.get_segment_field(u, "B"),
                                           float)[-1]) for u in ups)
            L[0] = (above + 0.5 * (xs[1] - xs[0]) * B[0]) / B[0]
        out.append(L)
    return np.concatenate(out)


def _schematic_lanes(network, spacing):
    """A schematic y-lane for each segment: channel heads evenly spaced in
    depth-first order, each confluence at the mean of its tributaries' lanes
    (as ``fluvtree.plot._schematic_lanes``, here without matplotlib)."""
    lane, counter = {}, [0]

    def assign(seg):
        ups = sorted(network.upstream_segments(seg))
        if not ups:
            lane[seg] = counter[0] * spacing
            counter[0] += 1
        else:
            for u in ups:
                assign(u)
            lane[seg] = float(np.mean([lane[u] for u in ups]))

    for mouth in sorted(network.mouth_segments()):
        assign(mouth)
    return lane


# --------------------------------------------------------------------------- #
# Landlab
# --------------------------------------------------------------------------- #

def network_model_grid(bmi, grid=0, xy_axis_units="m"):
    """
    A Landlab ``NetworkModelGrid`` with the nodes and edges of a BMI's
    unstructured grid, built from the BMI grid functions alone (so it serves
    any BMI whose edges run downstream, tail to head, not only FluvTree's).

    Landlab sorts the nodes of a graph by their coordinates and orients its
    links by angle, so neither its numbering nor its link direction is the
    BMI's. Returns ``(grid, node, link)``: ``node[i]`` is the Landlab node of
    BMI node ``i`` and ``link[k]`` the Landlab link of BMI edge ``k``, so that::

        mg.at_node["channel_bottom__elevation"][node] = bmi.get_value(name, z)
        mg.at_link["channel_x-section_top__width"][link] = bmi.get_value(name_b, b)

    The direction of flow travels as the field ``at_node["flow__receiver_node"]``
    (the Landlab node each node drains to, itself at the outlet), taken from the
    BMI's edges and not from elevation, since a link's tail and head say nothing
    about flow. The outlet (a node that is no edge's tail) has the status
    FIXED_VALUE, every other node CORE. Where the BMI has the edge variable
    ``channel_centerline__node_spacing`` (FluvTree's own spacing along the
    river between node centers), it is written as
    ``at_link["channel_node_spacing"]``: Landlab's ``length_of_link`` is the
    straight chord between the nodes' coordinates, shorter on a winding river.
    Where it has ``channel_cell__length``, FluvTree's cell length of each node,
    that is written as ``at_node["channel_cell_length"]``, one value per node
    and no ghost nodes.

    Needs landlab; the nodes must have distinct coordinates.
    """
    from landlab import NetworkModelGrid
    n = bmi.get_grid_node_count(grid)
    x = bmi.get_grid_x(grid, np.empty(n))
    y = bmi.get_grid_y(grid, np.empty(n))
    # Landlab keeps x as given and rounds y to 6 decimals before it sorts
    key = list(zip(x.tolist(), np.round(y, 6).tolist()))
    if len(set(key)) != n:
        raise ValueError("two or more nodes share coordinates; Landlab needs "
                         "them distinct")
    ne = bmi.get_grid_edge_count(grid)
    edges = bmi.get_grid_edge_nodes(grid, np.empty(2 * ne, dtype=int)).reshape(ne, 2)
    # copies: Landlab sorts the arrays it is given in place and keeps them
    mg = NetworkModelGrid((y.copy(), x.copy()), links=edges.copy(),
                          xy_axis_units=xy_axis_units)
    index = {xy: i for i, xy in enumerate(zip(mg.x_of_node.tolist(),
                                              mg.y_of_node.tolist()))}
    node = np.array([index[xy] for xy in key], dtype=int)
    by_pair = {frozenset(p): k for k, p in enumerate(mg.nodes_at_link.tolist())}
    link = np.array([by_pair[frozenset((node[a], node[b]))] for a, b in edges],
                    dtype=int)

    receiver = np.arange(n)                  # an outlet drains to itself
    receiver[edges[:, 0]] = edges[:, 1]
    mg.add_field("flow__receiver_node", np.empty(n, dtype=int), at="node")
    mg.at_node["flow__receiver_node"][node] = node[receiver]
    status = np.full(n, mg.BC_NODE_IS_CORE, dtype=np.uint8)
    status[receiver == np.arange(n)] = mg.BC_NODE_IS_FIXED_VALUE
    at_landlab = np.empty(n, dtype=np.uint8)
    at_landlab[node] = status
    mg.status_at_node = at_landlab
    names = set(bmi.get_input_var_names()) | set(bmi.get_output_var_names())
    if "channel_centerline__node_spacing" in names:
        mg.add_field("channel_node_spacing", np.full(mg.number_of_links, np.nan),
                     at="link", units="m")
        mg.at_link["channel_node_spacing"][link] = bmi.get_value(
            "channel_centerline__node_spacing", np.empty(ne))
    if "channel_cell__length" in names:
        mg.add_field("channel_cell_length", np.empty(n), at="node", units="m")
        mg.at_node["channel_cell_length"][node] = bmi.get_value(
            "channel_cell__length", np.empty(n))
    return mg, node, link
