"""
A channel that evolves inside its valley: thalweg, floodplain, and their exchange.

The finite-volume solver (``finite_volume``) moves one elevation per cell, the valley
floor, and lets the channel take its self-formed shape at every instant. This solver
gives the channel a bed of its own. Each cell has

- a **thalweg** ``z_t`` (the channel bed, continuous along the river, which the water
  flows over), a **floodplain** ``z_f``, and a **channel width** ``b``; the bank
  height is ``H = z_f - z_t`` and the valley width ``B`` is given. The
  floodplain has relief: its ground is spread evenly from the bank top to 2 s
  above it (``floodplain_relief``, default 0.1 m; AW, 2026-12-08: "Ground above
  bank top makes sense"), so that water leaves the channel only above the bank
  top, and s is the
  vertical scale of the small-scale topography that softens the forming of a
  channel. So every cell keeps a channel, with its bank height held at
  ``H >= s`` and its width at ``b >= 20 s`` inside the solve (the relief floor,
  ``relief_floor``, default on; AW, 2026-12-08: "I believe that we found our
  answer in this relief floor"; docs/analysis-relief-floor/NOTES.md): a channel
  that fills stops at the floor, and its floodplain takes what would have filled
  it below; one that would narrow past 20 s stays at that width; none is erased
  or formed. With a flat floodplain (``floodplain_relief=0``), or the floor off,
  a cell need not have a channel (AW, 2026-11-29): one whose channel has filled,
  has become as wide as its valley, or has become as narrow as twice its bank
  height is one surface (``z_t = z_f``), and what it cannot pass on is spread
  over the valley by the whole-cell balance. A channel forms in such a cell
  where more bed material leaves it than arrives, as the smallest channel that
  does not heal there: the lowest bank at which, with the channel's own share of
  the water, some width has widening no less than narrowing, at the widest such
  width (``_nucleus``). It is cut out of the floor, and the floor raised by what
  is cut, between two steps. There is no seed channel;
- **two stores of bed material**, the channel over ``b`` and the floodplain over
  ``B - b``, each with its own sediment discharge from the closure at its own depth
  of flow. The state of a cell is that of its center, and the channel changes
  continuously from one center to the next (AW, 2026-11-28). The sediment that
  crosses the face below a cell is the transport law applied at the face (AW,
  2026-12-02; ``_face_rule = "law"``, the default since 2026-12-03) to what the
  law is a function of, carried there from three cells, the cell above, the
  cell itself and the cell below: the cell's own value and a quarter of the
  change from the cell above to the cell below (``_face_kappa = 0``), as ratios
  for the hydraulic radius and the slope, as a ratio that cannot exceed 2 for
  the widths, and as a difference for the depth of water over the floodplain
  (below a confluence, the cell below counted by the tributary's share of the
  discharge arriving there, so that two tributaries do not each see the whole
  trunk; at a head or below a confluence, where no single cell stands above,
  from the cell and the cell below alone). The rule before it, held as an
  option (``"section"``): the capacity of a section at the face with the mean
  bank height and channel width of the two cells, to which a width that
  alternates from cell to cell is invisible. The faces give the
  fluxes; the cell divides its own gain or loss of bed material, what leaves by
  the face below less what arrives (the supply at a head included), between its
  floodplain and its channel as its own section divides its transport capacity
  (``sediment_partition="capacity"``, the default; AW, 2026-11-29). A channel
  that carries more per unit width than its floodplain therefore fills faster
  than the floodplain rises, to a bank height of zero, and cuts faster. (The
  rule before it, ``"rouse"``, is held and deprecated: the two loads kept apart
  across a face, and sediment moved sideways inside a cell with the water, the
  load above the banks by the Rouse profile, ``closure.load_above``; a head's
  supply divided as the head section divides its own transport);
- **an exchange** between them: a channel that migrates sideways cuts into a
  floodplain standing ``H`` above its bed and leaves a surface built to the water
  surface of the formative flow, ``h`` above its bed. With the migration rate of
  Wickert et al. (2013, Eq. 29), ``zetadot = Xi Q_s,c / ((1 - lambda_p) b h)``, the
  volume moved from channel to floodplain per unit length and time is
  ``(1 - lambda_p) zetadot (h - H)``.

``Xi`` is the fraction of the sediment in transport that exchanges with the banks.
With ``Xi`` of order one the channel hands its gains and losses to the floodplain as
they arise: ``H -> h``, so the channel is bankfull as a result, bed and floodplain
move together over the valley width, and the model is GRLP. With ``Xi = 0`` the
channel lives inside its floodplain: it incises alone, and when it aggrades it fills
its own bed first. In a backwater the channel's sediment discharge falls, so the
exchange falls with it whatever ``Xi`` is, and the deposit stays in the channel.

The flow is a step backwater on the channel and its floodplain together (the
divided-channel method of ``fluvtree.hydraulics.CompoundChannelFlow``), here with a
channel that changes and a floodplain whose bands of relief each flow and carry
load at their own depth (a flat floodplain with ``floodplain_relief=0``). The energy equation is that of the standard step method
(``_energy_form = "step"``, the default since 2026-12-03; AW's decision of
2026-12-02): the drop of the energy line from a node to the node below is the
length of the reach times the mean of the two nodes' friction slopes, each node's
section carrying the discharge at its own friction slope. It is the equation of
HEC-RAS, and it ties every node to its neighbor. The form before it, held as an
option (``"centered"``; AW, 2026-11-28), takes energy slopes as drops of the
energy line: that of the face between two centers is the drop from the one to
the other over their distance; that of a center is the drop from the node above
it to the node below, over that distance (at a head, which has no node above, the
slope of the face below it); and every section, of a face or of a center, carries
the discharge at its slope. A center's own energy level is then in no equation
of its own, an energy line that alternates from node to node is held only
weakly, and on the sand backwater and on a gravel river at a fixed width the
solve stalled (docs/analysis-fixed-width/, docs/analysis-energy-forms/). (Two
rules tried before the centered one: the slope of a reach as the mean of
its two centers' friction slopes, with which a channel shape that alternates from
cell to cell changes nothing at any face and the solve has nothing to hold it by;
and as the friction slope of its upstream center alone, which is one-sided and
costs accuracy. docs/analysis-face-sections/.)

With a fitted friction weight (``solve_flow(friction_fit=...)``, ``_friction_fit``)
the mean is weighted towards the upper node by psi of the reach's length over
its decay length. That length is, by default, the decay length of the divided
section's own energy row, e / s with e = dE/dh and s = -dS/dh
(``_fit_length = "section"``; AW, 2026-12-08: "It sounds like 'section' is the
more physical answer. Switch to using it."): in bank the channel's linearized
backwater length ("exact" before it), over the banks the section's own, which
goes to zero, and psi to 1, where e falls to zero and below just over the bank top
of a wide floodplain. With two flows the length is "exact"
(docs/analysis-section-default/NOTES.md).

**The channel width is a state** (docs/DESIGN-evolving-channel.md, Sect. 6, after
OTTAR). It widens where the stress on the banks exceeds their threshold and narrows
by the bed load delivered to the banks,

    db/dt = W - N,
    W = 2 k_w (min(h, H) / H) max(tau_beta - tau_c, 0),      (or tapered below
                                                             the threshold:
                                                             bank_taper_exponent)
    N = k_n [q_s(tau_b) - q_s(tau_beta)] / (4 (1 - lambda_p) H),

with ``tau_b = rho g R S_f`` the bed stress from the hydraulics,
``tau_beta = tau_b / (1 + epsilon)`` the bank stress, and ``tau_c`` the closure's
critical bank stress. Where the stress is below both thresholds, as in a backwater,
the width does not change. This solver never asks the closure for its equilibrium
width or depth during a run (tests/test_dynamic_guard.py); in steady normal flow
the width law arrives near that width by itself, the nearer the faster the banks
retreat against the rate of migration.

Thalweg, floodplain, flow depth and channel width are solved together, with
backward Euler in time for the first three: a damped Newton iteration on them, in
which the width of every cell is put on its own width law at every trial state
(that law involves the cell alone). By default the width over a step is a
relaxation towards the balance of widening and narrowing (AW, 2026-11-29;
docs/note-width-relaxation; ``_width_relaxation``): from the width at the start of
the step, in 16 parts of the step, each an exponential approach to the balance at
the law's own rate at the width that part begins with. It has one value for any
step and never passes the balance. (``_width_relaxed = False``: the backward-Euler
root of the width law, the way before it, which can have three roots over a long
step.) A strip of floodplain that becomes channel, or the reverse, changes hands
at the channel's expense or to its gain, so that the bed material of the cell is
conserved.

A step is taken in parts where a solve does not converge (``_march``): the part is
halved. With the relief floor, cells with banks below s are put at the floor at
the start of a part (the bed material and the water surface kept). Without it,
a failed part may instead be cut to just short of the time forecast for a
channel to fill, and between parts channels are erased and formed (first bullet
above); the smallest channel's own share of the water is by conveyance at the
cell's present friction slope. Confluences are taken as any other faces, with
the share described above (tests/test_dynamic_confluence.py). The relief is
carried through the start, the faces, the scaled form and the two flows
(docs/analysis-floodplain-relief/NOTES.md). Set aside for later (AW,
2026-11-29), in the code and off: the blend of a channel into its floodplain
(``channel_blend``; not with the relief floor). Trials that failed were removed on 2026-12-04;
their record is docs/analysis-gravel-threshold/DIAGNOSIS.md and
docs/CHECKLIST-gravel-river.md.
"""

import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.special import hyp1f1 as _hyp1f1

from fluvtree.hydraulics import debord_conveyances, _check_floodplain_interaction
from fluvtree.solvers.finite_volume import FiniteVolumeSolver, IMPOSED_WIDTH_FIELD


_GAUSS_16 = np.polynomial.legendre.leggauss(16)    # for the floodplain's relief


def _fitted_psi(rho):
    """``psi = 1 / (1 - exp(-1 / rho)) - rho`` and ``d psi / d rho``, for
    ``rho >= 0``: the weight of the upper node in a two-node step over a reach
    ``r = 1 / rho`` decay lengths long that makes the step's decay ``exp(-r)``,
    ``(1 - r (1 - psi)) / (1 + r psi) = exp(-r)``. It is regular at ``rho = 0``
    (a reach long against its decay length): psi = 1, d psi / d rho = -1, the
    exponential and its derivatives vanishing there. By its series in ``r``
    above ``rho = 100``, and as ``1 - rho`` below ``rho = 1 / 50``, where
    ``exp(-1 / rho)`` is below 2e-22, under the rounding of 1."""
    rho = np.asarray(rho, float)
    far, near = rho > 1e2, rho < 2e-2
    rs = np.clip(rho, 2e-2, 1e2)
    r, rf = 1.0 / rs, 1.0 / np.maximum(rho, 1e2)
    e, e1 = np.exp(-r), -np.expm1(-r)
    psi = np.where(far, 0.5 + rf / 12.0 - rf ** 3 / 720.0,
                   np.where(near, 1.0 - rho, 1.0 / e1 - rs))
    dpsi = np.where(far, -rf ** 2 * (1.0 / 12.0 - rf ** 2 / 240.0),
                    np.where(near, -1.0, r * r * e / e1 ** 2 - 1.0))
    return psi, dpsi


def _fitted_pair(lam_u, S_u, lam_d, S_d, half, dry_u):
    """The fitted weight of a reach from the two ends' ``lam = h / S`` (their
    decay lengths over kappa) and friction slopes ``S``, ``half`` being kappa
    times half the reach's length:

        rho = 1 / r = lam_u lam_d / ((lam_u + lam_d) half) ,

    bounded by ``2 min(lam_u, lam_d) / half``, and zero where an end has no
    depth. Returns psi, d psi / d rho, and the factors ``c_u``, ``c_d`` of a
    change of rho: ``d rho = c_u (S_u dh_u - h_u dS_u) + c_d (S_d dh_d -
    h_d dS_d)``. Where the upper end has no discharge (``dry_u``; the lower
    then has none either, or is the trunk below a tributary with none) rho is
    zero, its limit along the flow at a vanishing discharge (lam_u falls as
    the depth, Q to the 3/5), and the factors are zero: such a reach enters
    only rows that hold depth zero. Where both lengths are zero with
    discharge (both ends at or above critical flow, the fitted length of
    ``_fit_length = "exact"``) rho is zero and the factors are taken at
    a_u = a_d = 1/2 (bounded; the lengths' own derivatives are zero there)."""
    z = ~np.asarray(dry_u, bool) & (lam_u + lam_d <= 0)
    tot = np.where(dry_u | z, 1.0, lam_u + lam_d)
    a_u = np.where(z, 0.5, lam_d / tot)             # d rho / d lam = a**2 / half
    a_d = np.where(z, 0.5, lam_u / tot)
    rho = np.where(dry_u | z, 0.0, lam_u * a_u / half)
    psi, dpsi = _fitted_psi(rho)
    c_u = np.where(dry_u, 0.0, (a_u / np.where(dry_u, 1.0, S_u)) ** 2 / half)
    c_d = np.where(dry_u, 0.0, (a_d / np.where(dry_u, 1.0, S_d)) ** 2 / half)
    return psi, dpsi, c_u, c_d


def _gauss_split(fric, lo, span, kink=None):
    """Gauss's 16-point rule of ``fric`` (a function of an array of depths
    whose first axis is the points) over (lo, lo + span), ``lo`` and ``span``
    arrays of one shape whose last axis is the nodes; split in two at the
    depth ``kink`` of each node (an array of nodes) where it lies inside, so
    that a corner of the integrand there is not integrated across (None: one
    interval, the arithmetic as it was). ``kink`` a list of such arrays:
    split at each of them that lies inside (several corners of a node; zero
    where there is none). The points of all parts are taken in one call of
    ``fric``."""
    xg, wg = _GAUSS_16
    shape = (-1,) + (1,) * np.ndim(lo)
    if kink is None or (isinstance(kink, list) and not kink):   # (no corner at any node)
        parts = [(lo, span)]
    elif isinstance(kink, list):           # several corners: each outside its interval
        end = lo + span                    # (or zero) gives a part of no length
        cuts = np.sort(np.stack([np.clip(np.broadcast_to(k, np.shape(lo)), lo, end)
                                 for k in kink]), axis=0)
        bounds = [lo] + list(cuts) + [end]
        parts = [(a, c - a) for a, c in zip(bounds[:-1], bounds[1:])]
    else:                                  # (where the corner is outside: as one interval)
        inside = (kink > lo) & (kink < lo + span)
        m = np.where(inside, kink, lo + span)
        parts = [(lo, np.where(inside, m - lo, span)), (m, np.where(inside, lo + span - m, 0.0))]
    f = fric(np.concatenate([a[None] + sp[None] * 0.5 * (xg.reshape(shape) + 1.0) for a, sp in parts]))
    total = 0
    for j, (a, sp) in enumerate(parts):
        g = 0
        for q in range(xg.size):                              # in the order of the points
            g = g + 0.5 * wg[q] * f[j * xg.size + q]
        total = total + g * sp
    return total


def _anchor_below_lowest(edges, unstable, ha):
    """Where the anchors ``ha`` of the floor lie below the lowest range of
    n < mu of their node (in a band of n > mu with every range above it), and
    the index of that range's interval (its top is ``edges[k]``), from a
    floor table's ``edges`` (nodes, edges; greatest first, zeros to fill)
    and ``unstable`` (whether n < mu below each edge). Such a band
    opens under the critical range only with a fitted weight (its friction
    term, psi -> 1, grows as the depth falls); an anchor there stands at the
    top of the range above it, as an anchor inside the range does, so that
    the floored energy of a node is one function of the depth across the
    range's lower edge whichever side its depth of the part before lay on
    (docs/analysis-floor-exact/NOTES.md: with the anchor at its own depth
    there, a departure that crossed that edge at S_Fr2_to_1.2's break on
    10-m nodes made a stationary odd-even pattern that the anchor passes
    carried 12 nodes upstream per pass)."""
    rows = np.arange(edges.shape[0])
    above = (edges > ha[:, None]).sum(axis=1)
    k = np.maximum(above - 1, 0)
    any_un = unstable.any(axis=1)
    k_low = np.where(any_un, edges.shape[1] - 1 - np.argmax(unstable[:, ::-1], axis=1), 0)
    low = (above > 0) & any_un & ~unstable[rows, k] & (k > k_low)
    return low, k_low


def _wet_bands(over, rel):
    """The floodplain's bands for the mean of a function of their depths: with
    the ground spread evenly from the bank top to ``2 rel`` above it and the
    water ``over`` above the bank top (an array), the band at x in [-1, 1]
    lies ``rel (1 + x)`` above the bank top and is ``over - rel (1 + x)``
    deep, and the wet ones are those with x < over / rel - 1: none below the
    bank top (AW, 2026-12-08). Returns the depths ``d`` and the
    weights ``w`` of 16 Gauss points over the wet part alone (arrays of
    (16, nodes)), so that the mean over all the bands of f(depth), the dry
    ones counting zero, is ``sum(w f(d))`` for any f with f(0) = 0. Where no
    band is wet the weights are zero and the depths one (a placeholder).
    Taken over the wet part, the integrand has no corner inside the interval:
    16 points over the whole range missed the mean by up to a third in the
    first centimeter of water (docs/analysis-floodplain-relief/NOTES.md)."""
    xg, wg = _GAUSS_16
    xw = np.clip(over / rel - 1.0, -1.0, 1.0)           # the edge of the water
    half = 0.5 * (xw + 1.0)
    x = -1.0 + half[None, :] * (xg[:, None] + 1.0)
    d = over[None, :] - rel * (1.0 + x)
    wet = (half > 0)[None, :] & (d > 0)
    return np.where(wet, d, 1.0), np.where(wet, 0.5 * half[None, :] * wg[:, None], 0.0)


def _wet_bands_exponential(over, rel):
    """The bands of :func:`_wet_bands` for the exponential shape
    (``_floodplain_shape = "exponential"``): the ground's height e above its
    lowest point (the bank top, AW, 2026-12-08) has the density exp(-e / rel)
    / rel, and the band at e is ``over - e`` deep, wet for e < xs = over.
    Six pieces of 16 Gauss points each, cut at e = 0.5, 1, 2, 4 and 8 rel
    (each cut at most xs), so that the points follow the density where it is
    large; the water's edge is an end of a piece. A transport law's own
    corner (its threshold) inside a piece is not resolved: with the tapered
    Wong-Parker law (D 0.03 m, slope 0.005, relief 0.2 m) the load is within
    7.8e-6 of an adaptive quadrature at 300 depths (two pieces: 3.3e-4;
    docs/analysis-exchange-relief/NOTES.md). Returns depths and weights
    (arrays of (96, nodes)) as :func:`_wet_bands` does."""
    xg, wg = _GAUSS_16
    xs = np.maximum(over, 0.0)
    edges = [np.zeros_like(xs)] + [np.minimum(xs, k * rel) for k in (0.5, 1, 2, 4, 8)] + [xs]
    ds, ws = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        half = 0.5 * (hi - lo)
        e = lo[None, :] + half[None, :] * (xg[:, None] + 1.0)
        d = xs[None, :] - e
        wt = half[None, :] * wg[:, None] * np.exp(-e / rel) / rel
        wet = (half > 0)[None, :] & (d > 0)
        ds.append(np.where(wet, d, 1.0))
        ws.append(np.where(wet, wt, 0.0))
    return np.concatenate(ds), np.concatenate(ws)


def _flowing(dry, value, limit):
    """``value``, with ``limit`` in its place where there is no discharge:
    ``dry`` marks those nodes (None where every node has discharge)."""
    return value if dry is None else np.where(dry, limit, value)


class _Fwd:
    """A value with its derivatives in a few unknowns (forward differentiation,
    exact to round-off): ``v`` of shape (m,), ``d`` of shape (k, m), one row per
    unknown. Used for the lateral exchange's terms of the two-flow rows
    (:meth:`EvolvingChannelSolver._exchange_two`), each a function of the two
    ends of a reach, (h, sigma) above and (h, sigma) below."""

    __slots__ = ("v", "d")
    __array_ufunc__ = None             # an array on the left defers to these operators

    def __init__(self, v, d):
        self.v, self.d = np.asarray(v, float), np.asarray(d, float)

    @classmethod
    def node(cls, v, dv, slots, k=4):
        """A quantity of one end of each reach: its value ``v`` and its
        derivatives ``dv`` (a pair, in h and sigma) placed in rows ``slots``."""
        d = np.zeros((k, np.size(v)))
        for s, x in zip(slots, dv):
            d[s] = x
        return cls(v, d)

    @staticmethod
    def _of(x, like):
        return x if isinstance(x, _Fwd) else _Fwd(np.broadcast_to(np.asarray(x, float),
                                                                  like.v.shape),
                                                  np.zeros_like(like.d))

    def __add__(self, o):
        o = _Fwd._of(o, self)
        return _Fwd(self.v + o.v, self.d + o.d)

    __radd__ = __add__

    def __sub__(self, o):
        o = _Fwd._of(o, self)
        return _Fwd(self.v - o.v, self.d - o.d)

    def __rsub__(self, o):
        return _Fwd._of(o, self) - self

    def __neg__(self):
        return _Fwd(-self.v, -self.d)

    def __mul__(self, o):
        o = _Fwd._of(o, self)
        return _Fwd(self.v * o.v, self.d * o.v + self.v * o.d)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = _Fwd._of(o, self)
        return _Fwd(self.v / o.v, (self.d * o.v - self.v * o.d) / o.v ** 2)

    def __rtruediv__(self, o):
        return _Fwd._of(o, self) / self

    def power(self, a):
        """self**a, for a value that is positive (or zero with a > 1)."""
        return _Fwd(self.v ** a, a * self.v ** (a - 1.0) * self.d)

    def where(self, cond, other=0.0):
        """self where ``cond``, else ``other`` (its value and derivatives)."""
        o = _Fwd._of(other, self)
        return _Fwd(np.where(cond, self.v, o.v), np.where(cond, self.d, o.d))


class ChannelFilledError(RuntimeError):
    """A held channel (``width="fixed"``) has filled with bed material to the
    level of its floodplain, or is filling where the solve has stopped
    converging: a known limit of the held-width channel with one grain size.
    The state on the network is that of the moment it filled, or of the last
    part that converged."""


class SupercriticalJunctionWarning(UserWarning):
    """A tributary arrives supercritical at a trunk that is supercritical at
    its first node. The trunk's first node is set by the reach below it, as
    every node is; nothing lets the arriving flow set it, as it does in such
    a junction. A known limit (docs/analysis-section-below/NOTES.md): the
    depth of that one node may be off (by 30 % in the case measured there),
    and the trunk recovers within a few tens of meters."""


class StepStalledError(RuntimeError):
    """A step has been taken in ``max_parts`` parts and is not done. The state
    on the network is that of the last part."""


def _band_min(a, f, eps):
    """min(a, f) rounded over a band ``eps`` in a - f by a quadratic that is
    continuous in value and slope and exact outside the band (the relief floor,
    ``_relief_floor``): f where a - f >= eps, a where f - a >= eps. Returns the
    value and its derivative with respect to ``a`` (that with respect to ``f``
    is one less it). The root inside the band has a = (u - eps)^2 / (4 eps)
    >= 0, u = f - a, so a = 0 is never passed below."""
    u = a - f
    blend = 0.5 * (a + f) - (u * u + eps * eps) / (4.0 * eps)
    value = np.where(u >= eps, f, np.where(u <= -eps, a, blend))
    da = np.where(u >= eps, 0.0, np.where(u <= -eps, 1.0, 0.5 - u / (2.0 * eps)))
    return value, da


def _band_max(x, r, eps):
    """max(x, r) rounded over a band ``eps`` in x - r as :func:`_band_min`:
    x where x - r >= eps, r where r - x >= eps."""
    u = x - r
    blend = 0.5 * (x + r) + (u * u + eps * eps) / (4.0 * eps)
    return np.where(u >= eps, x, np.where(u <= -eps, r, blend))


def _state_field(name, kind=float, optional=False):
    """A property of the solver that is the segment field ``name`` of its
    network: read as one array over the solver's nodes, written back segment
    by segment. ``optional``: None where the network does not carry it yet."""
    def get(self):
        try:
            parts = [self.network.get_segment_field(s, name) for s in self._segs]
        except KeyError:
            if optional:
                return None
            raise AttributeError("the network does not carry the field %r" % name) from None
        out = np.concatenate([np.asarray(p, kind) for p in parts])
        out.flags.writeable = False
        return out

    def put(self, values):
        values = np.asarray(values, kind)
        for si, seg in enumerate(self._segs):
            sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
            self.network.set_segment_field(seg, name, values[sl].copy())

    return property(get, put)


class EvolvingChannelSolver(FiniteVolumeSolver):
    """
    Thalweg and floodplain as two stores of bed material, with an exchange by lateral
    migration, on a channel-and-floodplain step backwater.

    Parameters
    ----------
    network, closure, intermittency, sinuosity
        As for :class:`~fluvtree.solvers.base.LongProfileSolver`. The network's ``z``
        is the floodplain (valley-floor) elevation; ``z_bl`` is that elevation at
        base level, and the thalweg there lies one bank height (the last cell's)
        below it. The closure must supply the hooks of the hydraulic-radius form
        (``_resistance_coefficient``, ``_unit_sediment_discharge``).
    Xi : float
        Fraction of the sediment in transport that exchanges with the banks: the
        ratio of channel mobility to sediment flux of Wickert et al. (2013, Eq. 29).
        Required; it has no default. ``0`` gives a channel that lives inside its
        floodplain, and values of order one give GRLP. Measured values (their
        Table 2; laboratory systems, noncohesive sediment):

        ==========================================  ============
        system                                      Xi
        ==========================================  ============
        braided, unvegetated (BV-1)                 1.02
        braided, then vegetated (BV-2)              0.39
        delta, steady or slowly changing base       0.11 to 0.25
        level (XES02, five stages)
        delta, subcritical flow (DB03-2)            0.22
        delta, supercritical flow (DB03-1)          0.06
        ==========================================  ============

        A noncohesive braided river is therefore near 1. Vegetation and cohesive
        banks lower it; no field values are given there.
    k_w : float
        Widening coefficient [m/(Pa s)]: bank retreat per unit of bank stress in
        excess of the closure's critical bank stress (docs/NOTE-widening-coefficient.md).
        Required with ``width="dynamic"``; it has no default. Near its equilibrium
        the width relaxes with the time ``b / (1.2 k_w tau_c)``.
    width : "dynamic" or "fixed", optional
        ``"dynamic"`` (default): the channel width is a state, on the width law
        below. ``"fixed"`` (AW, 2026-12-03): the channel width of every node is
        declared in the segment field ``b_engineered`` (required on every
        segment) and held for the whole run. The banks then neither retreat nor
        build (``k_w``, ``k_n`` and ``bank_taper_exponent`` must not be given),
        and no channel is erased or formed: every cell holds its channel. The
        initial channel is in normal flow at that width on the initial bed,
        bankfull, or with the bed of the segment field ``thalweg``. The
        exchange with the floodplain (``Xi``) acts as in the dynamic model.
        Not written for the relief floor: pass ``floodplain_relief=0`` (or
        ``relief_floor=False``).
    bank_taper_exponent : float, optional
        Default (``None``): the banks do not retreat at or below their critical
        stress. With an exponent ``p > 1`` the excess bank stress, in place of
        ``max(tau_beta - tau_c, 0)``, is ``tau_beta - tau_c`` above a join and
        ``(tau_j - tau_c) (tau_beta / tau_j)**p`` below it, with the join where the
        two have the same value and slope, ``tau_j = tau_c p / (p - 1)``: the
        banks then retreat at every stress above zero, ever more slowly. ``p = 6``
        puts the join at ``1.2 tau_c`` and is the tail of the tapered gravel
        transport law (``W*`` as the stress to the 7.5, the load to the 9) to the
        power 2/3, as the excess stress is to Wong and Parker's load. With a
        taper, very fast banks no longer hold the channel at its bank threshold
        (the near-threshold channel of GRLP): the width is where widening and
        narrowing balance.
    sediment_partition : "capacity" or "rouse", optional
        How bed material is divided between the channel and the floodplain of a
        cell. ``"capacity"`` (default; AW, 2026-11-29): the faces pass the sum of
        the two loads, and the cell divides its own gain or loss of bed material,
        what leaves less what arrives, between its floodplain and its channel as
        its own section divides its transport capacity. ``"rouse"``: held, and
        deprecated for the moment (AW, 2026-11-29). Across a face the channel's
        load stays in the channel and the floodplain's on the floodplain, and
        inside a cell sediment moves sideways with the water (the load above the
        banks by the Rouse profile); a supply at a head is divided as the head
        section divides its own transport.
    channel_blend : bool, optional
        Default ``False``. ``True`` (AW, 2026-11-29; a trial he set aside the same
        day and kept as an option): a channel blends into its floodplain. The bank
        that the bank laws see is the mean height of the floodplain above the
        channel's bed; widening and narrowing act in the measure ``chi`` in which
        the channel carries more bed material per unit width than its floodplain
        does in the mean; and a channel is removed where ``chi`` has come to zero
        (below 0.01). Not written for the relief floor: pass
        ``floodplain_relief=0`` (or ``relief_floor=False``).
    k_n : float, optional
        Narrowing coefficient: the fraction of the sideways bed-load flux reaching
        a bank that stays there (OTTAR). Default: ``8 Xi``, so that one coefficient
        serves exchange, migration and narrowing
        (docs/NOTE-narrowing-and-exchange.md).
    water_level : float or "normal", optional
        The water surface at base level, the downstream boundary of the flow: an
        elevation [m], or ``"normal"`` for normal flow at the outlet (no
        backwater from below). It is the network's: the field
        ``water_surface_bl`` of the outlet node, set by
        ``network.set_water_surface_bl(elevation)`` or
        ``network.set_normal_flow_bl()`` and read at every solve, so that it
        may change during a run. Given here, it is written to the network.
        It has no default: where neither gives it, the solver refuses.
    floodplain_manning_n : float, optional
        Manning's roughness of the floodplain (default: the channel's resistance).
    stability_floor : float, optional
        The margin of the floor on the step's stability quantity
        (docs/note-stability-limit; 0.1 in the tests): the flow solve is then
        well posed through and above critical flow. A node whose depth lay
        in none of the floor's ranges at the solve before has its energy
        untouched (the floor's offset is zero at that depth). With
        ``flow_parts="two"`` each part's energy row has a floor of its own,
        on that part's stability quantity with its discharge held
        (:meth:`_floor_two`). Default: none.
    friction_fit : float, optional
        ``kappa`` of the fitted friction weight (10 / 3: Manning's friction in
        a wide channel): the weight of the upper node's friction slope in each
        reach follows the reach's length over the decay length of the
        section's energy row (``_fit_length = "section"``), which keeps cells
        longer than the backwater accurate. Default: the mean of
        the two friction slopes.
    resume : bool, optional
        ``False`` (default): the channel is set up on the network's valley floor
        ``z`` (normal flow on it; the thalweg of the segment field ``thalweg``
        where one is given; the width of the width law's own balance, or the
        imposed one). ``True``: the state that the network carries is taken as
        it is (``z``, ``thalweg``, ``b``, ``h``, and ``no_channel``,
        ``cut_without_channel`` and ``Q_of_h`` where present): a run is taken up
        where another solver, or a file, left it. ``Q_of_h`` [m3/s] is the
        discharge that the depth ``h`` belongs to, written with it; where the
        network's discharge is another, a step starts from the depth moved
        with the discharge as normal flow's is. Without it the depth is taken
        as the present discharge's.
    floodplain_interaction : None or "debord", optional
        ``"debord"``: the Debord formula for the drag of the floodplain flow on
        the channel flow (:func:`fluvtree.hydraulics.debord_conveyances`). The
        boundary stress of the channel and of the floodplain, which move the
        sediment and the banks, are then each that of the part's own mean
        velocity, ``rho C_f u**2``. Default: none (the divided-channel method,
        in which that stress is ``rho g R S_f`` for both).
    junction : "energy" or "level", optional
        How the last node of a tributary is tied to the trunk's first node
        by the standard step of the reach between them (``_energy_form``
        "step" only). ``"energy"`` (default): the lower end of that reach is
        the trunk's first node itself, its specific energy and friction slope
        those of the trunk's section, discharge and width. ``"level"``: each
        tributary takes the water surface at the junction as its base level,
        as the outlet node takes a water level given at base level. The lower
        end of its last reach is then a section at the trunk's first node
        with the tributary's own geometry and discharge (the channel width,
        bank height, valley width and discharge of its last node) on the
        trunk's thalweg, under the trunk's water surface, which it feels as
        the outlet node feels a water level given at base level
        (``froude_fade_width``): at the trunk node's depth where that is on its
        subcritical branch, and below it as a control at its critical
        depth. With ``stability_floor`` its specific energy is lowered by the
        tributary node's own floor at its depth, and with ``friction_fit``
        the reach's weight is formed from the tributary node and that
        section. The trunk's first node keeps its own row, and the sediment
        faces are the same under either rule. Where the tributaries and the
        trunk have one unit discharge and one section per unit width, and
        the trunk is subcritical at its first node, the two rules are one.
        With ``flow_parts="two"`` the tributary's last reach has the
        channel's row alone, that section's discharge split as the divided
        channel splits it, the channel feeling the level with its own
        discharge, and the trunk's first node is a head of the split (one
        friction slope in both parts): the two rules are then one on such
        tributaries in normal flow (docs/analysis-two-flow-level-scaled).
    hydraulics_form : "plain" or "scaled", optional
        How the hydraulics of a section are written (AW, 2026-12-05).
        ``"plain"`` (default): in the depth ``h`` and the discharge ``Q``,
        the friction slope ``(Q / K_t)**2`` and the velocity ``Q / A``.
        ``"scaled"``: in the scaled depth ``eta = h / h_ref`` and the
        reference depth ``h_ref = (Q / (K b))**(3/5)``, the normal depth of
        a wide channel of the section's width at a friction slope of one,
        so that the discharge cancels out of every ratio before anything is
        evaluated: the friction slope ``eta**(-10/3) / kappa**2``, the
        velocity ``K h_ref**(2/3) / (eta (1 + a_f))``, the velocity head
        ``h_ref alpha Fr_ref**2 / (2 eta**2 (1 + a_f)**2)`` with
        ``Fr_ref**2 = K**2 h_ref**(1/3) / g``, ``kappa`` and ``a_f`` the
        conveyance and area of the section over those of its channel taken
        wide (each tending to its wide value, 1 and 0, as the depth falls),
        and likewise the depth at a face, the critical depth and the
        weight of the fitted friction (``h / S``). For a discharge above
        zero the two forms are the same hydraulics and agree to rounding;
        where there is none, ``h_ref = 0`` and every one of these is finite
        as it stands (docs/analysis-scaled-depth/NOTES-analytical-form.md).
    froude_fade_width : float, optional
        How a water level offered from below is felt by the section at the
        lower end of a reach that ends on it (a water level given at base
        level; with ``junction="level"``, the trunk's water surface below a
        tributary): by the Froude number of that section at the level
        (docs/note-froude-fade). With E the section's specific energy and
        x = dE/dh (1 - Fr**2 in a rectangular channel), the energy head felt
        is E(h_L) - integral of (w(x) - x) dh from h_L up through the range
        of depth that holds it (up to the first depth with x >= delta), h_L
        the depth that the level gives the section, so that its sensitivity
        to the level is w(x). ``0`` (default): w = max(x, 0), felt in full on the
        subcritical branch and not at all below it, where the section is a
        control at its critical depth (E(h_c) in a rectangular channel). A
        width ``delta`` in (0, 1): w = (x + delta)**2 / (4 delta) inside the
        band |x| < delta and as at zero outside it, the mean of the rule at
        zero over local values of x spread evenly over x +- delta. The
        section's friction slope is taken at the depth h_L + the integral of
        (1 - dw/dx) dh over the same range (max(h_L, h_c) in a rectangular
        channel at zero). A section with a second range above its banks (a
        floodplain flowing fast and shallow) feels a level offered at the
        foot of that range with a step (docs/analysis-section-below).
    max_parts : int or None, optional
        The most parts that one step may be taken in (a step is cut into
        shorter parts where its solve does not converge at its whole length).
        A step that has taken this many and is not done stops with
        :class:`StepStalledError`, which says how far it came. Default 100:
        of the 1,711 steps of the test suite (2026-12-06) 96 % take one part
        and the most is 18, so a step at the limit costs a hundred of the
        usual ones. ``None``: no limit; a step may then go on in very many
        short parts without an error.
    floodplain_relief : float, optional
        Relief of the floodplain, s [m]: its elevations spread evenly from
        the bank top to 2 s above it (the mean s above the bank top; AW,
        2026-12-08: "Ground above bank top makes sense"), each band flowing
        and carrying load at its own depth, so that water leaves the channel
        only above the bank top (docs/analysis-floodplain-relief/NOTES.md;
        docs/analysis-relief-floor/NOTES.md, P8 and P9).
        It removes the false control that a flat floodplain makes at bank
        top, and it is the vertical scale of the relief floor
        (``relief_floor``). Default 0.1 m (AW, 2026-12-08: "Let's default to
        0.1 m floodplain elevation variability."). ``0``: a flat floodplain
        and no floor, the model as it was before the floor. Not written for
        the stability floor per part (``flow_parts="two"`` with
        ``stability_floor``): there, pass ``floodplain_relief=0``.
    relief_floor : bool, optional
        Default ``True`` (AW, 2026-12-08: "I believe that we found our answer
        in this relief floor"; docs/analysis-relief-floor/NOTES.md): small-scale
        topography softens the forming of a channel, and its vertical scale is
        the floodplain's relief s. With s > 0 no cell is ever without a
        channel: the bank height is held at ``H >= s`` and the width at
        ``b >= 20 s`` (AW: "None of these decisions seems particularly
        meaningful, so as a default, which is arbitrary but intentionally so,
        have the width be 20 times the depth."), both inside the solve, and
        no channel is erased or formed. With s = 0 it does nothing. ``False``
        with s > 0: the relief alone, with channels that fill, are erased and
        form as on a flat floodplain. The floor is not written for
        ``width="fixed"`` nor for ``channel_blend``, and refuses a valley
        narrower than about 20 s; for these pass ``floodplain_relief=0`` (or
        ``relief_floor=False``).

    The initial channel is at the equilibrium of the width law (``W = N``) for normal
    flow on the initial bed, and bankfull; the optional segment field ``thalweg``
    gives the channel bed instead. If the width law has no equilibrium there wider
    than twice its depth (the banks cannot retreat as fast as ``k_n`` builds them),
    the solver refuses to start, and says what ``k_w`` or ``k_n`` would have to be.
    Widening and narrowing act for the fraction of time ``intermittency``. With the
    relief floor (the default) every cell keeps a channel, with banks at least s high
    and at least 20 s wide. Without it (``floodplain_relief=0`` or
    ``relief_floor=False``) a cell may have no channel: it then has ``thalweg`` equal
    to ``z`` and a ``bank_height`` of zero, and its ``b`` is a label and not a
    channel's width. After each :meth:`evolve` the
    fields ``z`` (floodplain),
    ``thalweg``, ``b``, ``bank_height``, ``h``, ``water_surface``, ``overbank`` and
    ``Q_s_channel`` are written to the network.

    The discharge ``Q``, the valley width ``B`` and the heads are read from the
    network before every step. A node may carry no discharge (a tributary
    switched off): there every quantity of its section takes its limit as the
    discharge falls to zero (no velocity, friction slope, transport or
    exchange, and no change of the width), its energy equation is that limit,
    depth zero with the water surface at the bed, and so its bed, floodplain
    and width do not change. That is the outcome of the equations at no
    discharge, and a very small discharge gives the same beds. Where water
    returns to such a node, the flow's iteration starts there from the
    critical depth of its channel. Water flowing into a node that has none is
    not a state of steady flow, and is an error. The initial channel needs
    discharge everywhere (or ``resume=True``).
    """

    # The state lives on the network, as segment fields; the solver keeps none
    # of it. These names read the fields (all segments, in the solver's node
    # order; the arrays cannot be written in place) and write them.
    z_f = _state_field("z")                              # floodplain elevation [m]
    z_t = _state_field("thalweg")                        # thalweg elevation [m]
    b = _state_field("b")                                # channel width [m]
    h = _state_field("h")                                # flow depth over the thalweg [m]
    _closed = _state_field("no_channel", bool, optional=True)     # cells with no channel
    _cut = _state_field("cut_without_channel", optional=True)     # lowering of a cell with none so far [m]
    _Q_h = _state_field("Q_of_h", optional=True)         # the discharge that the depth belongs to [m3/s]

    @property
    def water_level(self):
        """The water surface at base level, as the network carries it on its
        outlet node (``water_surface_bl``): an elevation [m], or "normal"."""
        try:
            return self.network.get_node_field(self._outlet_node, "water_surface_bl")
        except KeyError:
            raise ValueError(
                "the water surface at base level is not given, and the flow needs "
                "it as its downstream boundary. To fix this, do one of two things "
                "on the network before the solver is built: (1) ask for normal "
                "flow at the outlet, network.set_normal_flow_bl(); or (2) "
                "prescribe base level, its bed elevation with "
                "network.set_z_bl(z) and its water-surface elevation with "
                "network.set_water_surface_bl(elevation). (The argument "
                "water_level, an elevation or 'normal', does the same.)") from None

    def __init__(self, network, closure, Xi, k_w=None, k_n=None, water_level=None,
                 intermittency=1.0, sinuosity=1.0, floodplain_manning_n=None,
                 floodplain_interaction=None, bank_taper_exponent=None,
                 sediment_partition="capacity", channel_blend=False, g=9.805,
                 width="dynamic", resume=False, stability_floor=None,
                 friction_fit=None, junction="energy", hydraulics_form="plain",
                 froude_fade_width=0.0, max_parts=100, flow_parts="divided",
                 floodplain_relief=0.1, relief_floor=True):
        super().__init__(network, closure, intermittency, sinuosity,
                         valley_confined=True)
        if not Xi >= 0:
            raise ValueError("Xi must be zero or positive")
        if width not in ("dynamic", "fixed"):
            raise ValueError('width must be "dynamic" or "fixed"')
        self.width = width
        if width == "fixed":
            if k_w is not None or k_n is not None or bank_taper_exponent is not None:
                raise ValueError(
                    'with width="fixed" the banks neither retreat nor build: k_w, '
                    "k_n and bank_taper_exponent have no meaning and must not be "
                    "given")
            k_w = k_n = 0.0
        elif k_w is None:
            raise TypeError('k_w is required with width="dynamic"; it has no default')
        if not k_w >= 0:
            raise ValueError("k_w must be zero or positive")
        self.Xi = float(Xi)
        self.k_w = float(k_w)
        self.k_n = 8.0 * self.Xi if k_n is None else float(k_n)
        if not self.k_n >= 0:
            raise ValueError("k_n must be zero or positive")
        self._tau_c = float(closure.critical_bank_stress())
        if bank_taper_exponent is not None and not bank_taper_exponent > 1:
            raise ValueError("bank_taper_exponent must exceed 1")
        self.bank_taper_exponent = bank_taper_exponent
        if sediment_partition not in ("rouse", "capacity"):
            raise ValueError('sediment_partition must be "rouse" or "capacity"')
        self.sediment_partition = sediment_partition
        self.channel_blend = bool(channel_blend)
        if water_level is not None:            # given here: written to the network
            if isinstance(water_level, str):
                if water_level != "normal":
                    raise ValueError("water_level must be an elevation or 'normal'")
                network.set_normal_flow_bl()
            else:
                network.set_water_surface_bl(water_level)
        self.water_level                       # it must be given, here or on the network
        self.g = float(g)
        if junction not in ("energy", "level"):
            raise ValueError('junction must be "energy" or "level"')
        self.junction = junction
        if hydraulics_form not in ("plain", "scaled"):
            raise ValueError('hydraulics_form must be "plain" or "scaled"')
        self.hydraulics_form = hydraulics_form
        if not 0.0 <= froude_fade_width < 1.0:
            raise ValueError("froude_fade_width must be zero or more and less than one")
        self.froude_fade_width = float(froude_fade_width)
        if max_parts is not None and int(max_parts) < 1:
            raise ValueError("max_parts must be one or more, or None for no limit")
        self.max_parts = None if max_parts is None else int(max_parts)
        if flow_parts not in ("divided", "two"):
            raise ValueError('flow_parts must be "divided" or "two"')
        self.flow_parts = flow_parts
        self._sig = None                       # sigma of the last solve (``flow_parts="two"``)
        self._sig_now = None                   # sigma of the trial state of a solve
        self._fade_kept = {}
        self._from_reach()
        self._sources = self._read_sources()
        self._K = closure._resistance_coefficient()
        self._Kfp = (self._K if floodplain_manning_n is None
                     else 1.0 / floodplain_manning_n)
        # Relief of the floodplain (docs/analysis-doublemanning-irregularity,
        # docs/analysis-floodplain-relief): its elevations spread evenly from
        # the bank top to 2 s [m] above it (``_bands``); 0: a flat floodplain.
        if not floodplain_relief >= 0:
            raise ValueError("floodplain_relief must be zero or positive")
        self._floodplain_relief = float(floodplain_relief)
        # The relief floor (AW, 2026-12-08; docs/analysis-relief-floor/NOTES.md):
        # small-scale topography softens the forming of a channel, and its
        # vertical scale is the floodplain's relief s. With ``_relief_floor``
        # and s > 0 (``_floor_on``), no cell is without a channel: the bank
        # height is held at H >= s and the width at b >= ``_relief_floor_width``,
        # both inside the solve (the floodplain's row is min(H - s, F), F its
        # balance; the width a smooth max with the floor in ``_width``), each
        # rounded over a band of ``_relief_floor_band`` times its floor and exact
        # outside it. Cells with none, or with H < s, are put at the floor at the
        # start of a part, the bed material and the water surface kept; no
        # channel is erased or formed. With s = 0, or the floor off, the code is
        # that of the flat floodplain before the floor, to the bit.
        self._relief_floor = bool(relief_floor)
        # The width floor b_r [m]; None: 20 s. AW, 2026-12-08: "None of these
        # decisions seems particularly meaningful, so as a default, which is
        # arbitrary but intentionally so, have the width be 20 times the depth."
        # And: "Note that these decisions in general will break down when the
        # valleys are extremely narrow. The valleys. However, this might not be
        # so important because it's probably relatively straightforward to create
        # deep enough flow in a very narrow valley. In this case, it would be 1
        # meter." No cap is put on b_r: where it reaches 0.99 of a node's valley
        # the floor refuses to act (``_floor_width``, ValueError); the treatment
        # of such valleys is AW's.
        self._relief_floor_width = None
        self._relief_floor_band = 0.01
        if self._floor_on():
            self._check_floor(width, self.channel_blend, flow_parts, stability_floor)
        # Which cells are closed (no channel: one surface, bank height zero) is decided
        # between steps and held through each solve (``_march``; AW, 2026-11-29),
        # and a step that meets a closing ends at the time forecast for it.
        # ``_closed`` is that state and ``_closed_fixed`` what a solve uses.
        self._closed_fixed = None
        self._part = None
        # There is no seed (AW, 2026-11-29). A cell with no channel is one surface.
        # A channel is erased when it has filled, when it is as wide as its valley,
        # or when it is as narrow as twice its bank height; one forms where a cell
        # with none is cutting down, as the smallest channel that does not heal
        # there (``_nucleus``). ``last_births`` and ``last_erased`` count these in
        # the last call of ``evolve``'s step.
        self.last_births = 0
        self.last_erased = 0
        # After a channel is cut or erased between two parts of a step, the flow
        # is solved alone on the new bed (``_flow_only``), so that the next solve
        # starts from depths that carry the discharge (AW, 2026-11-30). False:
        # the water surface is only kept where it was, which is a first guess
        # that the next solve corrects; it is also what is kept where the
        # flow-only solve does not converge.
        self._flow_after_edit = True
        self.last_flow_solves = 0
        self.last_supercritical = 0
        # a channel is gone where chi, the measure in which it out-carries its
        # floodplain per unit width (``_section``), is below this (chi comes to
        # zero only in the limit)
        self._chi_gone = 0.01
        # A trial, off (docs/analysis-bed-odd-even/NOTES.md, round 3): a part of
        # the march may not carry the water of any node with a channel across
        # its bank top, by more than ``_bank_top_band`` [m] either way; where it
        # does it is taken again, ending at the crossing (``_bank_top_crossing``).
        self._cut_at_bank_top = False
        self._bank_top_band = 1e-3
        self.last_bank_cuts = 0
        # A trial, off (docs/analysis-bed-change-cap/NOTES.md): a part of the march
        # may not change any node's bed by more than ``_bed_cap``, measured by
        # ``_bed_cap_form`` (``_bed_change_measure``); where it does it is taken
        # again, at the length that the part's own change, taken as linear in
        # time, says meets the cap, and the next part grows no further than that
        # forecast allows. No part is cut below ``_bed_cap_least`` of the step:
        # a part that long is accepted as it is (the guard against chatter).
        self._bed_cap = None
        self._bed_cap_form = "depth"
        self._bed_cap_least = 2.0 ** -10
        self.last_bed_cuts = 0
        self._fill_rate = None
        self._net_accepted = None
        # A trial (AW, 2026-11-29): the width over a step as a relaxation towards
        # the balance of widening and narrowing (``_width_relaxation``).
        self._width_relaxed = True
        # the parts of a step in which the relaxation of the width is taken
        # (``_width_relaxation``)
        self._width_relax_parts = 16
        # the cell-points (cells times trial widths) of one call of the width's
        # rate in ``_width_relaxation``: a speed setting alone (the answer is
        # the same at any value; docs/analysis-width-speed)
        self._width_batch_cells = 1024
        # the margin of the floor on the step's stability quantity (see
        # _floor_table); None: no floor
        self._energy_floor = stability_floor
        # Where the floor's offset D is zero (AW, 2026-12-05;
        # docs/analysis-floor-mobile-bed/NOTES.md). "last": at the node's depth
        # of the part before (``_floor_anchor``, a constant of the node through
        # a solve; at the top of its range where that depth lies in a range of
        # n < mu), so that the energy of a node outside every such range is
        # the one without the floor, whatever its flow. None: above every
        # range, the older rule, under which flow below a range carries that
        # range's D and unlike neighbors do not cancel it.
        self._floor_anchor_rule = "last"
        # With "last": an anchor below the lowest range of n < mu (a band of
        # n > mu that the fitted weight's friction term opens under the
        # critical range) stands at the top of that range, as one inside it
        # does (docs/analysis-floor-exact/NOTES.md; a proposal for AW).
        # False: at its own depth, the rule as it was.
        self._floor_anchor_low = True
        # trial, off: the avulsion reset as a rate (``_section``)
        self._reset_rate = False
        self._agg_rate = None
        self._floor_anchor = None
        # The exchange between channel and floodplain is taken over the step as
        # the relaxation it is (AW, 2026-11-29); False: as its end-of-step rate
        # times the step, the older way, which at a large Xi or a long step makes
        # the floodplain's residual enormous at trial states.
        self._exchange_relaxed = True
        # The energy equation of a node (``_energy_atoms``; trials of 2026-12-02,
        # docs/analysis-solver-literature/; "step" the default since 2026-12-03,
        # "centered" before it): "centered", the drop of the
        # energy line from the node above to the node below is the node's
        # friction slope times that distance; "step", the standard step, the
        # drop from a node to the node below is the reach's length times the
        # mean of their two friction slopes (``_friction_weight`` on the upper
        # one).
        self._energy_form = "step"
        self._friction_weight = 0.5
        # A trial (2026-12-03, docs/analysis-partial-inertia/): the weight set
        # reach by reach from the reach's length against the backwater length
        # of its two nodes (``_fitted_weight``); the number is kappa there
        # (10 / 3: Manning's friction in a wide channel). None: the weight above.
        self._friction_fit = friction_fit
        self._face_fit = True
        # With the fitted weight, whether the reach from the outlet node to a
        # water level given at base level is a reach like the others
        # (``_fitted_outlet``; second order for the flow). False: it takes the
        # node's own friction slope, as without the fitted weight. On a mobile
        # bed True needs the face below the outlet node to follow, which is
        # not built: the bed is then first order in the cell
        # (docs/analysis-fixed-channel/sand_outlet_refinement_output.txt).
        self._outlet_fit = False
        # The sediment that crosses a face (``_faces``; "law", described below
        # with ``_face_ratio``, is the default since 2026-12-03): "section", the
        # rule before it, the capacity
        # of a section at the face with the geometry of its two cells weighted
        # ``_face_upwind`` on the upper one (0.5: their mean) at the energy
        # slope between the two centers; "centers", the capacities of the two
        # cells' own sections weighted the same way (Parker's upwinding
        # coefficient a_u; 1: all from the cell above).
        self._face_rule = "law"
        self._face_upwind = 0.5
        # A second-order face from three cells: ``_face_rule = "law"`` (the
        # transport law applied at the face to the width, hydraulic radius and
        # slope carried there, the floodplain's depth carried as a difference).
        # What is carried to the face below a cell is the cell's own times
        # ratios to its neighbors: of the steps a (cell above to this cell)
        # and b (this cell to the cell below), (1 - kappa) / 2 of a and
        # (1 + kappa) / 2 of b (``_face_kappa``: -1 from the two cells above
        # alone, 0 Fromm, 1 the mean of the two cells). Where a cell has not
        # exactly one cell above it (a head, a confluence), a is taken as b.
        self._face_kappa = 0.0
        self._face_ratio = "bounded_width"          # of the rule "law": "power" | "bounded" | "bounded_width" (the widths alone)
        self._face_log_floor = 1e-12
        self.last_events = 0
        self.last_substep_lengths = []
        self.floodplain_interaction = _check_floodplain_interaction(
            floodplain_interaction)
        if resume:
            for name in ("z", "thalweg", "b", "h"):
                try:
                    [self.network.get_segment_field(s, name) for s in self._segs]
                except KeyError:
                    raise ValueError("resume=True needs the state on the network: "
                                     "the segment field %r is missing" % name) from None
        else:
            self._read_initial_channel()
            # which cells have no channel is found anew at the first step, not
            # taken from a run that this network carried before
            for seg in self._segs:
                for name in ("no_channel", "cut_without_channel", "Q_of_h"):
                    try:
                        self.network.remove_segment_field(seg, name)
                    except KeyError:
                        pass
            self._Q_h = self._Qn
        self._write_fields()
        self._seen = self._state_bytes()

    def _from_reach(self):
        """What the solver derives from the discharge, the valley width and the
        heads as last read (:meth:`_read_reach`): the discharge ``_Qn`` [m3/s]
        and valley width ``_Bn`` [m] of every node, each node's share of the
        discharge arriving in the node below, and the supply of bed material
        at each head [m3/s]."""
        n = self._n
        self._Qn = np.abs(np.concatenate(self.Q))
        # the nodes with no discharge (None where there are none): ``_section``
        self._dry = (self._Qn == 0) if np.any(self._Qn == 0) else None
        self._Bn = np.concatenate(self.B).astype(float)
        self._down = self._fd[self._face_below]            # node below, -1 at outlet
        below = self._down >= 0
        into_dry = below & (self._Qn > 0) & (self._Qn[np.maximum(self._down, 0)] == 0)
        if into_dry.any():
            j = int(np.flatnonzero(into_dry)[0])
            raise ValueError(
                "node %d carries water (Q = %g m3/s) into node %d, which carries none: "
                "that is not a state of steady flow. Give the nodes below it at least "
                "its discharge." % (j, self._Qn[j], self._down[j]))
        self._Ldown = self._fdx[self._face_below] * self.sinuosity
        self._out = int(np.nonzero(self._down < 0)[0][0])
        self._inn = np.nonzero(self._down >= 0)[0]
        # a center's energy slope is the drop of the energy line from the node
        # above to the node below over their distance; where several nodes stand
        # above (a confluence), each counts by its share of their discharge
        fu, fd = self._fu[self._inner], self._fd[self._inner]
        Q_above = np.zeros(n)
        np.add.at(Q_above, fd, self._Qn[fu])
        # (where no water arrives at all, no node above has a share of it)
        arrives = Q_above[fd] > 0
        self._w_up = np.where(arrives, self._Qn[fu] / np.where(arrives, Q_above[fd], 1.0), 0.0)
        # a node's share of the discharge that arrives in the node below it
        self._q_share = np.ones(n)
        self._q_share[fu] = self._w_up
        # the node above, where exactly one stands above (-1 elsewhere)
        self._up_one = np.full(n, -1)
        self._up_one[fd] = fu
        self._up_one[np.bincount(fd, minlength=n) != 1] = -1
        # the last node of each tributary: a node whose node below has
        # more than one node above it
        many = np.bincount(fd, minlength=n) > 1
        self._trib_end = self._inn[many[self._down[self._inn]]]
        self._L_up = np.zeros(n)
        np.add.at(self._L_up, fd, self._w_up * self._Ldown[fu])
        # upstream supply of bed material, per node (all of it into the channel)
        self._supply = np.zeros(n)
        heads = self._fd[self._head]
        np.add.at(self._supply, heads, self._head_supply(self._head_valley_width())[self._head])

    def _take_reach(self):
        """Base level, the discharge, the valley width and the heads as they
        stand on the network, and what is derived from them built again where
        any has changed. Where the discharge, the valley width or a head has
        changed, what the solver remembered of its last step is dropped."""
        moved = self._read_base_level()         # base level along the river
        changed = self._read_reach()            # discharge, valley width, heads
        if moved or changed:
            self._build_faces()
            self._from_reach()
        if changed:
            self._part = self._fill_rate = self._net_accepted = None

    def _head_valley_width(self):
        return self._Bn[self._fwa]

    def _read_sources(self, source_rate=None):
        """The sources of bed material of every node, as they stand on the
        network, with the vertical rate ``source_rate`` [m/s] of a process
        (``uplift``, ``source_sink``; a scalar or one value or array per
        segment), which is shared by width. Returns, per node [m/s]: ``U``,
        the rise of the valley floor as a whole (``source_rate`` plus the
        field ``source``); ``U_f`` and ``f``, the part of ``source`` with a
        share ``f`` given for the channel (the field
        ``source_channel_fraction``; zero where the share is by width); and
        the fields ``channel_source`` and ``floodplain_source``. Read before
        every step."""
        def field(name, absent):
            out = []
            for si, s in enumerate(self._segs):
                try:
                    value = np.asarray(self.network.get_segment_field(s, name), float)
                except KeyError:
                    value = absent
                out.append(np.zeros(self._lengths[si]) + value)
            return np.concatenate(out)

        whole = field("source", 0.0)
        fraction = field("source_channel_fraction", np.nan)
        given = np.isfinite(fraction)
        U = whole.copy()
        if source_rate is not None:
            U = U + np.concatenate([
                np.zeros(L) + (source_rate if np.isscalar(source_rate)
                               else np.asarray(source_rate[si], float))
                for si, L in enumerate(self._lengths)])
        return dict(U=U, U_f=np.where(given, whole, 0.0), f=np.where(given, fraction, 0.0),
                    channel=field("channel_source", 0.0),
                    floodplain=field("floodplain_source", 0.0))

    def _source_rates(self, b):
        """Rates of rise [m/s] from the sources (:meth:`_read_sources`) at
        channel width ``b``: of the cell's mean elevation over the valley
        (what the whole-cell balance takes, and the rise of a cell with no
        channel), of the floodplain, and the floodplain's derivative with
        respect to ``b``. The thalweg rises at ``U + U_f (f B / b - 1) +
        channel``, the floodplain at ``U + U_f ((1 - f) B / (B - b) - 1) +
        floodplain``, and their mean over the valley at ``U + (channel b +
        floodplain (B - b)) / B``, whatever the share ``f``."""
        q, B = self._sources, self._Bn
        mean = q["U"] + (q["channel"] * b + q["floodplain"] * (B - b)) / B
        share = (1.0 - q["f"]) * B / (B - b)
        floodplain = q["U"] + q["U_f"] * (share - 1.0) + q["floodplain"]
        return mean, floodplain, q["U_f"] * share / (B - b)

    def source_volume_rate(self):
        """Bed material that the sources bring into the valley [m^3/s] (grains;
        negative where they take it away), for the current state and the
        sources of the last step: with :meth:`boundary_fluxes`, the change of
        :meth:`stored_volume` is supplied less leaving plus this."""
        mean = self._source_rates(self.b)[0]
        return float(np.sum((1.0 - self.lambda_p) * self._Lcell * self._Bn * mean))

    def _state_bytes(self):
        """The state as it stands on the network, to tell whether another
        process has changed it since this solver last wrote it."""
        return tuple(None if a is None else a.tobytes() for a in
                     (self.z_f, self.z_t, self.b, self.h, self._closed, self._cut))

    def _take_state(self):
        """Before a step: the state is the network's, whoever wrote it last.
        With ``width="fixed"`` the width is the segment field of the imposed
        width as it now stands. Where the state is not what this solver last
        wrote, what it remembered of its last step (the length of the part it
        took, the forecast of a channel filling) is dropped. Base level is the
        outlet node's as it stands, in elevation and in position. Where the
        discharge is not the one that the depth belongs to (the segment field
        ``Q_of_h``, written with the depth), the depth is moved with it as
        normal flow's is, the start of the step's solve."""
        self._take_reach()
        # From the depth of the old discharge, a node whose discharge has
        # fallen by orders of magnitude starts as a pond with no friction,
        # which Newton's iteration cannot leave (docs/analysis-small-discharge).
        # It starts from h (Q / Q_of_h)^(3/5) (zero where the water is gone),
        # which the energy equation then replaces. A network that does not
        # carry ``Q_of_h`` has its depth taken as the present discharge's.
        last = self._Q_h
        if last is not None:
            was = last > 0
            moved = was & (self._Qn != last)
            if moved.any():
                ratio = self._Qn / np.where(was, last, 1.0)
                self.h = np.where(moved, self.h * ratio ** 0.6, self.h)
        # Where water comes back to a node that had none, its depth is zero,
        # from which the flow's iteration cannot start (the friction slope of a
        # discharge at depth zero is unbounded): it starts from the critical
        # depth of the channel, which the energy equation then replaces.
        back = (self._Qn > 0) & (self.h == 0)
        if back.any():
            hc = self._critical_depth(self._Qn, self.b)
            self.h = np.where(back, hc, self.h)
        if last is None or not np.array_equal(last, self._Qn):
            self._Q_h = self._Qn
        if self.width == "fixed":
            self.b = np.concatenate([np.asarray(
                self.network.get_segment_field(s, IMPOSED_WIDTH_FIELD), float)
                for s in self._segs])
            self._check_width(self.b)
        if self._state_bytes() != self._seen:
            self._part = self._fill_rate = self._net_accepted = None

    # ------------------------------------------------------------------ #
    # Initial state
    # ------------------------------------------------------------------ #

    def _read_initial_channel(self):
        c = self.closure
        if np.any(self._Qn == 0):
            raise ValueError(
                "the initial channel is the width law's balance in normal flow at "
                "the discharge of each node, and node %d has none. Set the solver "
                "up with discharge everywhere and take it away on the network "
                "afterwards, or give the state on the network (resume=True)."
                % int(np.flatnonzero(self._Qn == 0)[0]))
        zf = np.concatenate(self._pull_z())
        z_d = np.where(self._down < 0, self.z_bl, zf[np.maximum(self._down, 0)])
        S = np.maximum((zf - z_d) / self._Ldown, 1e-9)
        zt, given = np.full(self._n, np.nan), np.zeros(self._n, bool)
        for si, seg in enumerate(self._segs):
            sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
            try:
                zt[sl] = np.asarray(self.network.get_segment_field(seg, "thalweg"), float)
                given[sl] = True
            except KeyError:
                pass

        if self.width == "fixed":
            # the width of every node from the segment field, and normal flow in
            # a channel of that width on the initial bed; bankfull, or with the
            # bed of the segment field ``thalweg``
            b = np.full(self._n, np.nan)
            for si, seg in enumerate(self._segs):
                sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
                try:
                    b[sl] = np.asarray(
                        self.network.get_segment_field(seg, IMPOSED_WIDTH_FIELD), float)
                except KeyError:
                    pass
            if not np.all(np.isfinite(b) & (b > 0)):
                raise ValueError(
                    'width="fixed" needs the channel width of every node: the '
                    "segment field %r, positive, on every segment"
                    % IMPOSED_WIDTH_FIELD)
            h = c.flow_depth_fixed_width(self._Qn, S, b)
            if self._floodplain_relief > 0:
                # the depth at which the section with relief carries the
                # discharge at the bed's slope: bankfull, or under the given bed
                h = self._normal_depth_relief(S, b, np.where(given, zf - zt, np.nan), h)
            zt = np.where(given, zt, zf - h)
            if np.any(zf - zt <= 0):
                raise ValueError(
                    'width="fixed" holds a channel in every cell: the thalweg '
                    "must lie below the floodplain everywhere")
            self.z_f, self.z_t, self.b = zf, zt, b
            h = np.maximum(h, 1e-6)
            if self._floodplain_relief == 0 and np.any(h > zf - zt):
                # banks lower than that depth: the flow is over the floodplain,
                # and the depth is that of normal flow in the whole section
                # (its friction slope falls as the depth rises), by bisection
                H = zf - zt
                lo, hi = np.minimum(H, h), h.copy()
                for _ in range(200):
                    mid = 0.5 * (lo + hi)
                    steep = self._section(mid, H, b)["S"] > S
                    lo, hi = np.where(steep, mid, lo), np.where(steep, hi, mid)
                    if np.all(hi - lo <= 1e-13 * hi):
                        break
                h = np.where(h > H, 0.5 * (lo + hi), h)
            self.h = h
            self._check_width(self.b)
            return

        # The one use of the closure's equilibrium width: the upper bracket of the
        # width law's own equilibrium, W = N, for normal flow on the initial bed.
        b_hi = np.minimum(c.channel_width(self._Qn, S), 0.999 * self._Bn)

        def section(b):
            h = c.flow_depth_fixed_width(self._Qn, S, b)
            if self._floodplain_relief > 0:
                # a floodplain with relief (its ground from the bank top up):
                # the depth is that at which the whole section carries the
                # discharge at the bed's slope, bankfull (the floodplain dry)
                # or under the given bed
                h = self._normal_depth_relief(S, b, np.where(given, zf - zt, np.nan), h)
            return self._section(h, np.where(given, zf - zt, h), b,
                                 floor=not self._section_fast), h

        def rate(b):
            sec, h = section(b)
            return sec["dbdt"], h

        # the widest width at which the banks still retreat, searched downwards
        # from the bracket as far as a channel twice as wide as it is deep (the
        # narrowest the model holds), then refined by bisection in log b
        lo, hi = b_hi.copy(), b_hi.copy()
        found = rate(b_hi)[0] > 0                          # wants to be wider still
        # narrowing over widening, each per unit of its coefficient: the banks can
        # hold a width only where k_w / k_n exceeds it
        need = np.full(self._n, np.inf)
        for f in 10.0 ** (-4.0 * np.arange(1, 201) / 200.0):
            trial = f * b_hi
            sec, h = section(trial)
            channel = trial >= 2.0 * h                     # no narrower than 2:1
            new = ~found & channel & (sec["dbdt"] > 0)
            lo = np.where(new, trial, lo)
            hi = np.where(found | new, hi, trial)
            found |= new
            with np.errstate(divide="ignore", invalid="ignore"):
                need = np.minimum(need, np.where(
                    channel & (sec["widening"] > 0),
                    sec["narrowing"] / sec["widening"], np.inf))
        if not found.all():
            bad = ~found

            def needed(fraction):          # k_w / k_n that holds this share of b_hi
                sec = section(fraction * b_hi)[0]
                return float(np.max((sec["narrowing"] / sec["widening"])[bad]))

            ratio = float(np.max(need[bad]))
            fix = "give k_w above %.4g m/(Pa s)" % (ratio * self.k_n)
            if self.k_w > 0:
                fix += (", or k_n below %.4g (with the default k_n = 8 Xi, Xi below "
                        "%.4g)" % (self.k_w / ratio, self.k_w / ratio / 8.0))
            raise ValueError(
                "the width law has no equilibrium on the initial bed: the banks "
                "build (k_n = %.4g) faster than they can retreat (k_w = %.4g "
                "m/(Pa s)), and the channel would narrow past twice its depth, the "
                "narrowest channel the model holds. On this bed that needs k_w / "
                "k_n above about %.4g m/(Pa s): %s. A channel at 90 %% of its "
                "self-formed width needs k_w / k_n of %.4g m/(Pa s), and one at "
                "99 %%, %.4g m/(Pa s)."
                % (self.k_n, self.k_w, ratio, fix, needed(0.90), needed(0.99)))
        if self.bank_taper_exponent is not None:
            # tapered banks still retreat at the closure's width: the balance of
            # widening and narrowing is wider, as far as the valley allows
            wider = rate(b_hi)[0] > 0
            hi = np.where(wider, 0.999 * self._Bn, hi)
        for _ in range(60):
            mid = np.sqrt(lo * hi)
            up = rate(mid)[0] > 0                          # still widening: root above
            lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
        b = hi
        h = rate(b)[1]
        zt = np.where(given, zt, zf - h)
        self.z_f, self.z_t, self.b = zf, zt, b
        self.h = np.maximum(h, 1e-6)
        self._check_width(self.b)

    def _normal_depth_relief(self, S, b, H, h_rect):
        """The depth at which the section with floodplain relief carries the
        discharge of every node at the friction slope ``S`` (normal flow), for
        channel widths ``b``: under the bank height ``H`` where it is given,
        and bankfull (the bank height equal to the depth, the water surface at
        the bank top, the floodplain's lowest ground) where ``H`` is NaN. ``h_rect`` is the
        depth of the rectangular channel alone, which bounds it from above
        (the floodplain only adds conveyance). Bisection in the logarithm of
        the depth."""
        target = self._Qn / np.sqrt(S)
        bank = np.isfinite(H)
        Hg = np.where(bank, H, 0.0)

        def conveyance(h):
            fl = self._flow(h, np.maximum(np.where(bank, Hg, h), 0.0), b, self._Qn, self._Bn)
            return fl[4] + fl[7]

        lo, hi = np.log(1e-6 * h_rect), np.log(h_rect)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            short = conveyance(np.exp(mid)) < target
            lo, hi = np.where(short, mid, lo), np.where(short, hi, mid)
            if np.all(hi - lo <= 1e-13):
                break
        return np.exp(hi)

    # The shape of the floodplain's elevations (a private trial; AW,
    # 2026-12-08: "Ich glaube, wir koennen dafuer diese Aue parametrisieren";
    # docs/analysis-exchange-relief/NOTES.md). The relief ``s``
    # (``floodplain_relief``) is the scale of a distribution of the ground's
    # elevations whose LOWEST point is the bank top and whose mean is s above
    # it (AW, 2026-12-08: "Ground above bank top makes sense. Keep the channel
    # min seed. And keep the floodplain elevation variability."), each band
    # flowing at its own depth as a wide flow, so that water leaves the
    # channel only above the bank top. Before, the mean was the bank top and
    # half the ground lay below it: at bankfull that half was wet and carried
    # 55 % of the water of the Beaver-scale reach, the starting channel was
    # 6.82 m wide against 15.04 m flat, and the reach stalled
    # (docs/analysis-relief-floor/NOTES.md, P8, P9).
    #   "even" (default): spread evenly from the bank top to 2 s above it
    #       (the uniform CDF: wetted share linear in the stage, from H up);
    #   "exponential": the ground's height above its lowest point (the
    #       depressions, at the bank top) exponentially distributed with
    #       mean s (the CDF of the bedrock floor's cover factor, 1 - exp(-h/H),
    #       docs/HANDOFF-valley-network-floor-backwater.md 3.2: the
    #       maximum-entropy distribution of a positive height of known mean).
    #       With xs the depth over the lowest ground and a = xs / s: wetted
    #       share F = 1 - exp(-a), mean depth over the whole width y = s (a -
    #       F), mean of the depths to the 5/3 m = xs**(5/3) J(a), J(a) = (3/8)
    #       a 1F1(1; 11/3; -a), and dm/dxs = (xs**(5/3) - m) / s (Leibniz).
    # The bands' sediment load: Gauss points over the wet bands of each shape
    # (``_wet_band_points``). Not written for ``channel_blend``.
    _floodplain_shape = "even"

    def _bands(self, x):
        """The floodplain's bands at the depth ``x`` over the bank top (an
        array), for the relief s and the shape ``_floodplain_shape``: the mean
        depth over the whole width ``y``, its derivative ``dy`` (the wetted
        share of the width), the mean of the depths to the 5/3 ``m`` and its
        derivative ``dm``, the mean depth over the wetted part ``d`` and its
        derivative ``dd`` (zero where nothing is wet), and the derivative of
        the wetted share ``dF`` (the wetted share is ``dy``)."""
        s = self._floodplain_relief
        if self._floodplain_shape == "even":
            # the ground from the bank top (x = 0) to 2 s above it
            up, dn = np.maximum(x, 0.0), np.maximum(x - 2.0 * s, 0.0)
            y = (up ** 2 - dn ** 2) / (4.0 * s)
            dy = (up - dn) / (2.0 * s)
            m = (up ** (8 / 3.0) - dn ** (8 / 3.0)) / ((8 / 3.0) * 2.0 * s)
            dm = (up ** (5 / 3.0) - dn ** (5 / 3.0)) / (2.0 * s)
            d = 0.5 * (up + dn)
            dd = 0.5 * ((up > 0).astype(float) + (dn > 0).astype(float))
            dF = ((up > 0) & (dn == 0)).astype(float) / (2.0 * s)
            return y, dy, m, dm, d, dd, dF
        if self._floodplain_shape != "exponential":
            raise ValueError('_floodplain_shape must be "even" or "exponential"')
        xs = np.maximum(x, 0.0)                # the depth over the lowest ground
        a = xs / s
        F = -np.expm1(-a)
        small = a < 1e-3
        g = np.where(small, a * a * (0.5 - a * (1 / 6.0 - a * (1 / 24.0 - a / 120.0))), a - F)
        y = s * g
        x53 = xs ** (5 / 3.0)
        J = 0.375 * a * _hyp1f1(1.0, 11 / 3.0, -a)
        m = x53 * J
        dm = x53 * (1.0 - J) / s
        wet = F > 0
        Fs = np.where(wet, F, 1.0)
        d = np.where(wet, y / Fs, 0.0)
        dd = np.where(wet, 1.0 - g * np.exp(-a) / Fs ** 2, 0.0)
        dF = np.where(wet, np.exp(-a) / s, 0.0)
        return y, F, m, dm, d, dd, dF

    def _wet_band_points(self, over, rel):
        """The Gauss points of the wet bands for the shape
        ``_floodplain_shape`` (:func:`_wet_bands`, :func:`_wet_bands_exponential`)."""
        if self._floodplain_shape == "even":
            return _wet_bands(over, rel)
        return _wet_bands_exponential(over, rel)

    def _even_bands_only(self):
        """The blend's bank (``channel_blend``) is written for the even
        spread alone: a clear error for another shape."""
        if self._floodplain_shape != "even":
            raise NotImplementedError('channel_blend with relief is written for the even '
                                      'spread alone (_floodplain_shape "even")')

    def _check_width(self, b):
        if np.any(b >= 0.99 * self._Bn):
            raise NotImplementedError(
                "a channel as wide as its valley is not yet supported by the "
                "evolving-channel solver (no floodplain to exchange with)")

    # ------------------------------------------------------------------ #
    # One cross-section: flow, sediment discharges, exchange
    # ------------------------------------------------------------------ #

    def _flow(self, h, Hp, b, Q, B):
        """Conveyances and areas of the channel and the floodplain."""
        use_R = self.closure.hydraulic_radius
        W = B - b
        y = np.maximum(h - Hp, 0.0)
        A_c = b * h
        R_c = A_c / (b + 2.0 * np.minimum(h, Hp)) if use_R else h
        K_c = self._K * A_c * R_c ** (2 / 3.0)
        A_f = W * y
        R_f = A_f / (W + 2.0 * y) if use_R else y
        K_f = self._Kfp * A_f * R_f ** (2 / 3.0)
        s = self._floodplain_relief
        if s > 0:
            # a floodplain with relief: its elevations spread evenly from the
            # bank top to 2 s above it, each band flowing at its own
            # depth (wide flow). y is then the mean depth over the floodplain, and
            # R_f the depth that gives its conveyance at that area.
            # (``_bands``: the shape ``_floodplain_shape``)
            y, _, m53 = self._bands(h - Hp)[:3]
            A_f = W * y
            with np.errstate(divide="ignore", invalid="ignore"):
                R_f = np.where(y > 0, (m53 / np.where(y > 0, y, 1.0)) ** 1.5, 0.0)
            K_f = self._Kfp * W * m53
        if self.floodplain_interaction == "debord":
            K_c, K_f = debord_conveyances(K_c, K_f, A_c, A_f, R_c, R_f,
                                          self._K, self._Kfp)
        return W, y, A_c, R_c, K_c, A_f, R_f, K_f

    def _hydraulics_plain(self, h, Hp, b, Q, B, dry, full):
        """The hydraulics of the section in the depth and the discharge
        (``hydraulics_form="plain"``): the valley's width beside the channel
        ``W``, the depth over the floodplain ``y``, the hydraulic radii ``R_c``
        and ``R_f``, the friction slope ``S`` and the slopes ``S_c``, ``S_p`` of
        the channel's and the floodplain's boundary stress; with ``full`` the
        velocity head ``head`` (all of it, with the divided section's
        velocity-distribution coefficient), the floodplain's share of the
        conveyance ``phi`` and the velocity ``u``. ``dry``: the nodes with no
        discharge (None where there are none)."""
        W, y, A_c, R_c, K_c, A_f, R_f, K_f = self._flow(h, Hp, b, Q, B)
        Kt, A = K_c + K_f, A_c + A_f
        # Where the discharge is zero, each quantity is its limit as the
        # discharge falls to zero (the depth with it, as Q to the 3/5 in normal
        # flow): no velocity, friction slope, transport or exchange. Those
        # limits are written in directly (``dry``), so that no ratio of two
        # vanishing quantities is formed; where Q > 0 nothing is changed.
        Kt_d, A_d = _flowing(dry, Kt, 1.0), _flowing(dry, A, 1.0)
        S_f = _flowing(dry, (Q / Kt_d) ** 2, 0.0)
        u = _flowing(dry, Q / A_d, 0.0)
        wet = y > 0
        # the slope in each part's boundary stress, rho g R S = rho C_f u**2 with
        # C_f = g / (K_r**2 R**(1/3)): the friction slope of that part's own mean
        # velocity. Without drag between the parts it is the section's.
        S_c = S_p = S_f
        if self.floodplain_interaction == "debord":
            with np.errstate(divide="ignore", invalid="ignore"):
                S_c = _flowing(dry, (Q * K_c / (Kt * A_c * self._K * R_c ** (2 / 3.0))) ** 2,
                               0.0)
                S_p = np.where(wet, (Q * K_f / (Kt * np.where(wet, A_f, 1.0) * self._Kfp
                                                * np.where(wet, R_f, 1.0) ** (2 / 3.0))) ** 2,
                               S_f)
        out = dict(W=W, y=y, R_c=R_c, R_f=R_f, S=S_f, S_c=S_c, S_p=S_p)
        if full:
            with np.errstate(divide="ignore", invalid="ignore"):
                alpha = (K_c ** 3 / A_c ** 2
                         + np.where(wet, K_f ** 3 / np.where(wet, A_f, 1.0) ** 2, 0.0)) \
                    / (Kt ** 3 / A ** 2)
                head = _flowing(dry, alpha * u * u / (2.0 * self.g), 0.0)
            out.update(head=head, phi=K_f / Kt_d, u=u)
        return out

    def _reference_depth(self, Q, b):
        """The reference depth of the scaled form [m]: the normal depth of a
        wide channel of width ``b`` carrying ``Q`` at a friction slope of one,
        h_ref = (Q / (K b))**(3/5), so that Q = K b h_ref**(5/3) exactly (the
        reference slope S_ref = 1 and width w_ref = b; any other pair cancels
        out of every quantity of the section). Zero where there is no
        discharge."""
        return (Q / (self._K * b)) ** 0.6

    def _conveyance_scaled(self, h, Hp, b, B):
        """The section's shape in the scaled form, each part over that of its
        channel taken wide: ``rc = R_c / h``, ``rf = R_f / h``, the
        floodplain's area ``a_f = A_f / (b h)``, and the conveyances
        ``k_c = K_c / (K b h**(5/3))``, ``k_f = K_f / (K b h**(5/3))`` (after
        Debord's drag, which is a function of these ratios alone). As the
        depth falls to zero below the banks rc -> 1, rf, a_f, k_f -> 0 and
        k_c -> 1, at depth zero as well."""
        use_R = self.closure.hydraulic_radius
        W = B - b
        y = np.maximum(h - Hp, 0.0)
        wet = y > 0
        rc = b / (b + 2.0 * np.minimum(h, Hp)) if use_R else np.ones(np.shape(h))
        with np.errstate(divide="ignore", invalid="ignore"):
            yh = np.where(wet, y / np.where(wet, h, 1.0), 0.0)          # y / h
        rf = yh * W / (W + 2.0 * y) if use_R else yh
        a_f = (W / b) * yh
        k_c = rc ** (2 / 3.0)
        k_f = (self._Kfp / self._K) * a_f * rf ** (2 / 3.0)
        s = self._floodplain_relief
        if s > 0:
            # a floodplain with relief (``_flow``): the bands' mean depth and
            # conveyance over the channel's depth, each a ratio of lengths. At
            # a depth of zero (no discharge) the floodplain's ratios are taken
            # as zero, the flat floodplain's limit (with the ground above the
            # bank top it is dry there anyway wherever the banks stand >= 0).
            y, _, m53 = self._bands(h - Hp)[:3]          # (the shape: ``_bands``)
            on = h > 0
            hs = np.where(on, h, 1.0)
            wet = on & (y > 0)
            ys = np.where(wet, y, 1.0)
            a_f = np.where(wet, (W / b) * ys / hs, 0.0)
            rf = np.where(wet, (m53 / ys) ** 1.5 / hs, 0.0)
            k_f = np.where(wet, (self._Kfp / self._K) * (W / b) * m53 / hs ** (5 / 3.0), 0.0)
        k_c0, k_f0 = k_c, k_f
        if self.floodplain_interaction == "debord":
            k_c, k_f = debord_conveyances(k_c, k_f, np.ones(np.shape(a_f)), a_f, rc, rf,
                                          self._K, self._Kfp)
        return dict(W=W, y=y, wet=wet, rc=rc, rf=rf, a_f=a_f, k_c=k_c, k_f=k_f,
                    k_c0=k_c0, k_f0=k_f0)

    def _hydraulics_scaled(self, h, Hp, b, Q, B, dry, full):
        """The hydraulics of :meth:`_hydraulics_plain` (the same keys) written
        in the scaled depth eta = h / h_ref, h_ref = (Q / (K b))**(3/5)
        (:meth:`_reference_depth`; ``hydraulics_form="scaled"``):

            S   = sigma eta**(-10/3) / kappa**2 ,      kappa = k_c + k_f ,
            u   = u_ref / (eta (1 + a_f)) ,            u_ref = sigma**(1/2) K h_ref**(2/3) ,
            head = h_ref Fr_ref**2 c_E / (2 eta**2) ,  Fr_ref**2 = sigma K**2 h_ref**(1/3) / g ,
            c_E = (k_c**3 + k_f**3 / a_f**2) / kappa**3 ,
            phi = k_f / kappa ,   lam = h / S = h_ref eta**(13/3) kappa**2 ,

        with the shape ratios of :meth:`_conveyance_scaled` and sigma =
        S_ref (w_ref / b)**2 = 1. The discharge appears in none of them but
        through h_ref, and h_ref never divides. Where there is no discharge
        h_ref = 0: eta is taken as 1 and sigma as 0, and each quantity is its
        limit as it stands (no friction slope, velocity or velocity head;
        lam = 0, the fitted weight's limit along the flow). ``dry`` is not
        used. A floodplain with relief (the trial ``_floodplain_relief``)
        enters through the shape ratios alone (:meth:`_conveyance_scaled`)."""
        c = self._conveyance_scaled(h, Hp, b, B)
        h_ref = self._reference_depth(Q, b)
        on = h_ref > 0                         # there is discharge
        eta = np.where(on, h / np.where(on, h_ref, 1.0), 1.0)
        sigma = on.astype(float)
        kap = c["k_c"] + c["k_f"]
        S_f = sigma * eta ** (-10 / 3.0) / kap ** 2
        S_c = S_p = S_f
        if self.floodplain_interaction == "debord":
            # each part's own mean velocity: the factors of Debord's drag
            S_c = S_f * (c["k_c"] / c["k_c0"]) ** 2
            with np.errstate(divide="ignore", invalid="ignore"):
                S_p = np.where(c["wet"], S_f * (c["k_f"] / np.where(c["wet"], c["k_f0"], 1.0)) ** 2,
                               S_f)
        out = dict(W=c["W"], y=c["y"], R_c=h * c["rc"], R_f=h * c["rf"], S=S_f, S_c=S_c,
                   S_p=S_p, eta=eta, h_ref=h_ref)
        if full:
            wet = c["wet"]
            with np.errstate(divide="ignore", invalid="ignore"):
                c_E = (c["k_c"] ** 3 + np.where(wet, c["k_f"] ** 3
                                                / np.where(wet, c["a_f"], 1.0) ** 2, 0.0)) / kap ** 3
            Fr2 = sigma * self._K ** 2 * h_ref ** (1 / 3.0) / self.g
            out.update(head=h_ref * Fr2 * c_E / (2.0 * eta ** 2), phi=c["k_f"] / kap,
                       u=np.sqrt(sigma) * self._K * h_ref ** (2 / 3.0) / (eta * (1.0 + c["a_f"])),
                       lam=h_ref * eta ** (13 / 3.0) * kap ** 2)
        return out

    def _critical_depth(self, Q, b):
        """Critical depth [m] of a rectangular channel of width ``b`` carrying
        ``Q``; in the scaled form h_ref Fr_ref**(2/3) (:meth:`_hydraulics_scaled`),
        the same depth."""
        if self.hydraulics_form == "scaled":
            h_ref = self._reference_depth(Q, b)
            return h_ref * (self._K ** 2 * h_ref ** (1 / 3.0) / self.g) ** (1 / 3.0)
        return ((Q / b) ** 2 / self.g) ** (1.0 / 3.0)

    def _floor_raw(self, h, Hp, b, nodes=None):
        """Specific energy with all of its velocity head, and friction slope.
        ``nodes``: of those nodes alone (an array of indices; ``Hp`` and ``b``
        theirs), by the same arithmetic."""
        Q, B = self._Qn, self._Bn
        if nodes is not None:
            Q, B = Q[nodes], B[nodes]
        if self.hydraulics_form == "scaled":
            hy = self._hydraulics_scaled(h, Hp, b, Q, B, None, True)
            return h + hy["head"], hy["S"]
        Wd, y, A_c, R_c, K_c, A_f, R_f, K_f = self._flow(h, Hp, b, Q, B)
        Kt, A = K_c + K_f, A_c + A_f
        wet = y > 0
        dry = Q == 0                           # the limits at no discharge (``_section``)
        with np.errstate(divide="ignore", invalid="ignore"):
            alpha = (K_c ** 3 / A_c ** 2
                     + np.where(wet, K_f ** 3 / np.where(wet, A_f, 1.0) ** 2, 0.0)) \
                / (Kt ** 3 / A ** 2)
            return (h + np.where(dry, 0.0, alpha * (Q / A) ** 2 / (2.0 * self.g)),
                    np.where(dry, 0.0, (Q / Kt) ** 2))

    def _floor_parts(self, h, Hp, b, nodes=None):
        """dE/dh with all of the velocity head, and (psi(r) - 1/2) L s of the
        reach below each node: s = -dS/dh, r = kappa L S / X, taken as
        rho = 1 / r = X / (kappa L S) (no friction slope: rho without bound,
        psi = 1/2), X the depth of the fitted length (``_fit_length``: h, or
        (1 - Fr_c**2) h_K, zero at Fr_c >= 1). ``nodes``: of those nodes alone
        (an array of indices; ``Hp`` and ``b`` theirs), by the same arithmetic."""
        Q, B, L = self._Qn, self._Bn, self._Ldown
        if nodes is not None:
            Q, B, L = Q[nodes], B[nodes], L[nodes]
        d = 1e-5 * h
        if self._section_fast:                 # (the two depths in one call)
            h = np.asarray(h, float)
            h = np.broadcast_to(h, np.broadcast_shapes(h.shape, np.shape(Hp), np.shape(b), np.shape(Q)))
            d = np.broadcast_to(d, h.shape)
            (Ea, Eb), (Sa, Sb) = self._floor_raw(np.stack([h + d, h - d]), Hp, b, nodes)
        else:
            Ea, Sa = self._floor_raw(h + d, Hp, b, nodes)
            Eb, Sb = self._floor_raw(h - d, Hp, b, nodes)
        if self._friction_fit is None:         # the mean of two friction slopes: psi = 1/2
            return (Ea - Eb) / (2.0 * d), np.zeros_like(h)
        S2 = Sa + Sb
        X = h                                  # the fitted length's depth (``_fit_length``)
        if self._fit_section():                # (X / h alone, without its derivative)
            X = h * self._fit_ratio_section(h, Hp, b, Q, B)
        elif self._fit_exact():
            X = h * self._fit_ratio(h, Hp, b, Q, B)[0]
        rho = np.where(S2 > 0, 2.0 * X / (self._friction_fit * L
                                         * np.where(S2 > 0, S2, 1.0)), np.inf)
        return (Ea - Eb) / (2.0 * d), (_fitted_psi(rho)[0] - 0.5) * L * (Sb - Sa) / (2.0 * d)

    def _floor_scan(self):
        """The depths, as multiples of the critical depth, on which the floor's
        ranges of n < mu are sought (``_floor_table``, ``_floor_part_fitted``):
        241 from 0.05 to 20, a step of 2.5 %. With the corrected fitted length
        (``_fit_length = "exact"``) and a fitted weight, 40 more between 1 and
        1.1: there X = 0 below the depth at which the channel's Froude number
        is 1 (psi = 1), n has a corner at that depth (n = L s / 2 there, wide
        and in bank) and falls just above it before it rises, a dip that can
        lie under mu over less than one step of the coarser scan
        (docs/analysis-floor-exact/NOTES.md)."""
        f = np.logspace(np.log10(0.05), np.log10(20.0), 241)
        if self._friction_fit is not None and self._fit_exact():
            f = np.unique(np.concatenate([f, np.linspace(1.0, 1.1, 41)[1:]]))
        return f

    def _floor_table(self, Hp, b, mu):
        """Trial (2026-12-04; docs/note-stability-limit). The step from the node
        below to a node damps a departure of the depth where
            n(h) = dE/dh + (psi(r) - 1/2) L s > 0 .
        `_energy_floor = mu`: the specific energy E is replaced by E - D, with
            D(h) = integral from h upwards of max(mu - n, 0) ,
        so that its n is max(n, mu) at every depth. Above every depth with
        n < mu nothing is changed (D = 0). A section with a floodplain can have
        two ranges of depth with n < mu (below the critical depth in bank, and
        just above the banks): in the range between them, where n > mu, E is
        lowered by a constant, which leaves the energy equation between two
        nodes of one section as it was.

        This returns, per node: the depths that bound the ranges, greatest
        first, with the bank height among them (the friction term has a step
        there) and zeros to fill; E and D at each; and whether n < mu below
        each. They depend on the section, the discharge and the reach, not on
        the depth, and are kept until one of those changes."""
        key = (Hp.tobytes(), b.tobytes(), mu, self._friction_fit, self._fit_length, self._Qn.tobytes(),
               self._Bn.tobytes(), self._Ldown.tobytes())
        if getattr(self, "_floor_key", None) == key:
            return self._floor_kept
        n_of = lambda h: sum(self._floor_parts(h, Hp, b)) - mu
        # the scan is taken about the critical depth in bank; where the banks
        # are lower than the critical depth of the valley above them, about
        # that: bank height plus the critical depth over the whole valley (a
        # cell with no banks is the valley at one depth, and the width it
        # carries is a label that the scan must not follow)
        hc = np.minimum(self._critical_depth(self._Qn, b),
                        Hp + self._critical_depth(self._Qn, self._Bn))
        # with no discharge n = 1 at every depth (E = h, no friction): no range
        # is found on any grid, and the grid of such a node is taken on 1 m
        hc = np.where(self._Qn == 0, 1.0, hc)
        # every depth of the scan, every range of the bisection and every
        # point of the quadrature is taken in one call of the hydraulics
        # (arrays of (depths, nodes)); the sums keep the order of the points
        grid = self._floor_grid(hc, Hp, n_of)
        n_grid = n_of(grid)
        below = n_grid < 0.0
        change = below[:-1] != below[1:]
        rank = np.cumsum(change[::-1], axis=0)[::-1]              # counted from the greatest depth
        cols = np.arange(self._n)
        found = []
        ranks = int(rank.max())
        if ranks:                                                 # (ranges, nodes) together
            at = change[None] & (rank[None] == np.arange(1, ranks + 1)[:, None, None])
            has = at.any(axis=1)
            j = np.argmax(at, axis=1)
            lo, hi = grid[j, cols], grid[j + 1, cols]
            # each bound by regula falsi in its Illinois form, the bracket
            # kept, to a bracket of 1e-14 of its upper end (the bisection's
            # bound to 1e-11 of itself, the noise of n's differences; D, whose
            # integrand is zero at a bound, to 1e-11 m)
            f_lo = np.where(has, n_grid[j, cols], -1.0)           # no range: closed at once
            f_hi = np.where(has, n_grid[j + 1, cols], 1.0)
            last = np.zeros(lo.shape, int)                        # 1: lo moved last; -1: hi
            for _ in range(60):
                open_ = hi - lo > 1e-14 * hi
                if not open_.any():
                    break
                with np.errstate(divide="ignore", invalid="ignore"):
                    x = hi - f_hi * (hi - lo) / (f_hi - f_lo)
                x = np.where(np.isfinite(x) & (x > lo) & (x < hi), x, 0.5 * (lo + hi))
                fx = n_of(np.where(open_, x, lo))
                to_lo = open_ & (np.sign(fx) == np.sign(f_lo))
                to_hi = open_ & ~to_lo
                f_hi = np.where(to_lo & (last == 1), 0.5 * f_hi, f_hi)   # a side kept twice
                f_lo = np.where(to_hi & (last == -1), 0.5 * f_lo, f_lo)  # has its value halved
                lo, f_lo = np.where(to_lo, x, lo), np.where(to_lo, fx, f_lo)
                hi, f_hi = np.where(to_hi, x, hi), np.where(to_hi, fx, f_hi)
                at_root = open_ & (fx == 0.0)
                lo, hi = np.where(at_root, x, lo), np.where(at_root, x, hi)
                last = np.where(to_lo, 1, np.where(to_hi, -1, last))
            found = list(np.where(has, 0.5 * (lo + hi), 0.0))
        found.append(np.where((Hp > grid[0]) & (Hp < grid[-1]), Hp, 0.0))
        edges = -np.sort(-np.array(found).T, axis=1)              # (nodes, edges), greatest first
        real = edges > 0
        lower = np.concatenate([edges[:, 1:], np.zeros((self._n, 1))], axis=1)
        lower = np.where(lower > 0, lower, 0.5 * edges)           # under the last: to half of it
        top = np.where(real, edges, hc[:, None]).T                # (edges, nodes)
        bot = np.where(real, lower, 0.5 * hc[:, None]).T
        E = self._floor_raw(top, Hp, b)[0].T
        unstable = real & (n_of(0.5 * (top + bot)) < 0.0).T
        span = top - bot
        kink = self._floor_kink(Hp, b, self._Qn, self._Bn)
        if self._section_fast:
            # the quadrature over the ranges where n < mu alone (the others'
            # are discarded): the same arithmetic on each of them
            r_at, n_at = np.nonzero(unstable.T)                   # (ranges, nodes)
            k_at = (None if kink is None else [kk[n_at] for kk in kink] if isinstance(kink, list)
                    else kink[n_at])
            g = np.zeros(span.shape)
            g[r_at, n_at] = _gauss_split(lambda pts: self._floor_parts(pts, Hp[n_at], b[n_at], n_at)[1],
                                         bot[r_at, n_at], span[r_at, n_at], k_at)
            g = g.T
        else:
            g = _gauss_split(lambda pts: self._floor_parts(pts, Hp, b)[1], bot, span, kink).T
        I = np.where(unstable, mu * span.T - (E - self._floor_raw(bot, Hp, b)[0].T) - g, 0.0)
        D = np.concatenate([np.zeros((self._n, 1)), np.cumsum(I, axis=1)[:, :-1]], axis=1)
        self._floor_key = key
        self._floor_kept = dict(edges=edges, E=E, D=D, unstable=unstable, kink=kink)
        return self._floor_kept

    def _floor_kink(self, Hp, b, Q, B):
        """With the corrected fitted length (``_fit_length = "exact"``) and a
        fitted weight: the depth of each node at which the channel's Froude
        number, of its share of the discharge ``Q`` by conveyance, is 1 (as
        :meth:`_fit_ratio` forms it), where X turns from zero (psi = 1, above
        critical flow) to positive and the floor's friction term has a corner;
        the quadratures of the floor are split there (:func:`_gauss_split`). In
        bank it is the critical depth of the channel; where that is above the
        banks, by 60 halvings between the bank height and it. Zero where there
        is no discharge. None otherwise.

        With ``_fit_length = "section"`` (:meth:`_fit_section`): a list of
        arrays of nodes, the depths at which the section's e (as
        :meth:`_fit_ratio_section` forms it) is zero, where X turns from zero
        (psi = 1) to positive: critical depth in bank, and over the banks of a
        wide floodplain the two ends of its false control, which can lie
        within a few millimeters of the bank top; zero where there are fewer.
        Found as sign changes of e on the floor's scan (:meth:`_floor_grid`),
        then by 60 halvings."""
        if self._friction_fit is None or not self._fit_exact():
            return None
        if self._fit_section():
            return self._floor_kink_section(Hp, b, Q, B)
        Q = np.asarray(Q, float)
        on = Q > 0
        hc = np.where(on, (np.where(on, Q, 1.0) ** 2 / (self.g * b * b)) ** (1.0 / 3.0), 0.0)
        over = on & (hc > Hp) & (Hp > 0)
        if not over.any():
            return hc

        def fr2(h):
            g = self._geometry_two(h, Hp, b, B)
            Kt = g["K_c"] + g["K_f"]
            ok = on & (Kt > 0) & (h > 0)
            Qc = np.where(ok, Q * g["K_c"] / np.where(ok, Kt, 1.0), 0.0)
            return Qc * Qc / (self.g * b * b * np.where(ok, h, 1.0) ** 3)
        lo, hi = np.where(over, Hp, 1.0), np.where(over, hc, 1.0)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            sup = fr2(mid) >= 1.0
            lo, hi = np.where(sup, mid, lo), np.where(sup, hi, mid)
        return np.where(over, 0.5 * (lo + hi), hc)

    def _floor_kink_section(self, Hp, b, Q, B):
        """The corners of :meth:`_floor_kink` with ``_fit_length = "section"``."""
        Q = np.asarray(Q, float)
        on = Q > 0
        hc = np.where(on, (np.where(on, Q, 1.0) ** 2 / (self.g * b * b)) ** (1.0 / 3.0), 1.0)
        e_of = lambda hh: self._section_e_s(hh, Hp, b, Q, B)[0]
        grid = self._floor_grid(hc, Hp, e_of)
        pos = e_of(grid) > 0.0
        change = pos[:-1] != pos[1:]
        rank = np.cumsum(change, axis=0)
        cols = np.arange(np.size(Hp))
        if not change.any():
            return []
        # every corner of every node at once: (corners, nodes)
        at = change[None] & (rank[None] == np.arange(1, int(rank.max()) + 1)[:, None, None])
        has = at.any(axis=1)
        j = np.argmax(at, axis=1)
        lo, hi = grid[j, cols], grid[j + 1, cols]
        p_lo = pos[j, cols]
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            same = (e_of(mid) > 0.0) == p_lo
            lo_n, hi_n = np.where(same, mid, lo), np.where(same, hi, mid)
            # a halving that moves no bound moves none after it (the step is a
            # function of the bounds alone): stopped there, the bounds are those
            # of all 60 (``_section_fast``; most corners stand still after 44-48)
            if self._section_fast and np.array_equal(lo_n, lo) and np.array_equal(hi_n, hi):
                break
            lo, hi = lo_n, hi_n
        return list(np.where(has, 0.5 * (lo + hi), 0.0))

    def _floor_grid(self, hc, Hp, f=None):
        """The depths (scan, nodes) on which the floor's ranges and corners
        are sought: ``hc`` times :meth:`_floor_scan`; with ``_fit_length =
        "section"`` (:meth:`_fit_section`) and a fitted weight, 62 more over
        each bank top, sorted in: Hp (1 + 10**k) for k from -6 to 0, and the
        depth of the least ``f`` (a function of depths by nodes: n - mu, or e)
        over the banks there, by 30 steps of golden section in the log of the
        floodplain's depth. There e falls from its value at the bank top as
        the floodplain's depth to the 2/3, and n - mu or e can be under zero
        over a few millimeters only, between two depths of a scan
        (docs/analysis-section-default/NOTES.md: a range 2.7 mm wide, 2.4 cm
        over the banks, missed by the 61 depths alone)."""
        grid = hc[None, :] * self._floor_scan()[:, None]
        if self._friction_fit is None or not self._fit_section():
            return grid
        has = Hp > 0
        over = Hp[None, :] * (1.0 + np.logspace(-6.0, 0.0, 61))[:, None]
        if f is not None:
            Hs = np.where(has, Hp, 1.0)
            a, c = np.full(Hs.shape, np.log(1e-6)), np.zeros(Hs.shape)
            at = lambda t: f((Hs * (1.0 + np.exp(t)))[None, :])[0]
            k = 0.5 * (np.sqrt(5.0) - 1.0)
            x1, x2 = c - k * (c - a), a + k * (c - a)
            f1, f2 = at(x1), at(x2)
            for _ in range(30):                        # to 0.618**30 = 5e-7 of the log
                left = f1 < f2                         # the least lies in (a, x2)
                a, c = np.where(left, a, x1), np.where(left, x2, c)
                x1n = np.where(left, c - k * (c - a), x2)
                x2n = np.where(left, x1, a + k * (c - a))
                x1, x2 = x1n, x2n
                fn = at(np.where(left, x1, x2))
                f1, f2 = np.where(left, fn, f2), np.where(left, f1, fn)
            over = np.concatenate([over, (Hs * (1.0 + np.exp(0.5 * (a + c))))[None, :]])
        over = np.where(has[None, :], over, grid[:1])
        return np.sort(np.concatenate([grid, over]), axis=0)

    def _floor_drop(self, h, E, Hp, b, mu):
        """The floor's offset D at the depths ``h``, where the specific energy
        with all of its velocity head is ``E``; and whether n < mu there.
        E - D has the slope of the floor for any D that differs from
        :meth:`_floor_drop_from_above` by a constant of the node: with
        ``_floor_anchor_rule = "last"`` that constant makes D zero at the
        depths ``_floor_anchor``."""
        D, under = self._floor_drop_from_above(h, E, Hp, b, mu)
        if self._floor_anchor_rule == "last" and self._floor_anchor is not None:
            ha = np.where(self._floor_anchor > 0, self._floor_anchor, 1.0)
            # an anchor inside a range of n < mu stands at the top of that
            # range: there the floor is at work, and an anchor that followed
            # the depth would take it away again (measured: 16 fixed-channel
            # solves through critical flow on 10-m nodes do not close)
            Da = self._floor_drop_from_above(ha, self._floor_raw(ha, Hp, b)[0], Hp, b, mu,
                                             within=False)[0]
            # an anchor below the lowest range (the band of n > mu that the
            # friction term opens under it with the fitted weight) stands at
            # the top of that range too (``_floor_anchor_low``)
            t = self._floor_table(Hp, b, mu)
            low, k_low = _anchor_below_lowest(t["edges"], t["unstable"], ha)
            low &= self._floor_anchor_low
            Da = np.where(low, t["D"][np.arange(self._n), k_low], Da)
            D = D - np.where(self._floor_anchor > 0, Da, 0.0)
        return D, under

    def _floor_drop_from_above(self, h, E, Hp, b, mu, within=True):
        """D of :meth:`_floor_table` at the depths ``h`` (zero above every
        range of n < mu), where the specific energy with all of its velocity
        head is ``E``; and whether n < mu there. ``within=False``: at a depth
        inside such a range, D at the top of the range."""
        t = self._floor_table(Hp, b, mu)
        above = (t["edges"] > h[:, None]).sum(axis=1)             # bounds above each depth
        inside = above > 0
        rows, k = np.arange(self._n), np.maximum(above - 1, 0)
        top = t["edges"][rows, k]
        D = np.where(inside, t["D"][rows, k], 0.0)
        under = inside & t["unstable"][rows, k]
        if within and np.any(under) and self._section_fast:
            # the quadrature at the nodes where the floor acts alone (the others'
            # points were discarded): the same arithmetic on each of them
            at = np.flatnonzero(under)
            span = top[at] - h[at]
            kink = t["kink"]
            kink = (None if kink is None else [kk[at] for kk in kink] if isinstance(kink, list)
                    else kink[at])
            g = np.zeros(self._n)
            g[at] = _gauss_split(lambda pts: self._floor_parts(pts, Hp[at], b[at], at)[1],
                                 h[at], span, kink)
            D = D + np.where(under, mu * np.where(under, top - h, 0.0) - (t["E"][rows, k] - E) - g, 0.0)
        elif within and np.any(under):
            span = np.where(under, top - h, 0.0)
            # the points of a node where the floor does not act are discarded;
            # they are taken at 1 m, where none is undefined (a node with no
            # discharge has depth zero, over which n's difference divides)
            low = np.where(under, h, 1.0)
            g = _gauss_split(lambda pts: self._floor_parts(pts, Hp, b)[1], low, span, t["kink"])
            D = D + np.where(under, mu * span - (t["E"][rows, k] - E) - g, 0.0)
        return D, under

    def _energy_raw(self, h, Hp, b, Q, B):
        """Specific energy [m], with all of its velocity head, of the sections
        of bank heights ``Hp`` (>= 0), channel widths ``b``, discharges ``Q``
        and valley widths ``B`` at the depths ``h``: that of ``_section`` with
        its discharge given, which no floor lowers."""
        dry = Q == 0
        hy = (self._hydraulics_scaled if self.hydraulics_form == "scaled"
              else self._hydraulics_plain)(h, Hp, b, Q, B, dry if dry.any() else None, True)
        return h + hy["head"]

    def _fade_weight(self, x):
        """The sensitivity w(x) of the energy head felt to a level offered from
        below, and dw/dx, at x = dE/dh (``froude_fade_width``)."""
        dl = self.froude_fade_width
        if dl == 0.0:
            return np.maximum(x, 0.0), (x > 0).astype(float)
        inside = np.abs(x) < dl
        return (np.where(inside, (x + dl) ** 2 / (4.0 * dl), np.maximum(x, 0.0)),
                np.where(inside, (x + dl) / (2.0 * dl), (x > 0).astype(float)))

    def _fade_table(self, Hp, b, Q, B):
        """The ranges of depth over which a level offered from below is not
        felt in full by each of the sections of bank heights ``Hp`` (>= 0),
        channel widths ``b``, discharges ``Q`` and valley widths ``B``
        (``froude_fade_width`` delta; docs/note-froude-fade). x = dE/dh, E the
        specific energy with all of its velocity head, is found on depths
        from 0.05 to 20 critical depths (in bank), and the depths at which
        it crosses delta and -delta (0 at delta = 0) by bisection; the bank
        height, where x can step, is one more bound. Returns, per section, the
        bounds from depth zero upwards (the last interval open above), the
        zone of each interval (1: x >= delta, felt in full; 0: x <= -delta,
        not felt; 2: inside the band), and for each interval what the
        intervals above it add to the drop of the energy head felt [m] and to
        the depth of the section [m]. Kept until the sections change."""
        dl = self.froude_fade_width
        key = (Hp.tobytes(), b.tobytes(), Q.tobytes(), B.tobytes(), dl, self.hydraulics_form)
        if key in self._fade_kept:
            return self._fade_kept[key]
        k = Hp.size
        hc = self._critical_depth(Q, b)
        hc = np.where((Q > 0) & (hc > 0), hc, 1.0)
        grid = hc[None, :] * np.logspace(np.log10(0.05), np.log10(20.0), 241)[:, None]

        def x_of(hh, c):
            # central differences over 1e-3 and 2e-3 of the depth, extrapolated
            # (Richardson): error of order 1e-12, and a rounding noise of 1e-13
            # that leaves the bounds smooth in the section's width and banks
            def central(f):
                d = f * hh
                return (self._energy_raw(hh + d, Hp[c], b[c], Q[c], B[c])
                        - self._energy_raw(hh - d, Hp[c], b[c], Q[c], B[c])) / (2.0 * d)
            return (4.0 * central(1e-3) - central(2e-3)) / 3.0

        cols = np.broadcast_to(np.arange(k), grid.shape)
        xg = x_of(grid.ravel(), cols.ravel()).reshape(grid.shape)
        lo, hi, side, col, lev = [], [], [], [], []
        for level in ((dl, -dl) if dl > 0 else (0.0,)):
            below = xg < level
            j, c = np.nonzero(below[:-1] != below[1:])
            lo.append(grid[j, c]); hi.append(grid[j + 1, c]); side.append(below[j, c])
            col.append(c); lev.append(np.full(c.size, level))
        lo, hi, side, col, lev = (np.concatenate(v) for v in (lo, hi, side, col, lev))
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            same = (x_of(mid, col) < lev) == side
            lo, hi = np.where(same, mid, lo), np.where(same, hi, mid)
        edge = 0.5 * (lo + hi)
        xq, wq = _GAUSS_16
        table = []
        for c in range(k):
            e = list(edge[col == c])
            if grid[0, c] < Hp[c] < grid[-1, c]:
                e.append(Hp[c])
            e = np.unique(e)
            bounds = np.concatenate([[0.0], e, [np.inf]])
            mids = np.concatenate([[0.5 * bounds[1]] if e.size else [hc[c]],
                                   np.sqrt(e[:-1] * e[1:]), [2.0 * e[-1]] if e.size else []])
            xm = x_of(mids, np.full(mids.size, c))
            zone = np.where(xm >= dl, 1, np.where(xm <= -dl, 0, 2))
            if zone[-1] != 1:
                raise ValueError("the specific energy of a section does not rise with "
                                 "the depth above 20 critical depths")
            # what each interval adds, in full, to the drop of the energy head
            # felt and to the depth of the section (the lowest is only ever
            # entered in part)
            drop, rise = np.zeros(zone.size), np.zeros(zone.size)
            for q in range(1, zone.size - 1):
                a, z = bounds[q], bounds[q + 1]
                Ea, Ez = (self._energy_raw(np.array([v]), Hp[c:c + 1], b[c:c + 1], Q[c:c + 1],
                                           B[c:c + 1])[0] for v in (a, z))
                if zone[q] == 0:
                    drop[q], rise[q] = Ea - Ez, z - a
                elif zone[q] == 2:
                    hh = a + (z - a) * 0.5 * (xq + 1.0)
                    w, dw = self._fade_weight(x_of(hh, np.full(hh.size, c)))
                    drop[q] = 0.5 * (z - a) * np.sum(wq * w) - (Ez - Ea)
                    rise[q] = 0.5 * (z - a) * np.sum(wq * (1.0 - dw))
            # what the intervals above each add, up to the next interval that
            # is felt in full: the integral is taken over the range of depth
            # that holds h_L alone, so that a level on a subcritical branch
            # is felt as E(h_L) also below a second range (a floodplain just
            # over its banks; docs/analysis-section-below/NOTES.md)
            above_drop, above_rise = np.zeros(zone.size), np.zeros(zone.size)
            for q in range(zone.size - 2, -1, -1):
                if zone[q] != 1 and zone[q + 1] != 1:
                    above_drop[q] = drop[q + 1] + above_drop[q + 1]
                    above_rise[q] = rise[q + 1] + above_rise[q + 1]
            table.append(dict(bounds=bounds, zone=zone, drop=above_drop, rise=above_rise,
                              x_of=lambda hh, c=c: x_of(hh, np.full(np.size(hh), c))))
        if len(self._fade_kept) > 64:
            self._fade_kept.clear()
        self._fade_kept[key] = table
        return table

    def _felt(self, hL, Hp, b, Q, B):
        """The level offered from below as the sections of bank heights ``Hp``
        (>= 0), channel widths ``b``, discharges ``Q`` and valley widths ``B``
        feel it (``froude_fade_width``; docs/note-froude-fade), where it gives them
        the depths ``hL``:

            E_felt = E(h_L) - integral of (w(x) - x) dh ,
            h_s    = h_L + integral of (1 - dw/dx) dh ,

        x = dE/dh, each integral from h_L up through the range of depth that
        holds h_L (to the first depth with x >= delta; ranges above it are
        not counted): the energy head felt [m] (the specific energy's part of
        it), whose sensitivity to the level is w(x), and the depth [m] of the
        section on its subcritical branch, at which its friction slope is
        taken. At delta = 0 in a rectangular channel these are E(max(h_L,
        h_c)) and max(h_L, h_c). Where x(h_L) >= delta, E_felt = E(h_L) and
        h_s = h_L exactly. Returns h_s, E_felt, and E_s,
        the specific energy at h_s (``_energy_raw``), as arrays."""
        table = self._fade_table(Hp, b, Q, B)
        xq, wq = _GAUSS_16
        h_s, E_f, E_s = np.empty(hL.size), np.empty(hL.size), np.empty(hL.size)
        for c, tab in enumerate(table):
            one = lambda v: self._energy_raw(np.array([v]), Hp[c:c + 1], b[c:c + 1], Q[c:c + 1],
                                             B[c:c + 1])[0]
            bounds, zone = tab["bounds"], tab["zone"]
            q = int(np.searchsorted(bounds, hL[c], side="right")) - 1
            top = bounds[q + 1]
            if zone[q] == 1:                   # felt in full here
                E_f[c] = one(hL[c]) - tab["drop"][q]
                h_s[c] = hL[c] + tab["rise"][q]
            elif zone[q] == 0:                 # not felt: the top of the range
                E_f[c] = one(top) - tab["drop"][q]
                h_s[c] = top + tab["rise"][q]
            else:                              # in the band, from h_L to its top
                hh = hL[c] + (top - hL[c]) * 0.5 * (xq + 1.0)
                w, dw = self._fade_weight(tab["x_of"](hh))
                E_f[c] = one(top) - 0.5 * (top - hL[c]) * np.sum(wq * w) - tab["drop"][q]
                h_s[c] = top - 0.5 * (top - hL[c]) * np.sum(wq * dw) + tab["rise"][q]
            E_s[c] = one(h_s[c])
        return h_s, E_f, E_s

    def _section(self, h, H, b, Q=None, B=None, rouse=True, only_width=False, floor=True):
        """The section at channel depths ``h``, bank heights ``H`` (negative bank
        heights are taken as zero) and channel widths ``b``: the friction slope,
        specific energy, sediment discharge of the channel and of the floodplain,
        the exchange per unit length, and the rate of change of the width.
        ``rouse=False`` leaves out the load above the banks (``top``, ``lift``),
        which the width law does not use; ``only_width=True`` returns the rate of
        change of the width and its two parts alone. ``floor=False``: E without
        the stability floor's drop, which nothing else depends on (the initial
        channel's search, which reads the width's rate alone and would build the
        floor's table anew at each trial width; ``_section_fast``)."""
        c = self.closure
        # the split carried as a state (``flow_parts="two"``): at the nodes'
        # own sections, with sigma of the trial state (``_sig_now``)
        sig = getattr(self, "_sig_now", None)
        if not (self.flow_parts == "two" and sig is not None and Q is None and B is None
                and np.shape(h) == (self._n,) and np.shape(sig) == (self._n,)):
            sig = None
        if Q is None:
            Q, dry = self._Qn, self._dry
        else:
            dry = np.asarray(Q) == 0
            dry = dry if dry.any() else None
        B = self._Bn if B is None else B
        Hp = np.maximum(H, 0.0)
        hy = (self._hydraulics_scaled if self.hydraulics_form == "scaled"
              else self._hydraulics_plain)(h, Hp, b, Q, B, dry, not only_width)
        W, y, R_c, R_f, S_f, S_c, S_p = (hy[k] for k in ("W", "y", "R_c", "R_f", "S", "S_c", "S_p"))
        wet = y > 0
        two = {}
        if sig is not None:
            # each part's boundary stress from its own discharge: the slope of
            # rho C_f u**2 of its mean velocity (with Debord's drag, as above;
            # without it the part's friction slope). A trial state can carry
            # water upstream in a part; the laws are given no negative slope.
            if only_width and self.hydraulics_form != "scaled":
                # the width law needs the channel's discharge and area alone:
                # from the geometry, as ``_parts_two`` forms them (Q_c = Q -
                # K_f sigma), without the parts' levels, slopes, floors and
                # derivatives (docs/analysis-width-speed: a third of the time
                # of the width's rate in two flows)
                geo = self._geometry_two(h, Hp, b, B)
                p = dict(Qc=Q - geo["K_f"] * sig, A_c=geo["A_c"])
            else:
                p = self._parts_two(h, sig, Hp, b, Q, B, self._floor_two())
                geo = None
            on = p["A_c"] > 0
            with np.errstate(divide="ignore", invalid="ignore"):
                Rc23 = np.where(on, R_c, 1.0) ** (2 / 3.0)
                S_c = np.where(on, p["Qc"] * np.abs(p["Qc"])
                               / (self._K * np.where(on, p["A_c"], 1.0) * Rc23) ** 2, 0.0)
                Rf = np.where(wet, R_f, 1.0)
                g2 = (self._geometry_two(h, Hp, b, B) if geo is None else geo)["g2"]
                S_p = np.where(wet, g2 * sig * np.abs(sig) / (self._Kfp ** 2 * Rf ** (4 / 3.0)),
                               sig * np.abs(sig))
            S_c, S_p = np.maximum(S_c, 0.0), np.maximum(S_p, 0.0)
        if sig is not None and not only_width:
            two = dict(lc=p["lc"], lf=p["lf"], Sc2=p["Sc"], Sf2=p["Sf"], Qw_c=p["Qc"], Qw_f=p["Qf"],
                       h_two=h, sig_two=sig)
            if self.split_weight == "fitted":  # the split's weight: S_bar and lambda
                on_q = np.asarray(Q) > 0
                two["Sb2"] = np.where(on_q, (p["Qc"] * p["Sc"] + p["Qf"] * p["Sf"])
                                      / np.where(on_q, Q, 1.0), 0.0)
                two["lam2"] = self._split_length(h, Hp, b, B)[0]
        # (the transport law at no slope is zero; a hydraulic radius of zero is
        # not given to it, which some laws divide by)
        R_q = _flowing(dry, R_c, 1.0)
        q_bed = _flowing(dry, c._unit_sediment_discharge(R_q, S_c), 0.0)
        rel = self._floodplain_relief
        lean = only_width and not self.channel_blend       # the width law alone
        if lean:
            Qf = None
        else:
            with np.errstate(divide="ignore", invalid="ignore"):
                Qf = np.where(wet, self.intermittency * W * c._unit_sediment_discharge(
                    np.where(wet, R_f, 1.0), S_p), 0.0)
        if rel > 0 and not lean:           # each band carries the load of its own depth
            dk, wk = self._wet_band_points(np.asarray(h - Hp, float).reshape(-1), rel)
            qk = np.where(wk > 0, c._unit_sediment_discharge(
                dk, np.broadcast_to(np.asarray(S_p, float).reshape(-1), dk.shape)), 0.0)
            Qf = self.intermittency * W * (wk * qk).sum(axis=0).reshape(np.shape(h))
        # width: widening by the bank stress in excess of its threshold, narrowing
        # by the bed load that the bank zone does not carry. With ``channel_blend``
        # a channel blends into its floodplain (AW, 2026-11-29), in two ways. The bank that these laws
        # see is the mean height of the floodplain above the channel's bed, over
        # the ground that is higher than the bed: the bank height plus s where
        # the bed lies below the bank top, the floodplain's lowest ground (1e-9
        # m: a guard for the division where there is none). And both laws act in the measure chi in which the
        # channel carries more bed material per unit width than its floodplain
        # does in the mean: 1 where the floodplain carries none, 0 where the two
        # carry alike, which is where the channel has vanished into it.
        if rel > 0 and self.channel_blend:
            self._even_bands_only()
            # (the ground from H to H + 2 s above the bed: H + s where H >= 0)
            Hb = (np.maximum(H + 2.0 * rel, 0.0) ** 2 - np.maximum(H, 0.0) ** 2) / (4.0 * rel)
        else:
            Hb = Hp
        Hb = np.maximum(Hb, 1e-9)
        with np.errstate(divide="ignore", invalid="ignore"):
            chi = None if lean else np.where(q_bed > 0, np.clip(
                1.0 - Qf / (self.intermittency * W) / np.where(q_bed > 0, q_bed, 1.0),
                0.0, 1.0), 1.0)
        tau_beta = c.rho * c.g * R_c * S_c / (1.0 + c.epsilon)
        widening = 2.0 * np.minimum(h, Hb) / Hb \
            * self._bank_excess(tau_beta)                   # per unit k_w
        narrowing = (q_bed - _flowing(dry, c._unit_sediment_discharge(
            R_q / (1.0 + c.epsilon), S_c), 0.0)) / (4.0 * (1.0 - self.lambda_p) * Hb)
        dbdt = self.intermittency * (self.k_w * widening - self.k_n * narrowing)
        if self.channel_blend:
            dbdt = chi * dbdt
        if only_width:
            return dict(dbdt=dbdt, widening=widening, narrowing=narrowing, chi=chi,
                        bank_seen=Hb)
        E = h + hy["head"]
        if self._energy_floor is not None and self.flow_parts != "two":
            # (two flows: each part's own floor, on ``lc`` and ``lf``)
            # trial (2026-12-04): see _floor_table. It replaced the fading of
            # the velocity head by the factor of the local partial inertia
            # technique (docs/NOTE-velocity-head-fade.md; removed 2026-12-04)
            if np.size(h) == self._n and Q is self._Qn and B is self._Bn and floor:
                E = E - self._floor_drop(h, E, Hp, b, self._energy_floor)[0]
        Qc = self.intermittency * b * q_bed
        h_d = _flowing(dry, h, 1.0)
        X = _flowing(dry, self.Xi * Qc * (h - Hp) / (b * h_d), 0.0)
        relax = _flowing(dry, self.Xi * Qc / (b * h_d), 0.0)   # X per unit of h - H
        if self._reset_rate and self._agg_rate is not None and np.size(h) == self._n:
            # trial (2026-12-07; docs/analysis-aggradation-observations, the
            # three-level design): threads reset by avulsion after filling by
            # about one thread depth, as a rate: the bank height relaxes toward
            # the depth at the rate of the channel's rise over the depth (the
            # rise of the last accepted part, lagged), added to the exchange's
            # own. In the units of relax: rate (1 - lambda) b (B - b) / B.
            r = self._agg_rate / np.where(h > 0, h, np.inf)
            extra = _flowing(dry, r * (1.0 - self.lambda_p) * b * np.maximum(B - b, 0.0) / B, 0.0)
            relax = relax + extra
            X = X + extra * (h - Hp)
        # the part of the channel's load that stands above its banks, and the
        # concentration of that layer as a multiple of the channel's mean. The
        # height of the banks as a part of the depth is taken no greater than
        # one, Hp / max(h, Hp), which the profile does (no layer above the
        # banks where the flow is no deeper): bounded where the depth falls to
        # zero (and zero with no banks). With no discharge the Rouse number is
        # without bound and the load lies at the bed: no load and no layer.
        if rouse:
            top, lift = c.load_above(np.where(Hp > 0, Hp / np.where(Hp > 0, np.maximum(h, Hp), 1.0),
                                              0.0), R_c, S_c)
        else:
            top, lift = None, None
        with np.errstate(divide="ignore", invalid="ignore"):
            share = np.where(Qc + Qf > 0, Qf / np.where(Qc + Qf > 0, Qc + Qf, 1.0), 0.0)
        fit = {k: hy[k] for k in ("lam",) if k in hy}     # scaled: h / S
        if self._friction_fit is not None and self._fit_exact():
            # the fitted weight's length X / (kappa S) (``_fit_length``)
            f = self._fit_ratio(h, Hp, b, Q, B)[0]
            fit["hfit"] = h * f
            if "lam" in fit:
                fit["lam"] = fit["lam"] * f
        return dict(S=S_f, S_channel=S_c, S_floodplain=S_p, E=E, Qc=Qc, Qf=Qf, X=X,
                    relax=relax,
                    y=y, dbdt=dbdt, chi=chi, bank_seen=Hb,
                    widening=widening, narrowing=narrowing, phi=hy["phi"],
                    top=top, lift=lift, share=share, Rc=R_c, Rf=R_f, W=W,
                    **fit, **two)

    def _least_width(self, H):
        """The least width of a channel with bank height ``H``: twice that height."""
        return 2.0 * np.maximum(H, 0.0)

    def _floor_on(self):
        """Whether the relief floor acts (``_relief_floor``, and a relief s > 0)."""
        return bool(self._relief_floor) and self._floodplain_relief > 0

    def _check_floor(self, width, channel_blend, flow_parts, stability_floor):
        """What the relief floor is written for, and a clear error elsewhere,
        naming what to set: it is never quietly left off."""
        s = self._floodplain_relief
        off = ("pass floodplain_relief=0 (a flat floodplain, no floor) or "
               "relief_floor=False (the relief alone)")
        if width == "fixed":
            raise ValueError(
                'the relief floor (relief_floor=True, the default; floodplain_relief = '
                '%.4g m) is not written for width="fixed": it holds the width at 20 s and '
                'would change the declared widths. To fix this, %s.' % (s, off))
        if channel_blend:
            raise ValueError(
                "the relief floor (relief_floor=True, the default; floodplain_relief = "
                "%.4g m) is not written for channel_blend: it erases no channel, and the "
                "blend removes them where chi comes to zero. To fix this, %s." % (s, off))
        if flow_parts == "two" and stability_floor is not None:
            raise ValueError(
                'the floor per part (flow_parts="two" with stability_floor) is not '
                "written for a floodplain with relief (floodplain_relief = %.4g m, the "
                "default is 0.1 m): its floodplain is not a rectangle "
                "(docs/analysis-floor-per-part/NOTES.md). To fix this, pass "
                "floodplain_relief=0, or stability_floor=None." % s)
        self._floor_width()

    def _floor_width(self):
        """The relief floor's width b_r [m]: ``_relief_floor_width``, or 20 s.
        A ValueError where it reaches 0.99 of a node's valley (the width at which
        a channel is erased without the floor): no cap is put on it (AW,
        2026-12-08: the treatment of very narrow valleys is his)."""
        s = self._floodplain_relief
        r = 20.0 * s if self._relief_floor_width is None else float(self._relief_floor_width)
        wide = np.flatnonzero(r >= 0.99 * self._Bn)
        if wide.size:
            j = int(wide[0])
            raise ValueError(
                "the relief floor's width b_r = %.4g m (s = %.4g m) reaches 0.99 of the "
                "valley at node %d (B = %.4g m; %d nodes in all): the floor is not "
                "written for valleys this narrow, and is not capped. To fix this, pass "
                "a smaller floodplain_relief (b_r is 20 times it), floodplain_relief=0 "
                "(a flat floodplain, no floor) or relief_floor=False (the relief alone)."
                % (r, s, j, float(self._Bn[j]), wide.size))
        return r

    def _lift_to_floor(self):
        """Put every cell with no channel, or with banks lower than the relief s,
        at the floor (``_relief_floor``): bank height s, width the larger of its
        own and b_r (b_r where it had none), the mean of thalweg and floodplain
        over the valley kept (the bed material) and the water surface kept; then
        no cell is marked as having none. Returns the number of cells moved."""
        s = self._floodplain_relief
        B = self._Bn
        H = self.z_f - self.z_t
        closed = (np.zeros(self._n, bool) if self._closed is None
                  else np.asarray(self._closed, bool))
        low = closed | (H < s * (1.0 - 1e-9))   # (rounding at the floor is not moved)
        if low.any():
            b = np.where(closed, self._floor_width(), np.maximum(self.b, self._floor_width()))
            mean = (self.b * self.z_t + (B - self.b) * self.z_f) / B
            surface = self.z_t + self.h
            zf = mean + s * b / B
            zt = zf - s
            self.z_f = np.where(low, zf, self.z_f)
            self.z_t = np.where(low, zt, self.z_t)
            self.b = np.where(low, b, self.b)
            self.h = np.where(low & (self._Qn > 0), np.maximum(surface - self.z_t, 0.0), self.h)
        self._closed = np.zeros(self._n, bool)
        return int(low.sum())

    def _nucleus(self, j, S):
        """The smallest channel that does not heal in cell ``j``, which has none:
        a rectangular channel cut into the valley floor, with its share of the
        water by conveyance at the friction slope ``S``. Bank heights are scanned
        upwards from a hundredth of the depth of the water over the floor; at the
        first at which some width from twice the bank height to 0.99 of the
        valley's has banks that retreat (stress above their threshold) and
        widening no less than narrowing, the channel is that bank height at the
        widest such width (the balance that holds). Returns bank
        height, width and flow depth, or ``None``: no such channel up to thirty
        times the water's depth, or the widest is the valley's."""
        Q, B, y0 = self._Qn[j], self._Bn[j], self.h[j]
        for H in y0 * 10.0 ** np.linspace(-2.0, 1.5, 36):
            bs = np.exp(np.linspace(np.log(2.0 * H), np.log(0.99 * B), 120))
            if not bs[0] < bs[-1]:
                return None
            o = np.ones_like(bs)
            h = self._face_depth(H * o, bs, B * o, Q * o, S * o, (y0 + H) * o)
            sec = self._section(h, H * o, bs, Q=Q * o, B=B * o, only_width=True)
            ok = (sec["dbdt"] >= 0) & (sec["widening"] > 0)
            if self.channel_blend:
                ok = ok & (sec["chi"] >= 2.0 * self._chi_gone)
            pos = np.flatnonzero(ok)
            if pos.size:
                k = pos[-1]
                return None if k == bs.size - 1 else (H, bs[k], h[k])
        return None

    def _bank_excess(self, tau_beta):
        """The bank stress in excess of its threshold, to which widening is
        proportional: zero at and below the threshold, or tapered below a join
        (``bank_taper_exponent``)."""
        tc, p = self._tau_c, self.bank_taper_exponent
        if p is None:
            return np.maximum(tau_beta - tc, 0.0)
        tj = tc * p / (p - 1.0)
        return np.where(tau_beta >= tj, tau_beta - tc,
                        (tj - tc) * (np.maximum(tau_beta, 0.0) / tj) ** p)

    def _section_with_partials(self, h, H, b, b_old, dt):
        """The section at ``(h, H)`` with the width ``b`` on its own equation, and
        the derivatives of each of its outputs, and of the width, with respect to
        ``h`` and to ``H`` *with the width following* (forward differences, the width
        equation solved again at each; every output of a cell depends on that cell's
        own state alone).

        The width is differenced through its root and not through the terms of its
        equation: with fast banks the bank stress sits within a part in a million or
        less of its threshold, and a difference of the widening rate itself would
        step across that threshold."""
        s0 = self._section(h, H, b)
        # at no discharge the section is E = h and nothing else, at any depth:
        # the differences are taken there over a step of 1e-7 m (depth zero)
        dh = np.where(self._Qn == 0, 1e-7, 1e-7 * h)
        keys = ("S", "E", "Qc", "Qf", "X", "relax", "phi", "top", "lift", "share")
        if self._face_rule == "law":
            keys = keys + ("S_channel", "S_floodplain", "Rc", "W")
        if "lc" in s0:                         # flow_parts="two"
            keys = keys + ("lc", "lf", "Sc2", "Sf2")
        if "Sb2" in s0:                        # split_weight="fitted"
            keys = keys + ("Sb2", "lam2")
        if "hfit" in s0:                       # the fitted weight's length (``_fit_length``)
            keys = keys + ("hfit",)
        d = {}
        for name, h1, H1 in (("h", h + dh, H), ("H", h, H + dh)):
            b1 = self._width(h1, H1, b, b_old, dt)
            s1 = self._section(h1, H1, b1)
            d[name] = {k: (s1[k] - s0[k]) / dh for k in keys}
            d[name]["b"] = (b1 - b) / dh
        if "lc" in s0:                         # and with respect to sigma
            sig0 = self._sig_now
            ds = 1e-7 * np.maximum(np.abs(sig0), 1e-6)
            self._sig_now = sig0 + ds
            try:
                b1 = self._width(h, H, b, b_old, dt)
                s1 = self._section(h, H, b1)
            finally:
                self._sig_now = sig0
            d["sig"] = {k: (s1[k] - s0[k]) / ds for k in keys}
            d["sig"]["b"] = (b1 - b) / ds
        return s0, d

    # ------------------------------------------------------------------ #
    # The system: channel balance, floodplain balance, step backwater
    # ------------------------------------------------------------------ #

    def _boundary(self, zt, H, b):
        """Downstream boundary of the flow at the outlet node."""
        o = self._out
        zt_bl = self.z_bl - max(H[o], 0.0)                 # thalweg at base level
        if isinstance(self.water_level, str):
            if self.water_level != "normal":
                raise ValueError("water_level must be an elevation or 'normal'")
            return "normal", zt_bl, None
        h_b = float(self.water_level) - zt_bl
        if not h_b > 0:
            raise ValueError("the water level at base level is not above the "
                             "thalweg there")
        # the level as the outlet node's section feels it (``_felt``): at the
        # depth h_s on its subcritical branch, its energy head that felt
        h_s, E_felt, E_s = self._base_level_felt(H, b)
        sb = self._section(np.array([h_s]), H[o:o + 1], b[o:o + 1],
                           self._Qn[o:o + 1], self._Bn[o:o + 1])
        E_b = sb["E"][0]
        if self._energy_floor is not None and self.flow_parts != "two":
            # the level's energy as the outlet node's (two flows: ``_outlet_two``)
            E_b -= self._floor_drop(np.full(self._n, h_s), np.full(self._n, E_b),
                                    np.maximum(H, 0.0), b, self._energy_floor)[0][o]
        E_b += E_felt - E_s
        return "level", zt_bl + E_b, sb["S"][0]

    def _base_level_felt(self, H, b):
        """The water level given at base level as the outlet node's section
        feels it there (:meth:`_felt`), the thalweg one bank height below
        ``z_bl``: the depth of the section on its subcritical branch [m], the
        specific energy felt [m], and the specific energy at that depth [m]."""
        o = self._out
        Hp = np.maximum(H[o:o + 1], 0.0)
        h_b = float(self.water_level) - (self.z_bl - Hp[0])
        h_s, E_f, E_s = self._felt(np.array([h_b]), Hp, np.asarray(b[o:o + 1], float),
                                   self._Qn[o:o + 1], self._Bn[o:o + 1])
        return h_s[0], E_f[0], E_s[0]

    def _face_depth(self, H, b, B, Q, S, guess):
        """Flow depth at which the section of bank height ``H``, channel width ``b``
        and valley width ``B`` carries ``Q`` at the friction slope ``S``: Newton's
        method in the logarithm of the depth, from ``guess``, and bisection where
        that does not arrive."""
        if self.hydraulics_form == "scaled":
            return self._face_depth_scaled(H, b, B, Q, S, guess)
        Hp = np.maximum(H, 0.0)
        target = np.log(Q / np.sqrt(S))

        def f(x):
            fl = self._flow(np.exp(x), Hp, b, Q, B)
            return np.log(fl[4] + fl[7]) - target

        x = np.log(guess)
        fx = f(x)
        for _ in range(60):
            if np.all(np.abs(fx) < 1e-13):
                break
            slope = (f(x + 1e-6) - fx) / 1e-6
            with np.errstate(divide="ignore", invalid="ignore"):
                step = np.clip(np.nan_to_num(-fx / slope), -2.0, 2.0)
            x = x + step
            fx = f(x)
        bad = ~(np.abs(fx) < 1e-11)
        if bad.any():                                      # conveyance rises with depth
            lo, hi = np.log(guess) - 14.0, np.log(guess) + 14.0
            for _ in range(100):
                mid = 0.5 * (lo + hi)
                up = f(mid) < 0
                lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
            x = np.where(bad, 0.5 * (lo + hi), x)
        return np.exp(x)

    def _face_depth_scaled(self, H, b, B, Q, S, guess):
        """:meth:`_face_depth` in the scaled form: the section carries Q at the
        friction slope S where eta**(5/3) kappa(eta) = (sigma / S)**(1/2)
        (:meth:`_hydraulics_scaled`; sigma = 1), solved in x = ln eta by the
        same Newton's method and bisection, from ``guess / h_ref``. The depth
        is h_ref eta: zero where there is no discharge."""
        Hp = np.maximum(H, 0.0)
        h_ref = self._reference_depth(Q, b)
        target = -0.5 * np.log(S)

        def f(x):
            c = self._conveyance_scaled(h_ref * np.exp(x), Hp, b, B)
            return (5 / 3.0) * x + np.log(c["k_c"] + c["k_f"]) - target

        x0 = np.log(guess / h_ref)
        x = x0
        fx = f(x)
        for _ in range(60):
            if np.all(np.abs(fx) < 1e-13):
                break
            slope = (f(x + 1e-6) - fx) / 1e-6
            with np.errstate(divide="ignore", invalid="ignore"):
                step = np.clip(np.nan_to_num(-fx / slope), -2.0, 2.0)
            x = x + step
            fx = f(x)
        bad = ~(np.abs(fx) < 1e-11)
        if bad.any():                                      # conveyance rises with depth
            lo, hi = x0 - 14.0, x0 + 14.0
            for _ in range(100):
                mid = 0.5 * (lo + hi)
                up = f(mid) < 0
                lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
            x = np.where(bad, 0.5 * (lo + hi), x)
        return h_ref * np.exp(x)

    _face_keys = ("Qc", "Qf", "phi", "top", "lift")

    def _base_level_section(self, H, b):
        """The section at base level, where the reach from the outlet node to
        a water level given there is a reach like the others (the fitted
        weight with ``_outlet_fit``): the outlet node's own channel, banks and
        valley, its thalweg one bank height below ``z_bl``, at the depth at
        which it feels the given water surface (:meth:`_base_level_felt`).
        Base level is a boundary: nothing of it is solved for.
        Returns its depth [m] and its section (arrays of one), or None where
        that reach is not such a reach (normal flow at the outlet, or no
        fitted weight): the face below the outlet node is then the node's own."""
        if not (self._friction_fit is not None and self._outlet_fit and self._face_fit
                and self._energy_form == "step") or isinstance(self.water_level, str):
            return None
        o = self._out
        h_b = self._base_level_felt(H, b)[0]           # on its subcritical branch
        return h_b, self._section(np.array([h_b]), H[o:o + 1], b[o:o + 1],
                                  self._Qn[o:o + 1], self._Bn[o:o + 1], rouse=False)

    def _face_slope(self, zt, s):
        """Energy slope at the face below every node but the outlet: the drop of
        the energy line (thalweg ``zt`` plus the specific energy of the section
        ``s``) from that node to the node below, over their distance."""
        i, dn = self._inn, self._down[self._inn]
        level = zt + s["E"]
        return (level[i] - level[dn]) / self._Ldown[i]

    def _faces(self, h, H, b, s, Sf, d=None):
        """The section at the face below every node, from which the sediment that
        crosses the face is computed. The state of a cell (thalweg, floodplain,
        channel width) is that of its center, and it changes linearly from one
        center to the next: the face, halfway, has the mean bank height, channel
        width and valley width of its two cells. Its energy slope is ``Sf``, the
        drop of the energy line between the two centers over their distance
        (:meth:`_face_slope`), and its flow depth is the one at which that section
        carries the discharge at that slope. Below the outlet node there is no
        second center, and the section is the node's own; or, with the rule
        "law" where the reach to base level is a reach like the others, base
        level stands as the cell below (:meth:`_base_level_section`).

        Returns the sections (arrays over nodes; the keys of ``_face_keys``) and,
        with the partials ``d`` of the node sections, their derivatives with
        respect to ``h`` and ``H`` of the node itself (``"own"``) and of the node
        below (``"dn"``), the widths following."""
        i, dn = self._inn, self._down[self._inn]
        # below a confluence the cell below is shared: each face above it takes
        # that cell's channel and valley widths by its share of the discharge
        # arriving there (1 where one node stands above)
        wq = self._q_share[i]
        # A cell with no channel is one layer, whether its channel filled or grew
        # to the width of its valley (AW, 2026-11-30): the width it carries is a
        # label and must not be seen. At a face between such a cell and a cell
        # with a channel, the channel keeps its own width and loses its banks
        # over the half cell (the mean bank height, one of them zero).
        closed = self._closed_fixed if self._closed_fixed is not None else np.zeros(self._n, bool)
        au = self._face_upwind                             # weight of the cell above
        if self._face_rule == "centers":
            # the capacities of the two cells' own sections, weighted; of the
            # cell below, the share that this face's discharge is of its own
            sf = {k: s[k].copy() for k in self._face_keys}
            for k in self._face_keys:
                sf[k][i] = au * s[k][i] + (1.0 - au) * wq * s[k][dn]
            if d is None:
                return sf, None
            zero = {k: np.zeros(self._n) for k in self._face_keys}
            dF = {"own": {"z": zero}, "dn": {"z": zero}}
            for name in ("h", "H"):
                dF["own"][name], dF["dn"][name] = {}, {}
                for k in self._face_keys:
                    own = d[name][k].copy()
                    own[i] = au * d[name][k][i]
                    below = np.zeros(self._n)
                    below[i] = (1.0 - au) * wq * d[name][k][dn]
                    dF["own"][name][k], dF["dn"][name][k] = own, below
            return sf, dF
        elif self._face_rule == "law":
            # The face has the shape of the transport law (AW, 2026-12-02).
            # What the law is a function of (the channel's width, hydraulic
            # radius and slope; the floodplain's) is carried to the face from
            # three cells, and the law is applied there. Widths, the channel's
            # hydraulic radius and slopes are carried as the cell's own times
            # ratios, by ``_face_kappa``, so that none can be negative; the
            # floor ``_face_log_floor`` keeps the ratios finite where one is
            # zero.
            c, e, ka = self.closure, self._face_log_floor, self._face_kappa
            rel = self._floodplain_relief
            # Base level as the cell below the outlet node (AW, 2026-12-04): a
            # fixed boundary, whose section stands in the place of a cell's
            # (``_base_level_section``). It is held here as one more entry
            # after the nodes', and the outlet node joins the nodes with a
            # cell below.
            n, o = self._n, self._out
            ghost = self._base_level_section(H, b)
            if ghost is not None:
                h_b, sb = ghost
                i, dn, wq = np.append(i, o), np.append(dn, n), np.append(wq, 1.0)
                closed = np.append(closed, False)
            up = self._up_one[i]
            one = up >= 0
            upc = np.where(one, up, i)
            plain = closed[i] | closed[dn] | closed[upc]
            wa = np.where(plain, 0.0, np.where(one, 0.5 * (1.0 - ka), 0.0))
            wb = np.where(plain, 0.0, np.where(one, 0.5 * (1.0 + ka), 1.0))
            # The step from the cell above counts by the part of the node's
            # discharge that the cell above carries, q = Q_u / Q_i, the rest
            # of its weight going to the step to the cell below: 1 along a
            # reach of one discharge, and towards 0 where the cell above
            # dries, the limit in which the face is carried as at a head, from
            # the cell and the cell below (a ratio to a cell whose depth falls
            # with its discharge has no finite limit; docs/analysis-section-below)
            Qi = self._Qn[i]
            qa = np.where(Qi > 0, np.minimum(self._Qn[upc] / np.where(Qi > 0, Qi, 1.0), 1.0), 1.0)
            wa, wb = wa * qa, wb + wa * (1.0 - qa)
            # With a fitted friction weight psi (``_friction_fit``) the reach
            # of the two neighbors is scaled by 2 (1 - psi) of the reach below
            # the node: all of it where the reach resolves the backwater
            # (psi = 1/2), none where the reach is at the normal flow of its
            # upper node (psi = 1), whose section is then the face's own.
            # Without this the bed is half a cell out of place on long cells
            # (gap to the base model 0.97 m against 0.012 m, 2026-12-03).
            fitted = self._friction_fit is not None and self._face_fit
            wa0, wb0 = wa, wb
            if fitted:
                psi_f, dpsi_f, cu_f, cd_f, lam_f, S_f = self._fitted_weight(s, h)
                if ghost is not None:          # the weight of the reach to base level
                    psi_f[o], dpsi_f[o], cu_f[o], cd_f[o] = _fitted_pair(
                        lam_f[o], S_f[o], sb.get("hfit", np.array([h_b]))[0] / sb["S"][0], sb["S"][0],
                        self._friction_fit * self._Ldown[o] * 0.5, self._Qn[o] == 0)
                theta = 2.0 * (1.0 - psi_f[i])
                wa, wb = wa0 * theta, wb0 * theta

            def carried(x, share, width=False):
                xi, xu, xd = x[i], x[upc], share * x[dn]
                if self._face_ratio == "bounded" or (width and self._face_ratio == "bounded_width"):
                    # each ratio of two cells as twice the one over their
                    # sum: the same to first order in their difference, and
                    # never more than 2, whatever a neighbor falls to (a
                    # channel that fills falls to a width of millimeters, and
                    # the plain ratio to it is without bound)
                    sa, sb = xi + xu + 2.0 * e, xd + xi + 2.0 * e
                    E = (2.0 * (xi + e) / sa) ** wa * (2.0 * (xd + e) / sb) ** wb
                    return xi * E, (E * (1.0 + xi * (wa * (1.0 / (xi + e) - 1.0 / sa) - wb / sb)),
                                    xi * E * wb * (1.0 / (xd + e) - 1.0 / sb) * share,
                                    -xi * E * wa / sa), \
                        xi * E * (wa0 * np.log(2.0 * (xi + e) / sa) + wb0 * np.log(2.0 * (xd + e) / sb))
                E = ((xi + e) / (xu + e)) ** (0.5 * wa) * ((xd + e) / (xi + e)) ** (0.5 * wb)
                return xi * E, (E * (1.0 + 0.5 * (wa - wb) * xi / (xi + e)),
                                0.5 * wb * xi * E / (xd + e) * share,
                                -0.5 * wa * xi * E / (xu + e)), \
                    xi * E * 0.5 * (wa0 * np.log((xi + e) / (xu + e)) + wb0 * np.log((xd + e) / (xi + e)))

            # the floodplain's law is a function of the depth of the water
            # over it, which is carried as it stands, the water surface minus
            # the bank top: linearly, and negative where the floodplain is dry
            # (a ratio of depths has no meaning across the water's edge)
            over = h - np.maximum(H, 0.0)
            # each quantity of the cells, with that of base level after them
            cells = {key: s[key] for key in ("W", "Rc", "S_channel", "S_floodplain")}
            cells["b"] = b
            if ghost is not None:
                cells = {key: np.append(v, sb[key][0] if key != "b" else b[o])
                         for key, v in cells.items()}
                over = np.append(over, h_b - max(H[o], 0.0))
            yF = over[i] + 0.5 * (wa * (over[i] - over[upc]) + wb * (over[dn] - over[i]))
            gy = (1.0 + 0.5 * (wa - wb), 0.5 * wb, -0.5 * wa)
            ty = 0.5 * (wa0 * (over[i] - over[upc]) + wb0 * (over[dn] - over[i]))   # d yF / d theta
            sf = {k: s[k].copy() for k in self._face_keys}
            parts = {}
            for k, (kw, kR, kS) in (("Qc", ("b", "Rc", "S_channel")),
                                    ("Qf", ("W", "over", "S_floodplain"))):
                wF, gw, tw = carried(cells[kw], wq, width=True)
                SF, gS, tS = carried(cells[kS], 1.0)
                if k == "Qc":
                    RF, gR, tR = carried(cells[kR], 1.0)
                    R_w = 0.0
                elif rel > 0:
                    # a floodplain with relief: the law at the face as at a
                    # cell (``_section``), the mean over the bands, each a wide
                    # flow at its own depth, the depth over the bank top
                    # carried to the face less the band's height above it
                    ds, wk = self._wet_band_points(yF, rel)
                    on_k = wk > 0
                    Sk = np.broadcast_to(SF, ds.shape)
                    qk = np.where(on_k, c._unit_sediment_discharge(ds, Sk), 0.0)
                    q = (wk * qk).sum(axis=0)
                    wet = yF > 0.0
                    sf[k][i] = self.intermittency * wF * q
                    if d is not None:
                        on = wet & (self._Qn[i] > 0)
                        with np.errstate(divide="ignore", invalid="ignore"):
                            qRk = np.where(on_k, (c._unit_sediment_discharge(ds * (1 + 1e-7), Sk) - qk)
                                           / (1e-7 * ds), 0.0)
                            qSk = np.where(on_k, (c._unit_sediment_discharge(ds, Sk * (1 + 1e-7)) - qk)
                                           / (1e-7 * Sk), 0.0)
                        # (the wet part's edge moves with the depth, where the
                        # band's load is zero: it adds nothing to the derivative)
                        qR = np.where(on, (wk * qRk).sum(axis=0), 0.0)
                        qS = np.where(on, (wk * qSk).sum(axis=0), 0.0)
                        parts[k] = ((kw, self.intermittency * q, gw, tw),
                                    (kR, self.intermittency * wF * qR, gy, ty),
                                    (kS, self.intermittency * wF * qS, gS, tS))
                    continue
                else:
                    yp = np.maximum(yF, 0.0)
                    if c.hydraulic_radius:
                        RF = wF * yp / (wF + 2.0 * yp)
                        R_y, R_w = (wF / (wF + 2.0 * yp)) ** 2, 2.0 * (yp / (wF + 2.0 * yp)) ** 2
                    else:
                        RF, R_y, R_w = yp, 1.0, 0.0
                    gR = tuple(R_y * g for g in gy)
                    tR = R_y * ty
                wet = RF > 0
                Rs = np.where(wet, RF, 1.0)
                q = np.where(wet, c._unit_sediment_discharge(Rs, SF), 0.0)
                sf[k][i] = self.intermittency * wF * q
                if d is not None:
                    # below a node with no discharge the slope carried to the
                    # face is zero, where the law and its derivatives are zero
                    on = wet & (self._Qn[i] > 0)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        qR = np.where(on, (c._unit_sediment_discharge(Rs * (1 + 1e-7), SF) - q) / (1e-7 * Rs), 0.0)
                        qS = np.where(on, (c._unit_sediment_discharge(Rs, SF * (1 + 1e-7)) - q) / (1e-7 * SF), 0.0)
                    parts[k] = ((kw, self.intermittency * (q + wF * qR * R_w), gw, tw),
                                (kR, self.intermittency * wF * qR, gR, tR),
                                (kS, self.intermittency * wF * qS, gS, tS))
            if d is None:
                return sf, None
            names = tuple(k for k in ("h", "H", "sig") if k in d)    # sig: flow_parts="two"
            d = {name: dict(d[name]) for name in names}
            d["h"]["over"], d["H"]["over"] = np.ones(self._n), -(H > 0).astype(float)
            if "sig" in d:
                d["sig"]["over"] = np.zeros(self._n)
            # the depth, friction slope and change of depth of each cell, for
            # d rho = c (S dh - h dS) of the fitted weight (``_fitted_pair``)
            h_cells, S_cells, cell_d = h, s["S"], d
            dh_cells = {name: (np.ones if name == "h" else np.zeros)(self._n) for name in names}
            fx = "hfit" in s                   # the fitted length's depth X (``_fit_length``)
            if fx:
                h_cells = s["hfit"]
                dh_cells = {name: d[name]["hfit"] for name in names}
            if ghost is not None:
                # the section at base level follows the outlet node's banks
                # (with them its thalweg, and so its depth) and its width
                eH, eb = 1e-7 * h_b, 1e-7 * b[o]
                H1, b1 = np.array(H, float), np.array(b, float)
                H1[o] += eH
                b1[o] += eb
                (hH, sH), (hw, sw) = self._base_level_section(H1, b), self._base_level_section(H, b1)
                keys = ("W", "Rc", "S_channel", "S_floodplain", "S") + (("hfit",) if fx else ())
                by_H = {key: (sH[key][0] - sb[key][0]) / eH for key in keys}
                by_b = {key: (sw[key][0] - sb[key][0]) / eb for key in keys}
                by_H["b"], by_b["b"] = 0.0, 1.0
                # its depth (the level as the section feels it, ``_felt``)
                dh_H, dh_b = (hH - h_b) / eH, (hw - h_b) / eb
                by_H["over"], by_b["over"] = dh_H - float(H[o] > 0), dh_b
                cell_d = {name: {key: np.append(d[name][key],
                                                (by_H[key] if name == "H" else 0.0)
                                                + by_b[key] * d[name]["b"][o])
                                 for key in by_H} for name in names}
                h_cells, S_cells = np.append(h_cells, h_b), np.append(S_cells, sb["S"][0])
                # its depth follows the bank height and the width
                dh_cells = {name: np.append(dh_cells[name], (dh_H if name == "H" else 0.0)
                                            + dh_b * d[name]["b"][o]) for name in names}
                if fx:             # and so does its X
                    h_cells = np.append(s["hfit"], sb["hfit"][0])
                    dh_cells = {name: np.append(d[name]["hfit"], (by_H["hfit"] if name == "H" else 0.0)
                                                + by_b["hfit"] * d[name]["b"][o]) for name in names}
            zero = {k: np.zeros(self._n) for k in self._face_keys}
            dF = {"own": {"z": zero}, "dn": {"z": zero}, "up": {"z": zero}}
            for name in names:
                for side in dF:
                    dF[side][name] = {}
                for k in self._face_keys:
                    own = d[name][k].copy()
                    below, above = np.zeros(self._n), np.zeros(self._n)
                    if k in parts:
                        own[i] = 0.0
                        for key, dQ, g, t in parts[k]:
                            own[i] += dQ * g[0] * cell_d[name][key][i]
                            below[i] += dQ * g[1] * cell_d[name][key][dn]
                            above[i] += dQ * g[2] * cell_d[name][key][upc]
                        if fitted:             # through theta, of the reach's two nodes
                            dQ_theta = sum(dQ * t for _, dQ, _, t in parts[k])
                            c_r = -2.0 * dpsi_f[i]
                            for cell, side, c in ((i, own, cu_f[i]), (dn, below, cd_f[i])):
                                side[i] += dQ_theta * c_r * c * (
                                    S_cells[cell] * dh_cells[name][cell]
                                    - h_cells[cell] * cell_d[name]["S"][cell])
                        if ghost is not None:  # base level is the outlet node's own
                            own[o] += below[o]
                            below[o] = 0.0
                    dF["own"][name][k], dF["dn"][name][k] = own, below
                    dF["up"][name][k] = above
            return sf, dF
        elif self._face_rule != "section":
            raise ValueError("_face_rule must be 'section', 'centers' or 'law'")
        w_own = np.where(closed[i] & ~closed[dn], 0.0, np.where(closed[dn] & ~closed[i], 1.0, au))
        w_dn = np.where(closed[i] & ~closed[dn], wq, np.where(closed[dn] & ~closed[i], 0.0, (1.0 - au) * wq))
        bf, Q = w_own * b[i] + w_dn * b[dn], self._Qn[i]
        if au == 0.5:                                      # the mean, as it was written
            Hf, Bf = 0.5 * (H[i] + H[dn]), 0.5 * (self._Bn[i] + wq * self._Bn[dn])
        else:
            Hf = au * H[i] + (1.0 - au) * H[dn]
            Bf = au * self._Bn[i] + (1.0 - au) * wq * self._Bn[dn]
        hf = self._face_depth(Hf, bf, Bf, Q, Sf, 0.5 * (h[i] + h[dn]))
        f0 = self._section(hf, Hf, bf, Q, Bf)
        sf = {k: s[k].copy() for k in self._face_keys}
        for k in self._face_keys:
            sf[k][i] = f0[k]
        if d is None:
            return sf, None
        P = {}
        for name, e, args in (("H", 1e-7 * hf, (Hf + 1e-7 * hf, bf, Sf)),
                              ("b", 1e-7 * bf, (Hf, bf + 1e-7 * bf, Sf)),
                              ("S", 1e-7 * Sf, (Hf, bf, Sf + 1e-7 * Sf))):
            h1 = self._face_depth(args[0], args[1], Bf, Q, args[2], hf)
            f1 = self._section(h1, args[0], args[1], Q, Bf)
            P[name] = {k: (f1[k] - f0[k]) / e for k in self._face_keys}
        L = self._Ldown[i]
        dF = {"own": {}, "dn": {}}
        for side, j, sign, wb, wH in (("own", i, 1.0, w_own, au), ("dn", dn, -1.0, w_dn, 1.0 - au)):
            dF[side]["z"] = {}                             # through the energy level
            for k in self._face_keys:
                arr = np.zeros(self._n)
                arr[i] = sign * P["S"][k] / L
                dF[side]["z"][k] = arr
            for name in ("h", "H"):
                dF[side][name] = {}
                for k in self._face_keys:
                    arr = d[name][k].copy() if side == "own" else np.zeros(self._n)
                    arr[i] = wb * P["b"][k] * d[name]["b"][j] \
                        + wH * (P["H"][k] if name == "H" else 0.0) \
                        + sign * P["S"][k] * d[name]["E"][j] / L
                    dF[side][name][k] = arr
        return sf, dF

    def _arriving(self, s, share=None):
        """What arrives in a cell from upstream, in all, and the part of it that
        arrives on the floodplain, from the sections ``s`` at the faces below the
        nodes (:meth:`_faces`). Across a face the channel's load stays in the
        channel and the floodplain's on the floodplain: the two cells share that
        section. Inside a cell, between the face above it and the face below, water
        moves sideways and takes sediment with it. Where the floodplain's share of
        the discharge, phi, falls from the one face to the other, that fraction of
        the floodplain's water, and of its load, returns to the channel. Where it
        rises, water leaves the channel from above its banks and carries the
        concentration of that layer (the Rouse profile; closure.load_above), and
        never more than the load that stands there. The supply at a head is
        divided by ``share``, the floodplain's part of the head section's own
        transport (default: that of ``s``)."""
        share = s["share"] if share is None else share
        inner = self._inner
        fu, fd = self._fu[inner], self._fd[inner]          # node -> node faces
        phi = s["phi"]
        pu, pd, Qcu, Qfu = phi[fu], phi[fd], s["Qc"][fu], s["Qf"][fu]
        back = pd < pu                                     # water returns to the channel
        with np.errstate(divide="ignore", invalid="ignore"):
            keep = np.where(back, pd / np.where(back, pu, 1.0), 1.0)      # of Qf
            leaves = np.where(back | (1.0 - pu < 1e-12), 0.0,
                              (pd - pu) / np.where(pu < 1.0, 1.0 - pu, 1.0))
        top, lift = s["top"][fu], s["lift"][fu]
        capped = lift * leaves > top                       # all that stands there
        out = np.where(capped, top, lift * leaves)         # of Qc
        Q_in = self._supply.copy()
        Qf_in = share * self._supply
        np.add.at(Q_in, fd, Qcu + Qfu)
        np.add.at(Qf_in, fd, keep * Qfu + out * Qcu)
        return dict(Q_in=Q_in, Qf_in=Qf_in, back=back, keep=keep, leaves=leaves,
                    capped=capped, out=out, pu=pu, pd=pd, Qcu=Qcu, Qfu=Qfu, lift=lift)

    def _system(self, zt, zf, h, b, zt_old, zf_old, b_old, dt, jacobian):
        """Residuals, each as an elevation [m], with the width ``b`` of every cell on
        its own equation (:meth:`_width`): the bed-material imbalance of the whole
        cell (channel and floodplain), that of the floodplain, and the energy
        equation of every node; and the Jacobian with respect to ``(z_t, z_f, h)``,
        the width following."""
        n = self._n
        lam, B, Lc = self.lambda_p, self._Bn, self._Lcell
        H = zf - zt
        if jacobian:
            s, d = self._section_with_partials(h, H, b, b_old, dt)
        else:
            s = self._section(h, H, b)
        c_B = dt / ((1.0 - lam) * B * Lc)                  # volume rate -> mean elevation
        c_f = dt / ((1.0 - lam) * (B - b) * Lc)            # -> floodplain elevation
        inner = self._inner
        fu, fd = self._fu[inner], self._fd[inner]          # node -> node faces
        # sediment crosses the faces: the sections there, not those of the centers
        i, dn, L = self._inn, self._down[self._inn], self._Ldown
        level = zt + s["E"]                                # energy line at the centers
        # (a state whose energy line rises across a face is not refused: at a
        # junction the weaker stream's energy head does rise, and along a reach
        # the flow equation itself brings it down)
        S_face = self._face_slope(zt, s)
        sf, dF = self._faces(h, H, b, s, S_face, d if jacobian else None)
        a = self._arriving(sf, s["share"])
        Q_in, Qf_in = a["Q_in"], a["Qf_in"]
        back, keep, leaves, capped, out = (a[k] for k in (
            "back", "keep", "leaves", "capped", "out"))
        pu, pd, Qcu, Qfu, lift = (a[k] for k in ("pu", "pd", "Qcu", "Qfu", "lift"))
        mean_old = (b_old * zt_old + (B - b_old) * zf_old) / B
        # the sources (rates of rise [m/s], backward Euler: at the end of the step)
        rise, rise_f, rise_f_b = self._source_rates(b)
        R_t = (b * zt + (B - b) * zf) / B - mean_old \
            + c_B * (sf["Qc"] + sf["Qf"] - Q_in) - dt * rise
        relaxed = self._exchange_relaxed
        capacity = self.sediment_partition == "capacity"
        net = sf["Qc"] + sf["Qf"] - Q_in                  # leaving less arriving
        if relaxed:
            # The exchange closes the gap between the bank top and the water surface
            # at the rate rho per time (migration at Xi's rate over the two stores):
            # with u = (b / B)(H - h), du/dt = -rho u + r, r what everything else
            # does to u. Over the step this is taken as that relaxation with r
            # steady, and not as the exchange's rate at the end of the step times
            # the step. With x = rho dt, E = exp(-x), phi = (1 - E) / x, and F0 the
            # floodplain's balance without the exchange (the exchange's own part
            # of the floodplain's change), the row is
            #     F0 phi + u (1 - phi) - u_old (E - phi) .
            # x -> 0: F0 + x (u + u_old) / 2, the exchange as a rate (trapezoid).
            # x -> infinity: u = -F0 / x, the bank top at the water surface but
            # for what the other fluxes do in a relaxation time: channel and
            # floodplain move as one (GRLP). The row never exceeds the sizes of F0
            # and u, whatever x.
            own = (s["share"] * (sf["Qc"] + sf["Qf"] - Q_in) if capacity
                   else sf["Qf"] - Qf_in)
            x_r = dt * s["relax"] * B / ((1.0 - lam) * b * (B - b))
            E = np.exp(-x_r)
            small = x_r < 1e-5
            xs = np.where(small, 1.0, x_r)
            phi = np.where(small, 1.0 - 0.5 * x_r, -np.expm1(-xs) / xs)
            dphi = np.where(small, -0.5 + x_r / 3.0, (E - phi) / xs)   # d phi / d x
            gap = np.maximum(H, 0.0) - h
            u = (b / B) * gap
            u_old = (b_old / B) * (np.maximum(zf_old - zt_old, 0.0) - self.h)
            F0 = (zf - zf_old) + c_f * own - dt * rise_f
            F = F0 * phi + u * (1.0 - phi) - u_old * (E - phi)
        else:
            own = (s["share"] * (sf["Qc"] + sf["Qf"] - Q_in) if capacity
                   else sf["Qf"] - Qf_in) - Lc * s["X"]
            # Either the floodplain's balance holds, or the cell has no channel and
            # is one surface (bank height zero): what arrives is then spread over
            # the valley by the whole-cell balance.
            F = (zf - zf_old) + c_f * own - dt * rise_f
        a = H
        self._last_net = sf["Qc"] + sf["Qf"] - Q_in        # leaving less arriving
        # which cells have no channel is held through the solve
        # (``_closed_fixed``); before the first step it is read from this state
        closed = (a < F) if self._closed_fixed is None else self._closed_fixed
        R_f = np.where(closed, a, F)
        w_a = closed.astype(float)
        if self._floor_on():
            # the relief floor (``_relief_floor``): every cell has a channel, and
            # its floodplain's row is min(H - s, F), rounded over a band; w_a is
            # its slope in H - s, the share of the bound in the rows below
            s_r = self._floodplain_relief
            R_f, w_a = _band_min(H - s_r, F, self._relief_floor_band * s_r)
        self._last_F, self._last_a = F, a
        kind, bc_a, bc_b = self._boundary(zt, H, b)
        o = self._out
        # every center carries the discharge at its energy slope: the drop of the
        # energy line from the node above to the node below (at a head, from the
        # head itself), less its friction slope times that distance
        # (``_energy_form``: or the standard step, or the two together)
        Lc2, w = L + self._L_up, self._w_up
        centered = self._energy_form == "centered"
        if centered and self.junction == "level":
            raise ValueError('junction="level" is a form of the standard step: '
                             '_energy_form must be "step"')
        G = np.zeros(n)
        if centered:
            np.add.at(G, fd, w * (level[fu] - level[fd]))
            G[i] += level[i] - level[dn] - s["S"][i] * Lc2[i]
            if kind == "level":
                G[o] += level[o] - bc_a - s["S"][o] * Lc2[o]
        else:
            fit, steps = self._friction_fit is not None, []
            fitted = None
            if fit:
                psi, dpsi, c_u, c_d, _, _ = fitted = self._fitted_weight(s, h)
            joined = self.junction == "level" and self._trib_end.size > 0
            if joined:                         # before the atoms: it sets their weight
                hv, sv = self._junction_below(h, H, b, fitted)
            e_r, e_c, e_E, e_S, e_bc = self._energy_atoms(kind, psi if fit else None, steps)
            np.add.at(G, e_r, e_E * level[e_c] + e_S * s["S"][e_c])
            if joined:
                t, part, _ = self._junction_rows(zt, h, H, b, s, hv, sv, fitted)
                G[t] += part
            if kind == "level":
                G[o] -= e_bc * bc_a
                if fit and self._outlet_fit and self._energy_form == "step":
                    out_add, out_S, out_g = self._fitted_outlet(s, h, H, bc_b, b)
                    G[o] += out_add
        if kind != "level":
            G[o] = s["S"][o] * L[o] - (zt[o] - bc_a)
        # where there is no discharge, the flow's limit: depth zero, the water
        # surface at the bed (``_section``)
        dry = self._Qn == 0
        G = np.where(dry, h, G)
        two = self.flow_parts == "two"
        if two:                                # the two parts' rows in place of G
            G, Gf, low = self._rows_two_system(zt, H, b, s, kind)
            res = np.concatenate([R_t, R_f, G, Gf])
        else:
            res = np.concatenate([R_t, R_f, G])
        if not jacobian:
            return res, s, None
        msz = (4 if two else 3) * n

        nodes = np.arange(n)
        rows, cols, vals = [], [], []

        def add(r, c, v):
            rows.append(r); cols.append(c); vals.append(v)

        def add_section(r, cell, f):
            """Rows ``r`` hold a function of the section of cells ``cell`` whose
            derivatives with respect to ``(h, H)`` are ``f(name)``: with respect to
            z_t it is minus that with respect to H, with respect to z_f plus it.
            (With ``flow_parts="two"`` also with respect to sigma, ``f("sig")``.)"""
            add(r, cell, -f("H")); add(r, n + cell, f("H")); add(r, 2 * n + cell, f("h"))
            if two:
                add(r, 3 * n + cell, f("sig"))

        def add_face(r, j, coef):
            """Rows ``r`` hold a function of the sections at the faces below nodes
            ``j``, with derivative ``coef[key]`` with respect to that section's
            ``key``: each face depends on its node and on the node below."""
            sides = [("own", j), ("dn", self._down[j])]
            if "up" in dF:
                sides.append(("up", self._up_one[j]))
            for side, cell in sides:
                ok = cell >= 0
                if not ok.any():
                    continue
                cf = {k: np.broadcast_to(v, np.shape(j))[ok] for k, v in coef.items()}
                add_section(r[ok], cell[ok], lambda name, side=side, cf=cf, ok=ok: sum(
                    cf[k] * dF[side][name][k][j[ok]] for k in cf))
                add(r[ok], cell[ok], sum(cf[k] * dF[side]["z"][k][j[ok]] for k in cf))

        # whole-cell balance (the width appears in the store as well as in the fluxes)
        add(nodes, nodes, b / B)
        add(nodes, n + nodes, (B - b) / B)
        add_section(nodes, nodes, lambda k: (zt - zf) / B * d[k]["b"])
        add_face(nodes, nodes, {"Qc": c_B, "Qf": c_B})
        add_face(fd, fu, {"Qc": -c_B[fd], "Qf": -c_B[fd]})
        # the sources: the mean rise reads the width through the channel's and
        # the floodplain's own sources, the floodplain's rise through a share
        # given for the channel (entered only where they are not zero, which
        # leaves the matrix of a run without them as it is, to the bit)
        q = self._sources
        if np.any(q["channel"] != q["floodplain"]):
            add_section(nodes, nodes, lambda k: -dt * (q["channel"] - q["floodplain"]) / B
                        * d[k]["b"])
        if np.any(rise_f_b != 0):
            add_section(n + nodes, nodes, lambda k: -dt * rise_f_b * d[k]["b"])
        # floodplain balance (and in the floodplain's own width, B - b)
        add(n + nodes, n + nodes, 1.0)
        if capacity:
            # the floodplain's part of the cell's gain or loss: its share, by the
            # cell's own section, of what leaves by the face below less what
            # arrives by the faces above
            add_section(n + nodes, nodes, lambda k: own * c_f / (B - b) * d[k]["b"]
                        - c_f * (0.0 if relaxed else Lc * d[k]["X"])
                        + c_f * net * d[k]["share"])
            add_face(n + nodes, nodes, {"Qc": c_f * s["share"], "Qf": c_f * s["share"]})
            add_face(n + fd, fu, {"Qc": -(c_f * s["share"])[fd],
                                  "Qf": -(c_f * s["share"])[fd]})
        else:
            add_section(n + nodes, nodes, lambda k: own * c_f / (B - b) * d[k]["b"]
                        - c_f * ((0.0 if relaxed else Lc * d[k]["X"])
                                 + self._supply * d[k]["share"]))
            add_face(n + nodes, nodes, {"Qf": c_f})
            # the floodplain's inflow depends on the face above (its two loads, its
            # phi, and the load above its banks) and on the phi of the face below
            with np.errstate(divide="ignore", invalid="ignore"):
                free = ~back & ~capped & (1.0 - pu >= 1e-12)   # out = lift * leaves
                f_pd = np.where(back, Qfu / np.where(back, pu, 1.0),
                                np.where(free, lift * Qcu
                                         / np.where(pu < 1.0, 1.0 - pu, 1.0), 0.0))
                f_pu = np.where(back, -pd * Qfu / np.where(back, pu, 1.0) ** 2,
                                np.where(free, -(1.0 - pd) * lift * Qcu
                                         / np.where(pu < 1.0, 1.0 - pu, 1.0) ** 2, 0.0))
            add_face(n + fd, fu, {
                "Qf": -c_f[fd] * keep, "Qc": -c_f[fd] * out, "phi": -c_f[fd] * f_pu,
                "lift": -c_f[fd] * Qcu * np.where(free, leaves, 0.0),
                "top": -c_f[fd] * Qcu * np.where(capped & ~back, 1.0, 0.0)})
            add_face(n + fd, fd, {"phi": -c_f[fd] * f_pd})
        # energy
        oa = np.array([o])
        if two:
            self._jacobian_two_system(add, add_section, s, d, kind, low)
        elif centered:
            add(2 * n + i, i, 1.0)
            add_section(2 * n + i, i, lambda k: (d[k]["E"] - d[k]["S"] * Lc2)[i])
            add(2 * n + i, dn, -1.0)
            add_section(2 * n + i, dn, lambda k: -d[k]["E"][dn])
            m = np.ones(fd.size, bool) if kind == "level" else fd != o
            add(2 * n + fd[m], fu[m], w[m])
            add_section(2 * n + fd[m], fu[m], lambda k: w[m] * d[k]["E"][fu[m]])
            add(2 * n + fd[m], fd[m], -w[m])
            add_section(2 * n + fd[m], fd[m], lambda k: -w[m] * d[k]["E"][fd[m]])
            if kind == "level":
                add(2 * n + oa, oa, 1.0)
                add_section(2 * n + oa, oa, lambda k: (d[k]["E"] - d[k]["S"] * Lc2)[oa])
        else:
            add(2 * n + e_r, e_c, e_E)                     # through the thalweg
            add_section(2 * n + e_r, e_c,
                        lambda k: e_E * d[k]["E"][e_c] + e_S * d[k]["S"][e_c])
            if fit:                            # through the weight
                if "hfit" in s:    # d lam: S dX - X dS (``_fit_length``)
                    rate = lambda k, cell: (s["S"][cell] * d[k]["hfit"][cell]
                                            - s["hfit"][cell] * d[k]["S"][cell])
                else:              # (lam = h / S)
                    rate = lambda k, cell: ((s["S"][cell] if k == "h" else 0.0)
                                            - h[cell] * d[k]["S"][cell])
                for rw, j, coef in steps:
                    jd = self._down[j]
                    q = -coef * L[j] * (s["S"][j] - s["S"][jd]) * dpsi[j]
                    for cell, c in ((j, c_u[j]), (jd, c_d[j])):
                        add_section(2 * n + rw, cell, lambda k, cell=cell, q=q * c: q * rate(k, cell))
                if kind == "level" and self._outlet_fit and self._energy_form == "step":
                    add_section(2 * n + oa, oa, lambda k: out_S * d[k]["S"][oa] + out_g * rate(k, oa))
            if kind == "level":
                # the level and the section at base level follow the outlet
                # node's bank height (the thalweg there lies one bank height
                # below z_bl) and its width
                def below_outlet(H1, b1):
                    a1, S1 = self._boundary(zt, H1, b1)[1:]
                    part = -e_bc * a1
                    if fit and self._outlet_fit and self._energy_form == "step":
                        part += self._fitted_outlet(s, h, H1, S1, b1)[0]
                    return part
                part0 = below_outlet(H, b)
                eH, eb = 1e-7 * h[o], 1e-7 * b[o]
                H1, b1 = H.copy(), b.copy()
                H1[o] += eH
                b1[o] += eb
                by_H = (below_outlet(H1, b) - part0) / eH
                by_b = (below_outlet(H, b1) - part0) / eb
                add_section(2 * n + oa, oa, lambda k: (by_H if k == "H" else 0.0)
                            + by_b * d[k]["b"][oa])
            if joined:     # the section below each tributary's last node, on node t's
                # width and bank height and node m's depth and thalweg
                t, _, der = self._junction_rows(
                    zt, h, H, b, s, hv, sv, fitted, {k: d[k]["S"][t] for k in ("h", "H")},
                    {k: d[k]["b"][t] for k in ("h", "H")},
                    dX={k: d[k]["hfit"][t] for k in ("h", "H")} if "hfit" in s else None)
                tm = self._down[t]
                add(2 * n + t, tm, -1.0)
                add(2 * n + t, 2 * n + tm, der["hm"])
                add_section(2 * n + t, t, lambda k: der[k])
        if kind != "level" and not two:    # S_f L - (z_t - z_t,bl), with z_t - z_t,bl = z_f - z_bl
            add(2 * n + oa, n + oa, -1.0)
            add_section(2 * n + oa, oa, lambda k: (d[k]["S"] * L)[oa])
        vals = np.concatenate([np.broadcast_to(v, np.shape(r)).astype(float)
                               for r, v in zip(rows, vals)])
        rows, cols = np.concatenate(rows), np.concatenate(cols)
        if dry.any():          # the energy row of a node with no discharge: h = 0
            keep = ~((rows >= 2 * n) & dry[(rows - 2 * n) % n])
            on = 2 * n + nodes[dry]
            if two:                            # and sigma = 0
                on = np.concatenate([on, 3 * n + nodes[dry]])
            rows = np.concatenate([rows[keep], on])
            cols = np.concatenate([cols[keep], on])
            vals = np.concatenate([vals[keep], np.ones(on.size)])
        J = sparse.csr_matrix((vals, (rows, cols)), shape=(msz, msz))
        if relaxed:             # the rows above are those of F0
            scale = np.ones(msz)
            scale[n + nodes] = phi
            # dF / dx at fixed F0, u: through phi and through E
            dF_dx = (F0 - u + u_old) * dphi + u_old * E
            c_rho = dt * B / (1.0 - lam)

            def extra(k):
                d_x = c_rho * (d[k]["relax"] / (b * (B - b))
                               - s["relax"] * (B - 2.0 * b) / (b * (B - b)) ** 2
                               * d[k]["b"])
                d_gap = ((H > 0).astype(float) if k == "H"
                         else -np.ones(n) if k == "h" else np.zeros(n))
                d_u = (b / B) * d_gap + gap / B * d[k]["b"]
                return dF_dx * d_x + (1.0 - phi) * d_u
            eH, eh = extra("H"), extra("h")
            ev, er, ec = [-eH, eH, eh], [n + nodes] * 3, [nodes, n + nodes, 2 * n + nodes]
            if two:
                ev.append(extra("sig")); er.append(n + nodes); ec.append(3 * n + nodes)
            J = sparse.diags(scale) @ J + sparse.csr_matrix(
                (np.concatenate(ev), (np.concatenate(er), np.concatenate(ec))), shape=(msz, msz))
        if np.any(w_a > 0):     # the bound's share of those rows reads H:
            keep = np.ones(msz)                            # -1 on z_t, +1 on z_f
            keep[n + nodes] = 1.0 - w_a
            J = sparse.diags(keep) @ J + sparse.csr_matrix(
                (np.concatenate([-w_a, w_a]),
                 (np.concatenate([n + nodes, n + nodes]), np.concatenate([nodes, n + nodes]))),
                shape=(msz, msz))
        return res, s, J.tocsc()

    def _outlet_two(self, H, b):
        """With ``flow_parts="two"`` and a water level at base level: the
        channel's energy level at base level, z_t,bl + l_c of the section there
        (the outlet node's channel, banks and valley at the level's depth, its
        split the divided channel's: base level has no state), l_c the level
        that the channel feels (:meth:`_felt_two`)."""
        o = self._out
        Hp = np.maximum(H[o:o + 1], 0.0)
        zt_bl = self.z_bl - Hp[0]
        hb = np.array([float(self.water_level) - zt_bl])
        if not hb[0] > 0:
            raise ValueError("the water level at base level is not above the thalweg there")
        bo = np.asarray(b[o:o + 1], float)
        pb = self._felt_two(hb, Hp, bo, self._Qn[o:o + 1], self._Bn[o:o + 1],
                            self._floor_two(slice(o, o + 1)))
        return zt_bl + pb["lc"][0]

    def _rows_two_system(self, zt, H, b, s, kind):
        """The two parts' energy rows of the coupled system (``flow_parts="two"``;
        those of :meth:`_energy_rows_two`, the constant friction weight), from
        the node sections ``s`` (which carry ``lc``, ``lf``, ``Sc2``, ``Sf2``).
        Returns the channel's rows, the floodplain's, and with a water level at
        base level the channel's energy level there and its derivatives in the
        outlet node's bank height and width (else None)."""
        n, o = self._n, self._out
        i, L = self._inn, self._Ldown
        dn = self._down[i]
        psi = self._friction_weight
        Q = self._Qn
        lc, lf = zt + s["lc"], zt + s["lf"]
        Gc, Gf = np.zeros(n), np.zeros(n)
        Gc[i] = lc[i] - lc[dn] - L[i] * (psi * s["Sc2"][i] + (1.0 - psi) * s["Sc2"][dn])
        w = self._q_share[i]
        np.add.at(Gf, dn, w * (lf[i] - lf[dn] - L[i] * ((1.0 - psi) * s["Sf2"][i]
                                                         + psi * s["Sf2"][dn])))
        if self.split_weight == "fitted":      # the split's own weight (``split_weight``)
            pss = self._split_pair(s["lam2"][i], s["lam2"][dn], L[i])[0]
            kb = psi + pss - 1.0
            fr = lambda S_p: (1.0 - pss) * S_p[i] + pss * S_p[dn] + kb * (s["Sb2"][i] - s["Sb2"][dn])
            Gc, Gf = np.zeros(n), np.zeros(n)
            Gc[i] = lc[i] - lc[dn] - L[i] * fr(s["Sc2"])
            np.add.at(Gf, dn, w * (lf[i] - lf[dn] - L[i] * fr(s["Sf2"])))
        if self._modal_on():                   # the modal depth weight, held (``depth_weight``)
            fc, ff = self._modal_friction(self._held_Psi(), s["Sc2"], s["Sf2"], i, dn)
            Gc, Gf = np.zeros(n), np.zeros(n)
            Gc[i] = lc[i] - lc[dn] - L[i] * fc
            np.add.at(Gf, dn, w * (lf[i] - lf[dn] - L[i] * ff))
        Q_above = np.zeros(n)
        np.add.at(Q_above, dn, Q[i])
        top = np.flatnonzero((Q_above == 0) & (Q > 0))
        Gf[top] = L[top] * (s["Sf2"][top] - s["Sc2"][top])
        low = None
        if kind == "level":
            e0 = self._outlet_two(H, b)
            eH, eb = 1e-7 * max(abs(H[o]), 1e-3), 1e-7 * b[o]
            H1, b1 = np.array(H, float), np.array(b, float)
            H1[o] += eH
            b1[o] += eb
            low = (e0, (self._outlet_two(H1, b) - e0) / eH, (self._outlet_two(H, b1) - e0) / eb)
            Gc[o] = lc[o] - e0 - L[o] * s["Sc2"][o]
        else:
            Gc[o] = s["Sc2"][o] * L[o] - (zt[o] - (self.z_bl - max(H[o], 0.0)))
        dry = Q == 0
        return np.where(dry, s["h_two"], Gc), np.where(dry, s["sig_two"], Gf), (top, low)

    def _jacobian_two_system(self, add, add_section, s, d, kind, low):
        """The derivatives of :meth:`_rows_two_system` in the coupled system's
        columns (z_t, z_f, h, sigma), through ``add`` and ``add_section`` of
        :meth:`_system` (the width following, by the partials ``d``)."""
        n, o = self._n, self._out
        i, L = self._inn, self._Ldown
        dn = self._down[i]
        psi = self._friction_weight
        w = self._q_share[i]
        top, out = low
        oa = np.array([o])
        if self._modal_on():
            self._jacobian_two_modal(add, add_section, s, d)
        elif self.split_weight == "fitted":
            self._jacobian_two_split(add, add_section, s, d)
        else:
            add(2 * n + i, i, 1.0)
            add(2 * n + i, dn, -1.0)
            add_section(2 * n + i, i, lambda k: d[k]["lc"][i] - L[i] * psi * d[k]["Sc2"][i])
            add_section(2 * n + i, dn, lambda k: -d[k]["lc"][dn] - L[i] * (1.0 - psi) * d[k]["Sc2"][dn])
            add(3 * n + dn, i, w)
            add(3 * n + dn, dn, -w)
            add_section(3 * n + dn, i, lambda k: w * (d[k]["lf"][i] - L[i] * (1.0 - psi) * d[k]["Sf2"][i]))
            add_section(3 * n + dn, dn, lambda k: w * (-d[k]["lf"][dn] - L[i] * psi * d[k]["Sf2"][dn]))
        if top.size:
            add_section(3 * n + top, top, lambda k: L[top] * (d[k]["Sf2"][top] - d[k]["Sc2"][top]))
        if kind == "level":
            e0, by_H, by_b = out
            add(2 * n + oa, oa, 1.0)
            add_section(2 * n + oa, oa, lambda k: d[k]["lc"][oa] - L[o] * d[k]["Sc2"][oa]
                        - (by_H if k == "H" else 0.0) - by_b * d[k]["b"][oa])
        else:            # S_c L - (z_t - z_t,bl), with z_t - z_t,bl = z_f - z_bl
            add(2 * n + oa, n + oa, -1.0)
            add_section(2 * n + oa, oa, lambda k: (d[k]["Sc2"] * L)[oa])

    def _jacobian_two_modal(self, add, add_section, s, d):
        """The reaches' part of :meth:`_jacobian_two_system` with the modal
        depth weight held (``_Psi_held``; :meth:`_modal_on`): the rows of
        :meth:`_rows_two_system`, l_a(up) - l_a(down) - L sum_b (Psi_ab S_b(up)
        + (I - Psi)_ab S_b(down)), a, b in (c, f), in the columns (z_t, z_f, h,
        sigma), the width following (the partials ``d``); no terms through
        the weights."""
        n = self._n
        i, L = self._inn, self._Ldown
        dn = self._down[i]
        Psi = self._held_Psi()
        w = self._q_share[i]
        for a, r, wr, l_a in ((0, 2 * n + i, 1.0, "lc"), (1, 3 * n + dn, w, "lf")):
            P0, P1 = Psi[:, a, 0], Psi[:, a, 1]
            Q0, Q1 = (1.0 if a == 0 else 0.0) - P0, (1.0 if a == 1 else 0.0) - P1
            add(r, i, wr)
            add(r, dn, -wr)
            add_section(r, i, lambda k, wr=wr, l_a=l_a, P0=P0, P1=P1: wr * (
                d[k][l_a][i] - L[i] * (P0 * d[k]["Sc2"][i] + P1 * d[k]["Sf2"][i])))
            add_section(r, dn, lambda k, wr=wr, l_a=l_a, Q0=Q0, Q1=Q1: wr * (
                -d[k][l_a][dn] - L[i] * (Q0 * d[k]["Sc2"][dn] + Q1 * d[k]["Sf2"][dn])))

    def _jacobian_two_split(self, add, add_section, s, d):
        """The reaches' part of :meth:`_jacobian_two_system` with the split's
        weight (``split_weight="fitted"``): the rows of :meth:`_rows_two_system`
        in the columns (z_t, z_f, h, sigma), S_bar (``Sb2``) and lambda
        (``lam2``) differenced as the section's other outputs, the width
        following."""
        n = self._n
        i, L = self._inn, self._Ldown
        dn = self._down[i]
        psi = self._friction_weight
        w = self._q_share[i]
        lam, Sb = s["lam2"], s["Sb2"]
        pss, dpss, e_u, e_d = self._split_pair(lam[i], lam[dn], L[i])
        kb = psi + pss - 1.0
        for r, wr, l_p, S_p in ((2 * n + i, 1.0, "lc", "Sc2"), (3 * n + dn, w, "lf", "Sf2")):
            q = -wr * L[i] * (s[S_p][dn] - s[S_p][i] + Sb[i] - Sb[dn]) * dpss   # through psi_s
            add(r, i, wr)
            add(r, dn, -wr)
            add_section(r, i, lambda k, wr=wr, l_p=l_p, S_p=S_p, q=q: wr * (
                d[k][l_p][i] - L[i] * ((1.0 - pss) * d[k][S_p][i] + kb * d[k]["Sb2"][i]))
                + q * e_u * d[k]["lam2"][i])
            add_section(r, dn, lambda k, wr=wr, l_p=l_p, S_p=S_p, q=q: wr * (
                -d[k][l_p][dn] - L[i] * (pss * d[k][S_p][dn] - kb * d[k]["Sb2"][dn]))
                + q * e_d * d[k]["lam2"][dn])

    # ------------------------------------------------------------------ #
    # Time stepping (backward Euler)
    # ------------------------------------------------------------------ #

    def evolve(self, nt, dt, tol=1e-6, max_iter=50, source_rate=None):
        """Advance ``nt`` steps of ``dt`` [s] by backward Euler. Each is taken in
        one part where it can be, and otherwise in parts (:meth:`_march`): a part
        whose solve does not converge to ``tol`` [m] is halved, and a part in
        which a channel would close ends at the time forecast for the closing.
        ``last_substeps`` holds the number of steps that the last of the ``nt`` was
        taken in (1: in one), ``last_substep_lengths`` their lengths [s], and
        ``last_events`` the closings met in it.

        Sources of bed material are the segment fields ``source``,
        ``channel_source``, ``floodplain_source`` and
        ``source_channel_fraction`` (:meth:`~fluvtree.network.RiverNetwork.set_source`
        and its siblings), read before every step, and ``source_rate``
        [m/s], a vertical rate over the whole valley floor of each node (a
        scalar, or one value or array per segment; uplift, for one), shared
        between the channel and its floodplain by width. They enter both
        balances of every cell inside the step."""
        # The two bounds of the channel are part of the solve: the width in
        # ``_width``, the bank height in the floodplain's row of ``_system``.
        told = False
        self._take_state()
        self._sources = self._read_sources(source_rate)
        for _ in range(int(nt)):
            self.last_substeps = 0
            self.last_substep_lengths = []
            self.last_events = 0
            self.last_births = 0
            self.last_erased = 0
            self.last_flow_solves = 0
            self.last_bank_cuts = 0
            self.last_bed_cuts = 0
            # said before the step, which may be slow or fail for this reason
            self.last_supercritical = int(self._supercritical().sum())
            # (not with the floor on the step's stability quantity: the solve
            # from downstream is then well posed at any Froude number)
            if self.last_supercritical and not told and self._energy_floor is None:
                told = True
                warnings.warn(
                    "the flow is supercritical in %d cells. The energy equation is "
                    "solved from downstream, for subcritical flow: it can hold "
                    "normal flow there, but it may converge slowly or not at all, "
                    "and it places no hydraulic jump." % self.last_supercritical,
                    RuntimeWarning)
            self._march(dt, tol, max_iter)
        self._write_fields()
        self._seen = self._state_bytes()
        self._advance_clock(int(nt) * dt)

    def _energy_atoms(self, kind, psi=None, steps=None):
        """The energy equation of every node as a sum of terms: row ``r`` holds
        ``E * level[c] + S * friction_slope[c]`` summed over the returned arrays
        ``(r, c, E, S)``, less the last value returned times the energy level at
        base level (in the outlet's row, where a water level is given there;
        with ``kind`` "normal" the outlet's row is not among them). Two forms
        (``_energy_form``), with ``C`` the centered row of a node (the drop of
        the energy line from the nodes above, by their shares of discharge, to
        the node below, less its own friction slope times that distance; at a
        head, from the head itself) and ``T`` the standard-step row of the reach
        below a node (the drop from the node to the node below, less the reach's
        length times the mean of their two friction slopes, ``_friction_weight``
        on the upper; below the outlet node, its own friction slope):
        "centered" ``C``; "step" ``T``."""
        n, o = self._n, self._out
        inner = self._inner
        fu, fd = self._fu[inner], self._fd[inner]
        i, dn, L = self._inn, self._down[self._inn], self._Ldown
        Lc2, w = L + self._L_up, self._w_up
        if psi is None:                        # else: one weight per node, of the state
            psi = self._friction_weight
        level = kind == "level"
        R, C, E, S = [], [], [], []

        def atom(r, c, e, s):
            r = np.atleast_1d(r)
            R.append(r)
            C.append(np.broadcast_to(np.asarray(c, int), r.shape))
            E.append(np.broadcast_to(np.asarray(e, float), r.shape))
            S.append(np.broadcast_to(np.asarray(s, float), r.shape))

        def centered():
            atom(fd, fu, w, 0.0)
            atom(fd, fd, -w, 0.0)
            atom(i, i, 1.0, -Lc2[i])
            atom(i, dn, -1.0, 0.0)
            if level:
                atom(o, o, 1.0, -Lc2[o])

        psi_n = np.broadcast_to(np.asarray(psi, float), (n,)).copy()   # one weight, or one per node

        def step(rows, j, coef):               # T of the reaches below nodes j
            if steps is not None:              # for the derivatives of a fitted weight
                steps.append((np.atleast_1d(rows), np.atleast_1d(j), coef))
            atom(rows, j, coef, -coef * psi_n[j] * L[j])
            atom(rows, self._down[j], -coef, -coef * (1.0 - psi_n[j]) * L[j])

        form = self._energy_form
        if form == "centered":
            centered()
            bc = 1.0
        elif form == "step":
            if self.junction == "level":
                # the last node of a tributary: its own terms here, the
                # section below it in ``_junction_rows``
                t = self._trib_end
                rest = np.setdiff1d(i, t)
                step(rest, rest, 1.0)
                atom(t, t, 1.0, -psi_n[t] * L[t])
            else:
                step(i, i, 1.0)
            if level:
                atom(o, o, 1.0, -L[o])
            bc = 1.0
        else:
            raise ValueError("_energy_form must be 'centered' or 'step'")
        R, C, E, S = (np.concatenate(v) for v in (R, C, E, S))
        if not level:
            keep = R != o
            R, C, E, S = R[keep], C[keep], E[keep], S[keep]
        return R, C, E, S, bc

    def _fitted_weight(self, s, h):
        """The weight of the upper node's friction slope in the standard step
        of the reach below each node, fitted to the reach (``_friction_fit``):

            psi(r) = 1 / (1 - exp(-r)) - 1 / r ,
            r = kappa L (S_u / h_u + S_d / h_d) / 2 ,

        ``L`` the reach's length, ``S`` and ``h`` the friction slope and the
        depth of its two nodes, ``kappa = _friction_fit``. ``h / (kappa S)``
        stands for the length over which a departure from normal flow decays
        upstream; with that length exact, this psi makes the decay over the
        reach exact (linearized about normal flow). It is 1/2 for a reach much
        shorter than that length (the trapezoid rule, second order) and 1 for
        one much longer (the upper node's slope alone, which damps a departure
        in one reach where the mean of the two returns it with its sign
        changed). It is formed in ``rho = 1 / r`` from ``lam = h / S`` of each
        node (:func:`_fitted_pair`), which stay bounded as the discharge and
        the depth fall to zero where ``S / h`` grows without bound. Returns
        psi, d psi / d rho, the factors ``c_u``, ``c_d`` of d rho, and lam and
        S, each by node. With ``_fit_length = "exact"`` (the default) the
        depth h of lam = h / S is X of :meth:`_fit_ratio` (the section's
        ``hfit``), and d rho = c (S dX - X dS)."""
        # (where there is no discharge, the depth is zero and lam takes its
        # limit along the flow, zero: h / S at depth and discharge both zero
        # has none in itself)
        dry = self._Qn == 0
        S = s["S"] if "lam" in s else np.where(dry, 1.0, s["S"])
        X = s["hfit"] if "hfit" in s else h    # the length's depth (``_fit_length``)
        lam = s["lam"] if "lam" in s else np.where(dry, 0.0, X / S)     # "lam": the scaled form
        dn = self._down
        below = np.where(dn >= 0, dn, np.arange(self._n))
        psi, dpsi, c_u, c_d = _fitted_pair(lam, S, lam[below], S[below],
                                           self._friction_fit * self._Ldown * 0.5, dry)
        return psi, dpsi, c_u, c_d, lam, S

    def _fitted_outlet(self, s, h, H, S_b, b):
        """With a fitted friction weight and a water level given at base level,
        the reach from the outlet node to base level is a reach like the
        others: the mean of the node's friction slope and that of the section
        at base level (``S_b``, at the depth at which it feels the given
        level, :meth:`_base_level_felt`; ``b`` the channel widths), by the
        fitted weight.
        (Without it that reach takes the node's own friction slope, which is
        first order in the reach's length.) Returns what this adds to the
        outlet's energy row, and the two factors of its derivative: of the
        node's friction slope, and of the node's ``S dh - h dS``
        (:func:`_fitted_pair`)."""
        o = self._out
        L = self._Ldown[o]
        h_b = self._base_level_felt(H, b)[0]           # on its subcritical branch
        dry = self._Qn[o] == 0
        S_o = s["S"][o] if "lam" in s else np.where(dry, 1.0, s["S"][o])
        X_o = s["hfit"][o] if "hfit" in s else h[o]    # the length's depth (``_fit_length``)
        lam_o = s["lam"][o] if "lam" in s else np.where(dry, 0.0, X_o / S_o)   # "lam": scaled
        X_b = h_b
        if "hfit" in s:
            one = slice(o, o + 1)
            X_b = self._fit_depth(np.array([h_b]), np.maximum(H[one], 0.0), np.asarray(b[one], float),
                                  self._Qn[one], self._Bn[one])[0][0]
        psi, dpsi, c_u, _ = _fitted_pair(lam_o, S_o, X_b / S_b, S_b,
                                         self._friction_fit * L * 0.5, dry)
        return (L * (1.0 - psi) * (s["S"][o] - S_b), L * (1.0 - psi),
                -L * (s["S"][o] - S_b) * dpsi * c_u)

    def _ends_below(self, h, H, b):
        """With ``junction="level"``: the section below each tributary's last
        node ``t``, at the trunk's first node ``m``, as it feels the trunk's
        water surface there (:meth:`_felt`). It is node t's own section
        (channel width, bank height, valley width, discharge and, with the
        floor, the floor of node t) on node m's thalweg; the trunk's water
        surface gives it node m's depth, at which it feels the energy head
        E_felt, at the depth h_s on its subcritical branch (h_m and E(h_m)
        where the trunk's depth is on the subcritical branch of node t's
        section). Returns the depths ``hv`` at which it is taken (h_s at each
        t; the other nodes' own, not used) and ``_section`` there, its
        specific energy raised by E_felt less the specific energy at h_s."""
        t = self._trib_end
        m = self._down[t]
        h_s, E_felt, E_s = self._felt(h[m], np.maximum(H[t], 0.0), np.asarray(b[t], float),
                                      self._Qn[t], self._Bn[t])
        hv = h.copy()
        hv[t] = h_s
        sv = self._section(hv, H, b, rouse=False)
        sv["E"][t] += E_felt - E_s
        return hv, sv

    def _junction_below(self, h, H, b, fitted=None):
        """With ``junction="level"``: the section at the lower end of the last
        reach of each tributary (:meth:`_ends_below`). Returns the depths
        ``hv`` at which it is taken and its section. With ``fitted`` (of
        :meth:`_fitted_weight`), the weight of each tributary's last reach and
        the factors of its derivative are formed in place from node t and
        this section."""
        t = self._trib_end
        hv, sv = self._ends_below(h, H, b)
        if fitted is not None:
            psi, dpsi, c_u, c_d, lam, S = fitted
            dry = self._Qn[t] == 0
            S_v = sv["S"][t] if "lam" in sv else np.where(dry, 1.0, sv["S"][t])
            X_v = sv["hfit"][t] if "hfit" in sv else hv[t]                # ``_fit_length``
            lam_v = sv["lam"][t] if "lam" in sv else X_v / S_v            # "lam": scaled
            psi[t], dpsi[t], c_u[t], c_d[t] = _fitted_pair(
                lam[t], S[t], lam_v, S_v, self._friction_fit * self._Ldown[t] * 0.5, dry)
        return hv, sv

    def _junction_rows(self, zt, h, H, b, s, hv, sv, fitted=None, dS=None, db=None, dX=None):
        """With ``junction="level"``: the part of the energy row of each
        tributary's last node ``t`` that the section below it
        (:meth:`_junction_below`) gives,

            - (z_t[m] + E_v) - L (1 - psi) S_v ,

        ``E_v``, ``S_v`` that section's specific energy (as it feels the
        trunk's water surface) and friction slope; :meth:`_energy_atoms`
        holds the rest, z_t[t] + E_t - L psi S_t.
        Returns the rows ``t``, that part, and with ``dS`` (the derivatives
        of node t's friction slope, a dict by "h", or by "h" and "H") the
        derivatives of the whole row through the section below and through
        the weight: "hm" with respect to node m's depth, and by the keys of
        ``dS`` with respect to node t's state. With ``db`` (the derivatives
        of node t's width by the same keys: the width following its state,
        as in :meth:`_section_with_partials`) the section below follows that
        width and bank height; without it they are held. Forward differences
        of a 1e-7 part of the depth, as in :meth:`_section_with_partials`.
        With the fitted length's depth X in the sections (``hfit``,
        ``_fit_length``), ``dX`` holds node t's dX by the keys of ``dS``."""
        t = self._trib_end
        m = self._down[t]
        L = self._Ldown[t]
        Ev, Sv = sv["E"][t], sv["S"][t]
        if fitted is None:
            psi_t, q_t, q_v = self._friction_weight, 0.0, 0.0
        else:
            psi, dpsi, c_u, c_d = fitted[:4]
            psi_t = psi[t]
            # the row's derivative with respect to rho of the weight, times
            # d rho / d (S dh - h dS) of either end
            q = -L * (s["S"][t] - Sv) * dpsi[t]
            q_t, q_v = q * c_u[t], q * c_d[t]
        part = -(zt[m] + Ev) - L * (1.0 - psi_t) * Sv
        if dS is None:
            return t, part, None
        fx = "hfit" in sv                      # the fitted length's depth (``_fit_length``)
        Xv = sv["hfit"][t] if fx else hv[t]

        def through(hv1, sv1, dx):
            return ((sv1["E"][t] - Ev) / dx, (sv1["S"][t] - Sv) / dx,
                    ((sv1["hfit"][t] - Xv) if fx else (hv1[t] - hv[t])) / dx)

        der = {}
        dm = np.where(h[m] > 0, 1e-7 * h[m], 1e-7)
        h1 = h.copy()
        h1[m] += dm
        dEv, dSv, dhv = through(*self._ends_below(h1, H, b), dm)
        der["hm"] = -(dEv + L * (1.0 - psi_t) * dSv) + q_v * (Sv * dhv - Xv * dSv)
        dk = np.where(h[t] > 0, 1e-7 * h[t], 1e-7)
        for k in dS:
            if dX is None:
                own = q_t * ((s["S"][t] if k == "h" else 0.0) - h[t] * dS[k])
            else:
                own = q_t * (s["S"][t] * dX[k] - s["hfit"][t] * dS[k])
            if db is None:
                der[k] = own
                continue
            H1, b1 = H.copy(), b.copy()
            if k == "H":
                H1[t] += dk
            b1[t] += db[k] * dk
            dEv, dSv, dhv = through(*self._ends_below(h, H1, b1), dk)
            der[k] = own - (dEv + L * (1.0 - psi_t) * dSv) + q_v * (Sv * dhv - Xv * dSv)
        return t, part, der

    def _energy_rows(self, zt, zf, h, b, partials=False):
        """The energy equation of every node (the third block of :meth:`_system`)
        at fixed bed and widths, and with ``partials`` its Jacobian with respect to
        the depths. Unlike ``_system`` it is defined whatever the sign of the
        energy slope between two nodes: no face section is asked for."""
        n = self._n
        H = zf - zt
        s = self._section(h, H, b)
        inner = self._inner
        fu, fd = self._fu[inner], self._fd[inner]
        i, dn, L = self._inn, self._down[self._inn], self._Ldown
        level = zt + s["E"]
        kind, bc_a, bc_b = self._boundary(zt, H, b)
        o = self._out
        Lc2, w = L + self._L_up, self._w_up
        centered = self._energy_form == "centered"
        if centered and self.junction == "level":
            raise ValueError('junction="level" is a form of the standard step: '
                             '_energy_form must be "step"')
        G = np.zeros(n)
        if centered:
            np.add.at(G, fd, w * (level[fu] - level[fd]))
            G[i] += level[i] - level[dn] - s["S"][i] * Lc2[i]
            if kind == "level":
                G[o] += level[o] - bc_a - s["S"][o] * Lc2[o]
        else:
            fit, steps = self._friction_fit is not None, []
            fitted = None
            if fit:
                psi, dpsi, c_u, c_d, _, _ = fitted = self._fitted_weight(s, h)
            joined = self.junction == "level" and self._trib_end.size > 0
            if joined:                         # before the atoms: it sets their weight
                hv, sv = self._junction_below(h, H, b, fitted)
            e_r, e_c, e_E, e_S, e_bc = self._energy_atoms(kind, psi if fit else None, steps)
            np.add.at(G, e_r, e_E * level[e_c] + e_S * s["S"][e_c])
            if joined:
                t, part, _ = self._junction_rows(zt, h, H, b, s, hv, sv, fitted)
                G[t] += part
            if kind == "level":
                G[o] -= e_bc * bc_a
                if fit and self._outlet_fit and self._energy_form == "step":
                    out_add, out_S, out_g = self._fitted_outlet(s, h, H, bc_b, b)
                    G[o] += out_add
        if kind != "level":
            G[o] = s["S"][o] * L[o] - (zt[o] - bc_a)
        dry = self._Qn == 0                    # no discharge: depth zero (``_system``)
        G = np.where(dry, h, G)
        if not partials:
            return G, None
        dh = np.where(dry, 1e-7, 1e-7 * h)
        s1 = self._section(h + dh, H, b)
        dE, dS = (s1["E"] - s["E"]) / dh, (s1["S"] - s["S"]) / dh
        rows, cols, vals = [], [], []
        if "hfit" in s:            # d lam: S dX - X dS (``_fit_length``)
            dX = (s1["hfit"] - s["hfit"]) / dh
            rate = lambda cell: s["S"][cell] * dX[cell] - s["hfit"][cell] * dS[cell]
        else:                      # (lam = h / S)
            dX, rate = None, lambda cell: s["S"][cell] - h[cell] * dS[cell]

        def add(r, c, v):
            rows.append(r); cols.append(c); vals.append(np.broadcast_to(v, np.shape(r)).astype(float))
        oa = np.array([o])
        if centered:
            add(i, i, (dE - dS * Lc2)[i])
            add(i, dn, -dE[dn])
            m = np.ones(fd.size, bool) if kind == "level" else fd != o
            add(fd[m], fu[m], (w * dE[fu])[m])
            add(fd[m], fd[m], (-w * dE[fd])[m])
            if kind == "level":
                add(oa, oa, (dE - dS * Lc2)[oa])
        else:
            add(e_r, e_c, e_E * dE[e_c] + e_S * dS[e_c])
            if fit:                            # through the weight
                for rw, j, coef in steps:
                    jd = self._down[j]
                    q = -coef * L[j] * (s["S"][j] - s["S"][jd]) * dpsi[j]
                    for cell, c in ((j, c_u[j]), (jd, c_d[j])):
                        add(rw, cell, q * c * rate(cell))
                if kind == "level" and self._outlet_fit and self._energy_form == "step":
                    add(oa, oa, out_S * dS[oa] + out_g * rate(oa))
            if joined:                         # the section below each tributary's last node
                t, _, der = self._junction_rows(zt, h, H, b, s, hv, sv, fitted, {"h": dS[t]},
                                                dX=None if dX is None else {"h": dX[t]})
                add(t, self._down[t], der["hm"])
                add(t, t, der["h"])
        if kind != "level":
            add(oa, oa, (dS * L)[oa])
        rows, cols, vals = (np.concatenate(v) for v in (rows, cols, vals))
        if dry.any():
            keep = ~dry[rows]
            on = np.flatnonzero(dry)
            rows, cols = np.concatenate([rows[keep], on]), np.concatenate([cols[keep], on])
            vals = np.concatenate([vals[keep], np.ones(on.size)])
        J = sparse.csr_matrix((vals, (rows, cols)), shape=(n, n))
        return G, J

    def _froude_parts(self, h, H, b, sig=None):
        """The Froude numbers of the channel and of the floodplain, each of its
        own flow: Fr = u / sqrt(g A / T) with the part's discharge (the
        section's, divided by conveyance as in the energy rows), its area and
        its width at the water surface (b for the channel; for the
        floodplain its wetted width, B - b on a flat floodplain and the
        wetted bands' share of it with relief, so that its hydraulic depth
        A / T is the wetted bands' own mean depth d = y / F, ``_bands``);
        zero where the part carries no water. (With relief, the mean depth
        over the whole floodplain y in its place made Fr grow without bound
        at the onset of overbank flow, as x**(-1/3) in the stage x over the
        lowest ground; docs/analysis-relief-floor/NOTES.md, P9.)

        Criticality is judged part by part (AW, 2026-12-07: "split
        criticality between channel and floodplain, and calculate them per
        each"). Taken together as one section, a channel and a floodplain that
        are each subcritical read as critical just over the banks: the
        divided section's specific energy falls with depth there, because
        discharge moves onto the floodplain as the stage rises
        (docs/analysis-subsection-criticality)."""
        Q, B = self._Qn, self._Bn
        h = np.asarray(h, float)
        Hp = np.maximum(H, 0.0)
        W, y, A_c, R_c, K_c, A_f, R_f, K_f = self._flow(h, Hp, b, Q, B)
        D_f = y                                # the floodplain's hydraulic depth A / T
        if self._floodplain_relief > 0:        # the wetted bands' mean depth
            D_f = self._bands(h - Hp)[4]
        Kt = K_c + K_f
        on = (Q > 0) & (Kt > 0) & (h > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            # each part's share of the conveyance (Q - Q_c would leave the
            # round-off of Q on a floodplain that carries almost nothing)
            Q_c = np.where(on, Q * K_c / np.where(on, Kt, 1.0), 0.0)
            Q_f = np.where(on, Q * K_f / np.where(on, Kt, 1.0), 0.0)
            if sig is not None:                # the split carried as a state (``flow_parts="two"``)
                Q_f = np.where(on, K_f * sig, 0.0)
                Q_c = np.where(on, Q - Q_f, 0.0)
            Fr_c = np.where(on & (A_c > 0), (Q_c / np.where(A_c > 0, A_c, 1.0))
                            / np.sqrt(self.g * np.where(A_c > 0, A_c, 1.0) / b), 0.0)
            wet = on & (y > 0) & (W > 0) & (A_f > 0)
            Fr_f = np.where(wet, (Q_f / np.where(wet, A_f, 1.0))
                            / np.sqrt(self.g * np.where(wet, D_f, 1.0)), 0.0)
        return Fr_c, Fr_f

    def _supercritical(self, h=None, sig=None):
        """Where the flow is supercritical: the cells whose channel or
        floodplain, each with its own flow (:meth:`_froude_parts`), has a
        Froude number above one, at the present bed and widths."""
        h = self.h if h is None else h
        Fr_c, Fr_f = self._froude_parts(h, self.z_f - self.z_t, self.b, sig)
        return (Fr_c > 1.0) | (Fr_f > 1.0)

    # Two flows sharing one water surface (``flow_parts="two"``; AW, 2026-12-07;
    # docs/analysis-two-flow/NOTES.md). The split of the discharge between the
    # channel and the floodplain is a state of each node, carried as the root of
    # the floodplain's friction slope, sigma = Q_f / K_f (signed), so that
    # Q_f = K_f sigma vanishes with K_f where the floodplain is dry, without a
    # division and without a switch; the floodplain's share of the discharge is
    # phi = K_f sigma / Q. Each reach has two energy rows sharing the water
    # surface: the channel's, with the channel's own velocity head and friction
    # slope (Q_c / K_c)**2, and the floodplain's, with its own, u_f = (K_f / A_f)
    # sigma and sigma |sigma|. Water moving sideways between the parts is taken
    # to lose its excess energy (a dissipative transfer), so neither row has an
    # exchange term.

    # The friction weight of the split (``flow_parts="two"``; AW, 2026-12-07,
    # docs/analysis-split-weight/NOTES.md). None: the constant weight on each
    # part (the trapezoid); with a fitted depth weight (``friction_fit``) the
    # split's weight is taken whatever this says (decision 4 of
    # docs/analysis-depth-weight/BUILD.md; the floodplain's row with the
    # channel's fitted weight mirrored is gone). "fitted": each part's
    # friction term of a reach is split into a depth mode, the discharge-weighted mean slope S_bar = (Q_c S_c + Q_f S_f) / Q,
    # which takes the depth's weight psi_h on the upper node, and a split mode,
    # the part's departure from it, which takes the split's weight psi_s on the
    # LOWER node (a departure of the split decays downstream):
    #     (1 - psi_s) S_p(up) + psi_s S_p(down) + (psi_h + psi_s - 1) (S_bar(up) - S_bar(down)),
    # psi_s = psi(r_s) of ``_fitted_psi``, r_s = L / lambda over the reach,
    # lambda the split's relaxation length (``_split_length``). At psi_h =
    # psi_s = 1/2 it is the trapezoid on each part.
    split_weight = None

    def _split_length(self, h, Hp, b, B):
        """The split's relaxation length lambda [m] at the depths ``h`` and its
        derivative in h (the width and banks held): the decay length downstream
        of a departure of the split from equal friction slopes, from the two
        energy rows linearized with the depth held,

            lambda = [phi u_c**2 + (1 - phi) u_f**2] / (2 g S)
                   = [phi (K_c / A_c)**2 + (1 - phi) (K_f / A_f)**2] / (2 g) ,

        phi = K_f / (K_c + K_f), at the equal-slope split of the depth h (S
        cancels: a function of the section alone). Zero in bank, and where the
        channel has no area. Measured against the code's rows: 0.2 to 6 % short
        of the exact eigenvalue (docs/analysis-split-weight/NOTES.md)."""
        p = self._geometry_two(h, Hp, b, B)
        A_c, K_c, dK_c, K_f, dK_f, g2, dg2 = (p[k] for k in ("A_c", "K_c", "dK_c", "K_f", "dK_f",
                                                            "g2", "dg2"))
        on = (A_c > 0) & (K_c > 0)
        Ac = np.where(on, A_c, 1.0)
        Kt = np.where(on, K_c + K_f, 1.0)
        phi = np.where(on, K_f / Kt, 0.0)
        dphi = np.where(on, (dK_f * K_c - K_f * dK_c) / Kt ** 2, 0.0)
        c2 = np.where(on, (K_c / Ac) ** 2, 0.0)
        dc2 = np.where(on, 2.0 * K_c / Ac * (dK_c * Ac - K_c * b) / Ac ** 2, 0.0)
        lam = (phi * c2 + (1.0 - phi) * g2) / (2.0 * self.g)
        dlam = (dphi * (c2 - g2) + phi * dc2 + (1.0 - phi) * dg2) / (2.0 * self.g)
        return np.where(on, lam, 0.0), np.where(on, dlam, 0.0)

    @staticmethod
    def _split_pair(lam_u, lam_d, L):
        """The split's weight psi_s of reaches of length ``L`` from their ends'
        relaxation lengths: rho = 1 / r_s = 2 lam_u lam_d / ((lam_u + lam_d) L)
        (the harmonic mean of the two over L), psi_s = ``_fitted_psi(rho)``, the
        weight of the LOWER node. Returns psi_s, d psi_s / d rho, and d rho /
        d lam_u, d rho / d lam_d. Where both lengths are zero (in bank at both
        ends) rho = 0 and psi_s = 1 (the split takes the local equilibrium); the
        lengths' derivatives are zero there too, so the factors are bounded
        (taken as 1 / (2 L))."""
        tot = lam_u + lam_d
        z = tot <= 0
        ts = np.where(z, 1.0, tot)
        rho = np.where(z, 0.0, 2.0 * lam_u * lam_d / (ts * L))
        a_u = np.where(z, 0.5, lam_d / ts)
        a_d = np.where(z, 0.5, lam_u / ts)
        psi, dpsi = _fitted_psi(rho)
        return psi, dpsi, 2.0 * a_u ** 2 / L, 2.0 * a_d ** 2 / L

    def _mean_slope_two(self, h, sig, Hp, b, Q, B, p):
        """The discharge-weighted mean friction slope of the two parts,
        S_bar = (Q_c S_c + Q_f S_f) / Q, and its derivatives in h and sigma
        (``p`` from :meth:`_parts_two` at the same state). Zero where there is
        no discharge."""
        g = self._geometry_two(h, Hp, b, B)
        on = Q > 0
        Qs = np.where(on, Q, 1.0)
        dQf_dh = g["dK_f"] * sig
        Sb = (p["Qc"] * p["Sc"] + p["Qf"] * p["Sf"]) / Qs
        dSb_dh = (-dQf_dh * p["Sc"] + p["Qc"] * p["dSc_dh"] + dQf_dh * p["Sf"]) / Qs
        dSb_ds = (-g["K_f"] * p["Sc"] + p["Qc"] * p["dSc_ds"] + g["K_f"] * p["Sf"]
                  + p["Qf"] * p["dSf_ds"]) / Qs
        return np.where(on, Sb, 0.0), np.where(on, dSb_dh, 0.0), np.where(on, dSb_ds, 0.0)

    # The fitted depth weight in two flows (``flow_parts="two"``; AW, 2026-12-07;
    # docs/analysis-depth-weight/PROPOSAL.md and BUILD.md). None: the build as it
    # is. "modal": each reach's friction term, in slope space S = (S_c, S_f), is
    #     Psi S(up) + (I - Psi) S(down),  Psi = (1 - psi_s) I + (psi_h + psi_s - 1) P_h ,
    # P_h the projector onto the depth mode's slopes along the split mode's,
    # psi_h of the depth mode's length lam_h (upper node), psi_s of the split
    # mode's lam_s (lower node), both from the two-row system linearized at the
    # node (:meth:`_modes_two`). The weights are lagged: formed from a state and
    # held through each solve. It acts where a fitted friction weight is asked
    # for (``friction_fit``).
    depth_weight = None
    # (round 4 of docs/analysis-bed-odd-even, a trial, off: the rows' own weights in place of
    # the modal projector; :meth:`_modal_weights`)
    _modal_rows = False

    @staticmethod
    def _modes_two(p):
        """The two modes of the two-row system linearized at each node's state
        (``p`` of :meth:`_parts_two`): on a uniform bed the rows
        d(z_t + l_p)/dx = -S_p are M y' = -N y in y = (h, sigma), with
        M = d(l_c, l_f)/d(h, sigma) and N = d(S_c, S_f)/d(h, sigma). A mode
        y ~ exp(x / l) has det(l N + M) = 0,

            c0 l**2 + c1 l + c2 = 0 ,  c0 = det N ,  c2 = det M ,
            c1 = M11 N22 + M22 N11 - M12 N21 - M21 N12 ,

        c0 < 0 and, with both parts subcritical, c2 >= 0: one root positive,
        the depth mode's length lam_h (it decays UPSTREAM over lam_h), one
        negative, minus the split mode's length lam_s (it decays DOWNSTREAM).
        Roots by q = -(c1 + sign(c1) sqrt(c1**2 - 4 c0 c2)) / 2, q / c0 and
        c2 / q (no cancellation; regular at c2 = 0). In bank c2 = 0: lam_s = 0
        and lam_h = (dl_c/dh) / (-dS_c/dh) = (1 - Fr**2) h_K / (kappa S), kappa
        = 10/3, h_K = (5/3) K_c / K_c' (the divided channel's own). Where there
        is no positive root (no subcritical depth mode) lam_h = 0, and where
        there is no negative one lam_s = 0 (each weight then takes 1).

        Returns lam_h, lam_s and P_h (n x 2 x 2), the projector onto the
        depth mode's slopes e_h = N v_h along the split mode's d = N v_s (v
        the null vectors of l N + M): P_h e_h = e_h, P_h d = 0. Where the two
        slope vectors are parallel or a node has no discharge (c0 = 0) P_h is
        taken as [[1, 0], [0, 0]]."""
        M11, M12, M21, M22 = p["dlc_dh"], p["dlc_ds"], p["dlf_dh"], p["dlf_ds"]
        N11, N12, N22 = p["dSc_dh"], p["dSc_ds"], p["dSf_ds"]
        N21 = np.zeros_like(N11)                        # dS_f/dh at sigma held
        c0 = N11 * N22 - N12 * N21
        c1 = M11 * N22 + M22 * N11 - M12 * N21 - M21 * N12
        c2 = M11 * M22 - M12 * M21
        ok = c0 != 0
        c0s = np.where(ok, c0, -1.0)
        disc = np.maximum(c1 * c1 - 4.0 * c0s * c2, 0.0)
        q = -0.5 * (c1 + np.where(c1 >= 0, 1.0, -1.0) * np.sqrt(disc))
        r1 = q / c0s
        r2 = np.where(q != 0, c2 / np.where(q != 0, q, 1.0), 0.0)
        lam_h = np.where(ok, np.maximum(np.maximum(r1, r2), 0.0), 0.0)
        lam_s = np.where(ok, np.maximum(-np.minimum(r1, r2), 0.0), 0.0)
        vec = []
        for l in (lam_h, -lam_s):
            A11, A12, A21, A22 = l * N11 + M11, l * N12 + M12, l * N21 + M21, l * N22 + M22
            # the null vector of A from its larger row
            top = np.abs(A11) + np.abs(A12) >= np.abs(A21) + np.abs(A22)
            v1, v2 = np.where(top, -A12, -A22), np.where(top, A11, A21)
            zero = (v1 == 0) & (v2 == 0)
            v1, v2 = np.where(zero, 0.0, v1), np.where(zero, 1.0, v2)
            vec.append((N11 * v1 + N12 * v2, N21 * v1 + N22 * v2))
        (e0, e1), (d0, d1) = vec
        den = d1 * e0 - d0 * e1
        bad = ~ok | (np.abs(den) < 1e-14 * ((np.abs(e0) + np.abs(e1)) * (np.abs(d0) + np.abs(d1))
                                            + 1e-300))
        dens = np.where(bad, 1.0, den)
        P = np.empty((np.size(M11), 2, 2))
        P[:, 0, 0] = np.where(bad, 1.0, e0 * d1 / dens)
        P[:, 0, 1] = np.where(bad, 0.0, -e0 * d0 / dens)
        P[:, 1, 0] = np.where(bad, 0.0, e1 * d1 / dens)
        P[:, 1, 1] = np.where(bad, 0.0, -e1 * d0 / dens)
        return lam_h, lam_s, P

    def _modal_on(self):
        """Whether the two-flow rows take the modal depth weight: ``flow_parts="two"``,
        ``depth_weight="modal"`` and a fitted friction weight."""
        return (self.flow_parts == "two" and self.depth_weight == "modal"
                and self._friction_fit is not None)

    def _modal_weights(self, h, sig, H, b):
        """The modal weights of every reach (by the solver's inner nodes, the
        reach below each) at the state ``(h, sig)``, bank heights ``H`` and
        widths ``b``: psi_h, psi_s and the 2 x 2 matrix

            Psi = (1 - psi_s) I + (psi_h + psi_s - 1) (P_h(up) + P_h(down)) / 2 ,

        psi_h = psi(rho_h) of the depth mode's lengths, psi_s = psi(rho_s) of
        the split mode's, each rho the harmonic mean of the reach's two ends'
        lengths over its length (:meth:`_split_pair`). The depth mode's length
        is lam_h (10/3) / kappa, kappa = ``_friction_fit``: at 10/3 the
        eigenvalue itself, and in bank, for any kappa, the divided channel's
        fitted length (``_fit_length = "exact"``)."""
        Q, B = self._Qn, self._Bn
        p = self._parts_two(h, sig, np.maximum(H, 0.0), b, Q, B)
        lam_h, lam_s, P = self._modes_two(p)
        lam_h = lam_h * (10.0 / 3.0) / self._friction_fit
        i, L = self._inn, self._Ldown
        dn = self._down[i]
        if self._modal_rows:
            # a trial, off (docs/analysis-bed-odd-even/NOTES.md, round 4): the
            # rows' own weights, no projector, Psi = diag(psi_c, 1 - psi_s),
            # psi_c from the channel row's own decay at sigma held, lam_c =
            # max(dl_c/dh, 0) / (-dS_c/dh) (lam_h in bank, so the channel row is
            # the build's there; the dry floodplain row loses the projector's
            # coupling); over the banks dl_c/dh <= 0 puts psi_c at 1
            sc = -p["dSc_dh"]
            with np.errstate(divide="ignore", invalid="ignore"):
                lam_c = np.where(sc > 0, np.maximum(p["dlc_dh"], 0.0) / np.where(sc > 0, sc, 1.0), 0.0)
            lam_c = lam_c * (10.0 / 3.0) / self._friction_fit
            psi_c = self._split_pair(lam_c[i], lam_c[dn], L[i])[0]
            psi_s = self._split_pair(lam_s[i], lam_s[dn], L[i])[0]
            Psi = np.zeros((i.size, 2, 2))
            Psi[:, 0, 0], Psi[:, 1, 1] = psi_c, 1.0 - psi_s
            return psi_c, psi_s, Psi
        psi_h = self._split_pair(lam_h[i], lam_h[dn], L[i])[0]
        psi_s = self._split_pair(lam_s[i], lam_s[dn], L[i])[0]
        Psi = (psi_h + psi_s - 1.0)[:, None, None] * 0.5 * (P[i] + P[dn])
        Psi[:, 0, 0] += 1.0 - psi_s
        Psi[:, 1, 1] += 1.0 - psi_s
        return psi_h, psi_s, Psi

    def _modal_jacobian(self, add, p, Psi, i, dn, L, w):
        """The reaches' entries of :meth:`_energy_rows_two`'s Jacobian with the
        modal weights held (``Psi`` constant): through ``add(row, column,
        value)``, columns h (0 to n - 1) and sigma (n to 2 n - 1). Row a of a
        reach holds l_a(up) - l_a(down) - L sum_b (Psi_ab S_b(up) + (I -
        Psi)_ab S_b(down)), a, b in (c, f); dS_f/dh = 0."""
        n = self._n
        dS = {("c", "h"): p["dSc_dh"], ("c", "s"): p["dSc_ds"], ("f", "h"): np.zeros(n),
              ("f", "s"): p["dSf_ds"]}
        for a, r, wr, dl in ((0, i, 1.0, ("dlc_dh", "dlc_ds")), (1, n + dn, w, ("dlf_dh", "dlf_ds"))):
            for col, off, key in (("h", 0, dl[0]), ("s", n, dl[1])):
                up = p[key][i] - L * (Psi[:, a, 0] * dS[("c", col)][i] + Psi[:, a, 1] * dS[("f", col)][i])
                down = -p[key][dn] - L * (((1.0 if a == 0 else 0.0) - Psi[:, a, 0]) * dS[("c", col)][dn]
                                          + ((1.0 if a == 1 else 0.0) - Psi[:, a, 1]) * dS[("f", col)][dn])
                add(r, off + i, wr * up)
                add(r, off + dn, wr * down)

    def _flow_two_lagged(self, h, sig, tol, max_iter):
        """The two-flow solve with the modal depth weight (:meth:`_modal_on`):
        passes of :meth:`_flow_once_two`, each with the weights formed from
        the state the pass starts from and held through it, until a pass moves
        the depths by less than ``tol`` (at most ``_modal_passes``;
        ``last_modal_passes`` counts them). Returns the depths, sigma and
        whether it converged."""
        H = self.z_f - self.z_t
        saved = getattr(self, "_Psi_held", None)
        self.last_modal_passes = 0
        try:
            for k in range(int(self._modal_passes)):
                self._Psi_held = self._modal_weights(h, sig, H, self.b)[2]
                h2, sig2, ok = self._flow_once_two(h.copy(), sig.copy(), tol, max_iter)
                self.last_modal_passes = k + 1
                if not ok:
                    return h2, sig2, False
                moved = np.max(np.abs(h2 - h))
                h, sig = h2, sig2
                if moved < tol:
                    return h, sig, True
            return h, sig, False
        finally:
            self._Psi_held = saved

    # passes of the flow solve with the modal weight lagged (a proposal; the
    # trials took 4 to 27 from the solver's start)
    _modal_passes = 50

    def _held_Psi(self):
        """The modal weights held for the solve under way (``_Psi_held``, set
        by the solve from its state; :meth:`_modal_weights`)."""
        Psi = getattr(self, "_Psi_held", None)
        if Psi is None or np.shape(Psi) != (self._inn.size, 2, 2):
            raise RuntimeError('the modal depth weight is held through a solve: set _Psi_held '
                               '(_modal_weights) before the rows are asked for')
        return Psi

    @staticmethod
    def _modal_friction(Psi, Sc, Sf, i, dn):
        """Each part's friction term of the reaches below nodes ``i`` with the
        held weights ``Psi``: (Psi S(up) + (I - Psi) S(down)) of S = (S_c,
        S_f), the channel's and the floodplain's. Summed so that at Psi = I/2
        each is the trapezoid, to the bit."""
        P00, P01, P10, P11 = Psi[:, 0, 0], Psi[:, 0, 1], Psi[:, 1, 0], Psi[:, 1, 1]
        fc = ((P00 * Sc[i] + P01 * Sf[i]) + (1.0 - P00) * Sc[dn]) - P01 * Sf[dn]
        ff = ((P11 * Sf[i] + P10 * Sc[i]) + (1.0 - P11) * Sf[dn]) - P10 * Sc[dn]
        return fc, ff

    # The length of the divided channel's fitted friction weight (decision 5 of
    # docs/analysis-depth-weight/BUILD.md). "exact": X / (kappa S), with
    #     X = (1 - Fr_c**2) h_K ,
    # in bank the channel's own linearized backwater length times 10 / (3 kappa)
    # (h_K = (5/3) K_c / K_c', Fr_c the channel's Froude number), so that
    # two flows in bank are the divided channel; over the banks Fr_c of the
    # channel's share of the discharge by conveyance and h_K / h held at its
    # value at the bank top (both continuous there). Where Fr_c >= 1, X = 0:
    # psi = 1, the limit of psi as the length falls to zero at critical flow,
    # so that the step's stability quantity n is continuous there (L s / 2).
    # The default from f18a21b to 2026-12-08 (docs/analysis-floor-exact/NOTES.md):
    # below critical flow the step then damps a departure at any cell length,
    # n = (L s / 2) coth(L s / (2 e)), and above it where Fr**2 < 1 + L s / 2,
    # the floor acting beyond. With two flows it is the length (below).
    # "depth": h / (kappa S), the length as it was.
    # "section", the default (AW, 2026-12-08: "It sounds like 'section' is the
    # more physical answer. Switch to using it."; docs/analysis-bed-odd-even/
    # NOTES.md, docs/analysis-section-default/NOTES.md): the decay
    # length of the energy row's own section, e / s with e = dE/dh and
    # s = -dS/dh of the divided section (one energy, its velocity-distribution
    # coefficient), written as X / (kappa S) with kappa = 10/3,
    #     X = (10/3) S max(e, 0) / s ,
    # e and s as secants over a millionth of the depth (``_fit_ratio_section``).
    # In bank it is "exact" (e = 1 - Fr**2 there, and (10/3) S / s = h_K); over the banks it follows the section's own e,
    # which falls to zero and below just over the bank top of a wide flat
    # floodplain (the false control), where the weight then goes to 1 and the
    # step stops passing departures of the depth node to node turned over.
    # Wherever e > 0 the step is then exact for the linear decay, n = (L s / 2)
    # coth(L s / (2 e)) > 0, in bank and over the banks; where e <= 0, n = e +
    # L s / 2, and the floor's corners are at e = 0 (``_floor_kink``). Written
    # for the divided channel, in the plain and the scaled forms; with two flows
    # (``flow_parts="two"``) it is "exact" (:meth:`_fit_section`).
    _fit_length = "section"

    def _fit_exact(self):
        """Whether the divided channel's fitted length is X / (kappa S) of
        :meth:`_fit_ratio` (``_fit_length = "exact"`` or ``"section"``), else
        h / (kappa S)."""
        return self._fit_length in ("exact", "section")

    def _fit_section(self):
        """Whether the divided channel's fitted length is that of
        :meth:`_fit_ratio_section`: ``_fit_length = "section"`` with
        ``flow_parts="divided"``. With two flows (``flow_parts="two"``) it is
        "exact" in every place the divided length enters (the channel row's
        weight, the outlet's, the level junction's, the floor per part): the
        divided section's e is not the decay of a row taken at sigma held
        (docs/analysis-bed-odd-even/NOTES.md, round 4)."""
        return self._fit_length == "section" and self.flow_parts == "divided"

    def _fit_ratio_section(self, h, Hp, b, Q, B):
        """X / h of ``_fit_length = "section"``: X = (10/3) S max(e, 0) / s,
        e = dE/dh and s = -dS/dh of the divided section, E = h + Q**2 N /
        (2 g K**3) with N = K_c**3 / A_c**2 + K_f**3 / A_f**2 (the velocity head
        of :meth:`_hydraulics_plain`), S = (Q / K)**2, K = K_c + K_f; 1 where
        there is no discharge or depth. e and s are the central secants of E and
        S over h +- 1e-6 h: dE/dh just over the bank top falls as the floodplain's
        depth to the 2/3 (its slope there is without bound), and the secant
        holds that onset to a millionth of the depth (docs/analysis-bed-odd-even:
        with the exact derivative a bankfull start does not converge). In the
        scaled form (``hydraulics_form="scaled"``) the same, from the scaled
        section's conveyances (:meth:`_geometry_two`): it agrees with the
        plain form to round-off."""
        if self.flow_parts != "divided":
            raise ValueError('_fit_length = "section" is written for the divided channel '
                             '(flow_parts="divided")')
        h = np.asarray(h, float)
        Q = np.asarray(Q, float)
        e, sl, S0, on = self._section_e_s(h, Hp, b, Q, B)
        on = on & (sl > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            f = (10.0 / 3.0) * S0 * np.maximum(e, 0.0) / (np.where(on, sl, 1.0) * np.where(on, h, 1.0))
        return np.where(on, f, 1.0)

    def _section_energy_slope(self, hh, Hp, b, Q, B):
        """E and S of the divided section (:meth:`_fit_ratio_section`) at the
        depths ``hh``, and where there is discharge and depth. The geometry
        without its derivatives (``_section_fast``; the reference with them)."""
        g = self._geometry_two(hh, Hp, b, B, derivatives=not self._section_fast)
        Kt = g["K_c"] + g["K_f"]
        on = (Q > 0) & (Kt > 0) & (hh > 0)
        A_f = (B - b) * g["y"]                   # the floodplain's area (``_flow``)
        wet = A_f > 0
        with np.errstate(divide="ignore", invalid="ignore"):
            Kts = np.where(on, Kt, 1.0)
            N = (g["K_c"] ** 3 / np.where(on, g["A_c"], 1.0) ** 2
                 + np.where(wet, g["K_f"] ** 3 / np.where(wet, A_f, 1.0) ** 2, 0.0))
            E = hh + np.where(on, Q * Q * N / (2.0 * self.g * Kts ** 3), 0.0)
            S = np.where(on, (Q / Kts) ** 2, 0.0)
        return E, S, on

    # The section length's arithmetic, and the floor's, made faster without
    # changing it (docs/analysis-section-speed/NOTES.md): the depths of the
    # secants taken in one call of the section, stacked on a first axis
    # (``_section_e_s``, ``_fit_ratio``, ``_floor_parts``); the section's E and
    # S from the geometry without its derivatives (``_geometry_two(...,
    # derivatives=False)``); the floor's corners halved until a halving moves
    # no bound (``_floor_kink_section``); its quadratures taken where the floor
    # acts alone (``_floor_table``, ``_floor_drop_from_above``); and the
    # initial channel's search over widths without the floor, which it does
    # not read (``_section(..., floor=False)``). The same arithmetic on each
    # element, so bit-identical to the reference, which False keeps
    # (tests/test_section_speed.py).
    _section_fast = True

    def _section_e_s(self, h, Hp, b, Q, B):
        """e = dE/dh and s = -dS/dh of the divided section as the central
        secants of :meth:`_fit_ratio_section` (over h +- 1e-6 h), S, and where
        there is discharge and depth. The three depths are taken in one call
        of :meth:`_section_energy_slope` (``_section_fast``)."""
        if not self._section_fast:
            return self._section_e_s_reference(h, Hp, b, Q, B)
        h = np.asarray(h, float)
        h = np.broadcast_to(h, np.broadcast_shapes(h.shape, np.shape(Hp), np.shape(b),
                                                   np.shape(Q), np.shape(B)))
        d = 1e-6 * np.maximum(h, 1e-9)
        E, S, on = self._section_energy_slope(np.stack([h + d, h - d, h]), Hp, b, Q, B)
        return (E[0] - E[1]) / (2.0 * d), -(S[0] - S[1]) / (2.0 * d), S[2], on[2]

    def _section_e_s_reference(self, h, Hp, b, Q, B):
        """:meth:`_section_e_s` in three calls of the section, as it was
        written (the reference of ``_section_fast = False``)."""
        d = 1e-6 * np.maximum(h, 1e-9)
        Ep, Sp, _ = self._section_energy_slope(h + d, Hp, b, Q, B)
        Em, Sm, _ = self._section_energy_slope(h - d, Hp, b, Q, B)
        _, S0, on = self._section_energy_slope(h, Hp, b, Q, B)
        return (Ep - Em) / (2.0 * d), -(Sp - Sm) / (2.0 * d), S0, on

    def _fit_ratio(self, h, Hp, b, Q, B):
        """X / h of the divided channel's fitted length X / (kappa S)
        (``_fit_length = "exact"``) and its derivative in h, at the depths
        ``h``, bank heights ``Hp`` (not negative), channel widths ``b``,
        discharges ``Q`` and valley widths ``B``:

            X / h = max(1 - Fr_c**2, 0) h_K(h_b) / h_b ,  h_b = min(h, Hp) ,

        Fr_c**2 = Q_c**2 / (g b**2 h**3), Q_c = Q K_c / (K_c + K_f) (Debord's
        conveyances where asked), and h_K / h = 1 for a wide channel and
        1 / (1 - (4/5) h / (b + 2 h)) with the hydraulic radius, in bank.
        Where there is no discharge or depth, Fr_c = 0.

        With ``_fit_length = "section"`` and the divided channel
        (:meth:`_fit_section`; with two flows "exact"): X / h of :meth:`_fit_ratio_section`,
        its derivative in h by central differences of it over h +- 1e-5 h (it is
        continuous, with kinks at the bank top and where e reaches zero); the
        three depths in one call (``_section_fast``)."""
        h = np.asarray(h, float)
        if self._fit_section() and self._section_fast:
            h = np.broadcast_to(h, np.broadcast_shapes(h.shape, np.shape(Hp), np.shape(b),
                                                       np.shape(Q), np.shape(B)))
            dh = 1e-5 * np.maximum(h, 1e-6)
            f = self._fit_ratio_section(np.stack([h, h + dh, h - dh]), Hp, b, Q, B)
            return f[0], (f[1] - f[2]) / (2.0 * dh)
        if self._fit_section():
            f = self._fit_ratio_section(h, Hp, b, Q, B)
            dh = 1e-5 * np.maximum(h, 1e-6)
            df = (self._fit_ratio_section(h + dh, Hp, b, Q, B)
                  - self._fit_ratio_section(h - dh, Hp, b, Q, B)) / (2.0 * dh)
            return f, df
        g = self._geometry_two(h, Hp, b, B)
        Kt, dKt = g["K_c"] + g["K_f"], g["dK_c"] + g["dK_f"]
        on = (np.asarray(Q) > 0) & (Kt > 0) & (h > 0)
        Kts, hs = np.where(on, Kt, 1.0), np.where(on, h, 1.0)
        Qc = np.where(on, Q * g["K_c"] / Kts, 0.0)
        dQc = np.where(on, Q * (g["dK_c"] * Kts - g["K_c"] * dKt) / Kts ** 2, 0.0)
        den = self.g * b * b * hs ** 3
        Fr2 = Qc * Qc / den
        dFr2 = 2.0 * Qc * dQc / den - 3.0 * Fr2 / hs
        sub = Fr2 < 1.0
        c, dc = np.where(sub, 1.0 - Fr2, 0.0), np.where(sub, -dFr2, 0.0)
        if self.closure.hydraulic_radius:
            hb = np.minimum(h, Hp)
            gK = 1.0 / (1.0 - 0.8 * hb / (b + 2.0 * hb))
            dgK = np.where(h < Hp, gK * gK * 0.8 * b / (b + 2.0 * hb) ** 2, 0.0)
        else:
            gK, dgK = 1.0, 0.0
        return c * gK, dc * gK + c * dgK

    def _fit_depth(self, h, Hp, b, Q, B):
        """X of the divided channel's fitted length X / (kappa S) and dX/dh: h
        and 1 where :meth:`_fit_exact` is False, else h :meth:`_fit_ratio`."""
        h = np.asarray(h, float)
        if not self._fit_exact():
            return h, np.ones(np.shape(h))
        f, df = self._fit_ratio(h, Hp, b, Q, B)
        return h * f, f + h * df

    def _geometry_two(self, h, Hp, b, B, derivatives=True):
        """The channel's conveyance ``K_c``, the floodplain's ``K_f``, and the
        square of the floodplain's velocity per unit of sigma,
        ``g2 = (K_f / A_f)**2`` (zero where it is dry), each with its exact
        derivative in the depth (``dK_c``, ``dK_f``, ``dg2``), with Debord's
        drag where it is asked for (:func:`debord_conveyances`, the same
        factors). The floodplain's terms and their derivatives go to zero as
        its depth does (K_f as y**(5/3), g2 as y**(4/3)): they are continuous
        with their derivatives at the bank top. With ``hydraulics_form="scaled"``
        they are formed from the scaled section (:meth:`_geometry_two_scaled`).
        ``derivatives=False``: ``A_c``, ``K_c``, ``K_f`` and ``y`` alone, by the
        same arithmetic (bit-identical; for the section's E and S,
        :meth:`_section_energy_slope`)."""
        if self.hydraulics_form == "scaled":
            return self._geometry_two_scaled(h, Hp, b, B, derivatives)
        use_R = self.closure.hydraulic_radius
        K, Kr_f = self._K, self._Kfp
        W = B - b
        A_c = b * h
        inb = (h < Hp).astype(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            if use_R:
                P_c = b + 2.0 * np.minimum(h, Hp)
                R_c = A_c / P_c
                if derivatives:
                    dR_c = (b * P_c - 2.0 * A_c * inb) / P_c ** 2
            else:
                R_c = h
                if derivatives:
                    dR_c = np.ones(np.shape(h))
            on = R_c > 0
            Rs = np.where(on, R_c, 1.0)
            K_c = K * A_c * R_c ** (2 / 3.0)
            if derivatives:
                dK_c = np.where(on, K * (b * Rs ** (2 / 3.0)
                                         + A_c * (2 / 3.0) * Rs ** (-1 / 3.0) * dR_c), 0.0)
            y = np.maximum(h - Hp, 0.0)
            wet = y > 0
            ys = np.where(wet, y, 1.0)
            A_f = W * ys
            if use_R:
                P_f = W + 2.0 * ys
                R_f = A_f / P_f
                dR_f = W * W / P_f ** 2
            else:
                R_f = ys
                if derivatives:
                    dR_f = np.ones(np.shape(h))
            K_f = np.where(wet, Kr_f * A_f * R_f ** (2 / 3.0), 0.0)
            if derivatives:
                dK_f = np.where(wet, Kr_f * (W * R_f ** (2 / 3.0)
                                             + A_f * (2 / 3.0) * R_f ** (-1 / 3.0) * dR_f), 0.0)
                g2 = np.where(wet, Kr_f ** 2 * R_f ** (4 / 3.0), 0.0)
                dg2 = np.where(wet, Kr_f ** 2 * (4 / 3.0) * R_f ** (1 / 3.0) * dR_f, 0.0)
            dA_f = W
            s = self._floodplain_relief
            if s > 0:
                # a floodplain with relief (``_flow``): bands spread evenly
                # from the bank top to 2 s above it, each a wide flow at its
                # own depth, wet from h = H up. With the mean depth y and
                # m = mean of the bands' depths to the 5/3: K_f = K_fp W m,
                # A_f = W y, R_f = (m / y)**(3/2), g2 = K_fp**2 (m / y)**2;
                # dm/dh is the mean of the depths to the 2/3, dy/dh the
                # flooded share of the bands. They go to zero with up = h -
                # H (K_f as up**(8/3), g2 as up**(4/3)).
                # (the shape: ``_bands``)
                y, dy, m, dm = self._bands(h - Hp)[:4]
                wet = y > 0
                ys = np.where(wet, y, 1.0)
                A_f, dA_f = W * ys, W * dy
                ratio = np.where(wet, m / ys, 0.0)
                R_f = np.where(wet, ratio, 1.0) ** 1.5
                K_f = np.where(wet, Kr_f * W * m, 0.0)
                if derivatives:
                    dratio = np.where(wet, (dm * ys - m * dy) / ys ** 2, 0.0)
                    dR_f = 1.5 * ratio ** 0.5 * dratio
                    dK_f = np.where(wet, Kr_f * W * dm, 0.0)
                    g2 = np.where(wet, Kr_f ** 2 * ratio ** 2, 0.0)
                    dg2 = np.where(wet, 2.0 * Kr_f ** 2 * ratio * dratio, 0.0)
            if self.floodplain_interaction == "debord":
                A0 = 0.9 * (Kr_f / K) ** (1 / 6.0)
                r = np.where(wet, R_f / Rs, 0.0)
                low = r < 0.3
                a = np.pi / 0.3
                A = np.where(low, 0.5 * (1.0 - A0) * np.cos(a * np.minimum(r, 0.3))
                             + 0.5 * (1.0 + A0), A0)
                Gd = np.where(wet, A_c / A_f * (1.0 - A * A), 0.0)
                gain = np.sqrt(1.0 + Gd)
                if derivatives:
                    dr = np.where(wet, (dR_f * Rs - R_f * dR_c) / Rs ** 2, 0.0)
                    dA = np.where(low, -0.5 * (1.0 - A0) * np.sin(a * np.minimum(r, 0.3)) * a * dr, 0.0)
                    dGd = np.where(wet, (b / A_f - A_c * dA_f / A_f ** 2) * (1.0 - A * A)
                                   - A_c / A_f * 2.0 * A * dA, 0.0)
                    dK_c = dA * K_c + A * dK_c
                    dK_f = dGd / (2.0 * gain) * K_f + gain * dK_f
                    dg2, g2 = dGd * g2 + (1.0 + Gd) * dg2, (1.0 + Gd) * g2
                K_c = A * K_c
                K_f = gain * K_f
        if not derivatives:
            return dict(A_c=A_c, K_c=K_c, K_f=K_f, y=y)
        return dict(A_c=A_c, K_c=K_c, dK_c=dK_c, K_f=K_f, dK_f=dK_f, g2=g2, dg2=dg2, y=y)

    def _parts_two(self, h, sig, Hp, b, Q, B, floor=None):
        """Each part's energy level above the thalweg (``lc``, ``lf``: the depth
        plus the part's own velocity head) and friction slope (``Sc``, ``Sf``)
        at the depths ``h`` and floodplain states ``sig`` (sigma = Q_f / K_f),
        with their exact derivatives in h and in sigma; the discharges ``Qc``,
        ``Qf``; and the divided section's friction slope ``S`` and its
        derivative in h (for the fitted friction weight, which is formed as
        without the split). Where the channel has no area (no discharge,
        depth zero) its terms are zero: those nodes' rows hold h = 0. With
        ``hydraulics_form="scaled"``: :meth:`_parts_two_scaled`.
        ``floor`` (:meth:`_floor_two`): each part's level is lowered by its
        own floor's offset (``Dc``, ``Df``; ``under_c``, ``under_f`` where
        each acts), with the derivatives of the offsets in h and sigma
        (:meth:`_floor_parts_two`)."""
        if self.hydraulics_form == "scaled":
            return self._floor_parts_two(self._parts_two_scaled(h, sig, Hp, b, Q, B),
                                         h, Hp, b, Q, B, floor)
        g = self.g
        p = self._geometry_two(h, Hp, b, B)
        A_c, K_c, dK_c, K_f, dK_f, g2, dg2 = (p[k] for k in ("A_c", "K_c", "dK_c", "K_f", "dK_f",
                                                            "g2", "dg2"))
        Qf = K_f * sig
        Qc = Q - Qf
        on = A_c > 0
        Ac = np.where(on, A_c, 1.0)
        Kc = np.where(on, K_c, 1.0)
        uc = np.where(on, Qc / Ac, 0.0)
        dQc = -dK_f * sig                               # d Q_c / dh at sigma held
        lc = h + uc * uc / (2.0 * g)
        dlc_dh = 1.0 + np.where(on, uc / g * (dQc / Ac - Qc * b / Ac ** 2), 0.0)
        dlc_ds = np.where(on, -uc / g * K_f / Ac, 0.0)
        aQ = np.abs(Qc)
        Sc = np.where(on, Qc * aQ / Kc ** 2, 0.0)
        dSc_dh = np.where(on, 2.0 * aQ * dQc / Kc ** 2 - 2.0 * Qc * aQ * dK_c / Kc ** 3, 0.0)
        dSc_ds = np.where(on, -2.0 * aQ * K_f / Kc ** 2, 0.0)
        lf = h + g2 * sig * sig / (2.0 * g)
        dlf_dh = 1.0 + dg2 * sig * sig / (2.0 * g)
        dlf_ds = g2 * sig / g
        Sf = sig * np.abs(sig)
        dSf_ds = 2.0 * np.abs(sig)
        Kt = np.where(on, K_c + K_f, 1.0)
        S = np.where(on, (Q / Kt) ** 2, 0.0)
        dS = np.where(on, -2.0 * Q * Q * (dK_c + dK_f) / Kt ** 3, 0.0)
        out = dict(Qc=Qc, Qf=Qf, lc=lc, lf=lf, Sc=Sc, Sf=Sf, dlc_dh=dlc_dh, dlc_ds=dlc_ds,
                   dSc_dh=dSc_dh, dSc_ds=dSc_ds, dlf_dh=dlf_dh, dlf_ds=dlf_ds, dSf_ds=dSf_ds,
                   S=S, dS=dS, K_c=K_c, K_f=K_f, A_c=A_c, y=p["y"],
                   dQf_dh=dK_f * sig, dQf_ds=K_f)
        return self._floor_parts_two(out, h, Hp, b, Q, B, floor)

    def _floor_parts_two(self, p, h, Hp, b, Q, B, floor):
        """The parts ``p`` of :meth:`_parts_two` (either form) with each
        part's level lowered by its own floor's offset at its own discharge
        (Q_c, Q_f of the state; ``floor`` from :meth:`_floor_two`, None: ``p``
        as it is), and the offsets' derivatives in h and sigma through that
        discharge (``dQf_dh``, ``dQf_ds``; Q_c = Q - Q_f). Adds ``Dc``, ``Df``
        and where each acts, ``under_c``, ``under_f``."""
        if floor is None:
            return p
        mu = floor["mu"]
        W = B - b
        Dc, Dc_h, Dc_Q, uc_ = self._floor_channel(h, p["Qc"], p["lc"], Hp, b, B, Q, floor)
        Df, Df_h, Df_Q, uf_ = self._floor_part_rect(h, p["Qf"], p["lf"], W * p["y"], W, Hp, mu)
        q = dict(p)
        q["lc"], q["lf"] = p["lc"] - Dc, p["lf"] - Df
        q["dlc_dh"] = p["dlc_dh"] - (Dc_h - Dc_Q * p["dQf_dh"])
        q["dlc_ds"] = p["dlc_ds"] + Dc_Q * p["dQf_ds"]
        q["dlf_dh"] = p["dlf_dh"] - (Df_h + Df_Q * p["dQf_dh"])
        q["dlf_ds"] = p["dlf_ds"] - Df_Q * p["dQf_ds"]
        q.update(Dc=Dc, Df=Df, under_c=uc_, under_f=uf_)
        return q

    def _floor_channel(self, h, Qc, l, Hp, b, B, Q, floor):
        """The channel's floor at the depths ``h`` and its discharge ``Qc``,
        its level ``l`` there: the closed form at the weight 1/2
        (:meth:`_floor_part_rect`), else the fitted one
        (:meth:`_floor_part_fitted`). Returns D, dD/dh at Qc held, dD/dQc and
        where it acts."""
        if self._friction_fit is None:
            return self._floor_part_rect(h, Qc, l, b * h, b, 0.0, floor["mu"])
        return self._floor_part_fitted(h, Qc, Hp, b, B, Q, floor["L"], floor["mu"], floor["anchor"])

    # The stability floor per part (``flow_parts="two"`` with a
    # ``stability_floor``; AW, 2026-12-07: "Try splitting the stability
    # floor"; docs/analysis-floor-per-part/NOTES.md). The floor of the divided
    # channel (``_floor_table``) is written for one energy row per reach; with
    # two, each part's row gets its own. The standard step from the node below
    # damps a departure of the depth in a part's row where
    #     n_p = dl_p/dh + (w_p - 1/2) L s_p > 0 ,
    # l_p the part's level, s_p = -dS_p/dh, w_p the row's weight on its upper
    # node, each with the part's discharge Q_p held (the part's own
    # criticality: dl_p/dh = 1 - Fr_p**2 for the rectangle each part is). With
    # w_p independent of Q_p, n_p = 1 - Q_p**2 c_p(h), c_p a function of the
    # depth alone. The part's level is replaced by l_p - D_p with
    #     D_p(h, Q_p) = integral from h upwards of max(mu - n_p, 0)
    # at Q_p held, anchored as the divided channel's is (``_floor_anchor``),
    # and Q_p is formed from the state (h, sigma), through which D_p moves:
    # dD/dQ = 2 Q_p (integral of c_p over the depths where the floor acts).
    # The floodplain's row takes its weight mirrored, 1 - psi, which with
    # the fitted weight (psi > 1/2) makes its friction term destabilizing and
    # its D_f jump at the onset of floodplain flow by (psi - 1/2) L sigma**2
    # (docs/analysis-floor-per-part/onset_mirrored.out): the floodplain's
    # floor takes w = 1/2 (n_f = 1 - Fr_f**2), which vanishes with K_f.

    def _floor_two(self, nodes=None):
        """The settings of the per-part floor for :meth:`_parts_two` at the
        nodes ``nodes`` (a slice or indices; every node when None), or None where there
        is no floor or no two flows."""
        if self._energy_floor is None or self.flow_parts != "two":
            return None
        sl = slice(None) if nodes is None else nodes
        a = self._floor_anchor if self._floor_anchor_rule == "last" else None
        return dict(mu=float(self._energy_floor), L=self._Ldown[sl],
                    anchor=None if a is None else np.asarray(a, float)[sl])

    def _floor_part_rect(self, h, Qp, l, A, T, base, mu):
        """A part's floor at the weight 1/2 (no friction term), in closed
        form: the part is a rectangle of surface width ``T`` whose depth is
        h - ``base`` (area ``A``), its level ``l`` at the discharge ``Qp``. Its
        n = 1 - Fr**2 falls below mu at the depths under base + y*, y* =
        (Q**2 / (g T**2 (1 - mu)))**(1/3), and nowhere else, so the floor acts
        in one range, below y*, where the level becomes the line of slope mu
        through l(y*) = base + y* (3 - mu) / 2:
            l - D = mu (h - base - y*) + base + y* (3 - mu) / 2 .
        One range: an anchor at the depth before stands above it or at its
        top, where D = 0, and has no effect. Returns D, dD/dh at Qp held,
        dD/dQp, and where the floor acts."""
        g = self.g
        q2 = Qp * Qp
        on = (q2 > 0) & (T > 0) & (A > 0)
        Ts = np.where(on, T, 1.0)
        ys = np.where(on, (q2 / (g * Ts * Ts * (1.0 - mu))) ** (1.0 / 3.0), 0.0)
        under = on & (h < base + ys)
        As = np.where(under, A, 1.0)
        Qs = np.where(under, Qp, 1.0)
        F = mu * (h - base - ys) + base + 0.5 * (3.0 - mu) * ys
        D = np.where(under, l - F, 0.0)
        D_h = np.where(under, 1.0 - q2 * Ts / (g * As ** 3) - mu, 0.0)
        D_Q = np.where(under, Qs / (g * As * As) - (1.0 - mu) * ys / Qs, 0.0)
        return D, D_h, D_Q, under

    def _floor_c_channel(self, hh, Hp, b, B, Q, L, fitted=True):
        """c_c(h) of the channel's n_c = 1 - Q_c**2 c_c (see the block above):
            c_c = b / (g A_c**3) - (psi - 1/2) 2 L K_c' / K_c**3 ,
        psi the fitted weight of the node's own reach formed from the divided
        section's friction slope, rho = X / (kappa L S), X the depth of the
        divided channel's fitted length (:meth:`_fit_depth`: h, or with
        ``_fit_length = "exact"`` (1 - Fr_c**2) h_K, zero at Fr_c >= 1, its
        Fr_c from the node's discharge ``Q`` shared by conveyance, so that
        psi is a function of the depth alone), as ``_floor_parts`` has it
        (``fitted=False``: 1/2), at the depths ``hh`` (arrays of depths by
        nodes, or of nodes). Returns the two terms of c_c apart, the kinetic
        one and the friction one (with its sign: c_c is their sum)."""
        kin = 1.0 / (self.g * b * b * hh ** 3)
        if not fitted:
            return kin, np.zeros(np.shape(hh))
        p = self._geometry_two(hh, Hp, b, B)
        K_c, dK_c = p["K_c"], p["dK_c"]
        Kt = K_c + p["K_f"]
        X = self._fit_depth(hh, Hp, b, Q, B)[0]    # the fitted length's depth (``_fit_length``)
        with np.errstate(divide="ignore", invalid="ignore"):
            S = np.where(Kt > 0, (Q / np.where(Kt > 0, Kt, 1.0)) ** 2, 0.0)
            rho = np.where(S > 0, X / (self._friction_fit * L * np.where(S > 0, S, 1.0)), np.inf)
            psi = _fitted_psi(rho)[0]
            fric = np.where(K_c > 0, -(psi - 0.5) * 2.0 * L * dK_c
                            / np.where(K_c > 0, K_c, 1.0) ** 3, 0.0)
        return kin, fric

    def _floor_part_fitted(self, h, Qc, Hp, b, B, Q, L, mu, anchor, fitted=True):
        """The channel's floor with the fitted friction weight: n_c = 1 -
        Q_c**2 c_c(h) (:meth:`_floor_c_channel`), whose ranges of n_c < mu are
        found as ``_floor_table`` finds the divided channel's (a scan about
        the channel's critical depth, regula falsi in the Illinois form, the
        bank height an edge), at the discharge ``Qc`` of the state; D by
        Gauss's rule on each range (the kinetic term exactly), anchored at
        ``anchor`` as :meth:`_floor_drop` anchors. Returns D, dD/dh at Qc held,
        dD/dQc and where the floor acts. ``fitted=False``: the weight 1/2,
        where it is :meth:`_floor_part_rect` (a check of the two)."""
        n = np.size(h)
        g = self.g
        q2 = Qc * Qc
        c_of = lambda hh: sum(self._floor_c_channel(hh, Hp, b, B, Q, L, fitted))
        n_of = lambda hh: (1.0 - mu) - q2 * c_of(hh)              # n - mu
        hc = np.where(q2 > 0, (np.where(q2 > 0, q2, 1.0) / (g * b * b)) ** (1.0 / 3.0), 1.0)
        grid = hc[None, :] * self._floor_scan()[:, None]
        n_grid = n_of(grid)
        below = n_grid < 0.0
        change = below[:-1] != below[1:]
        rank = np.cumsum(change[::-1], axis=0)[::-1]
        cols = np.arange(n)
        found = []
        ranks = int(rank.max())
        if ranks:
            at_ = change[None] & (rank[None] == np.arange(1, ranks + 1)[:, None, None])
            has = at_.any(axis=1)
            j = np.argmax(at_, axis=1)
            lo, hi = grid[j, cols], grid[j + 1, cols]
            f_lo = np.where(has, n_grid[j, cols], -1.0)
            f_hi = np.where(has, n_grid[j + 1, cols], 1.0)
            last = np.zeros(lo.shape, int)
            for _ in range(60):
                open_ = hi - lo > 1e-14 * hi
                if not open_.any():
                    break
                with np.errstate(divide="ignore", invalid="ignore"):
                    x = hi - f_hi * (hi - lo) / (f_hi - f_lo)
                x = np.where(np.isfinite(x) & (x > lo) & (x < hi), x, 0.5 * (lo + hi))
                fx = n_of(np.where(open_, x, lo))
                to_lo = open_ & (np.sign(fx) == np.sign(f_lo))
                to_hi = open_ & ~to_lo
                f_hi = np.where(to_lo & (last == 1), 0.5 * f_hi, f_hi)
                f_lo = np.where(to_hi & (last == -1), 0.5 * f_lo, f_lo)
                lo, f_lo = np.where(to_lo, x, lo), np.where(to_lo, fx, f_lo)
                hi, f_hi = np.where(to_hi, x, hi), np.where(to_hi, fx, f_hi)
                at_root = open_ & (fx == 0.0)
                lo, hi = np.where(at_root, x, lo), np.where(at_root, x, hi)
                last = np.where(to_lo, 1, np.where(to_hi, -1, last))
            found = list(np.where(has, 0.5 * (lo + hi), 0.0))
        found.append(np.where((Hp > grid[0]) & (Hp < grid[-1]), Hp, 0.0))
        edges = -np.sort(-np.array(found).T, axis=1)              # (nodes, edges), greatest first
        real = edges > 0
        lower = np.concatenate([edges[:, 1:], np.zeros((n, 1))], axis=1)
        lower = np.where(lower > 0, lower, 0.5 * edges)
        top = np.where(real, edges, hc[:, None]).T                # (edges, nodes)
        bot = np.where(real, lower, 0.5 * hc[:, None]).T
        unstable = real & (n_of(0.5 * (top + bot)) < 0.0).T
        kink = self._floor_kink(Hp, b, Q, B)                      # the friction term's corner

        def c_int(lo_, hi_):
            """The integral of c_c from lo_ to hi_ (arrays whose last axis is
            the nodes): the kinetic term exactly, the friction term by
            Gauss's rule."""
            kin = (1.0 / lo_ ** 2 - 1.0 / hi_ ** 2) / (2.0 * g * b * b)
            if not fitted:
                return kin
            return kin + _gauss_split(lambda pts: self._floor_c_channel(pts, Hp, b, B, Q, L)[1],
                                      lo_, hi_ - lo_, kink)

        Gk = np.where(unstable, c_int(bot, top).T, 0.0)
        Ik = np.where(unstable, q2[:, None] * Gk - (1.0 - mu) * (top - bot).T, 0.0)
        Dt = np.concatenate([np.zeros((n, 1)), np.cumsum(Ik, axis=1)[:, :-1]], axis=1)
        Gt = np.concatenate([np.zeros((n, 1)), np.cumsum(Gk, axis=1)[:, :-1]], axis=1)

        def at(x, within):
            """D and the integral of c above the depths x (``within=False``:
            from the top of the range in which x lies)."""
            above = (edges > x[:, None]).sum(axis=1)
            inside = above > 0
            k = np.maximum(above - 1, 0)
            tp = edges[cols, k]
            D = np.where(inside, Dt[cols, k], 0.0)
            G = np.where(inside, Gt[cols, k], 0.0)
            under = inside & unstable[cols, k]
            if within and np.any(under):
                lo_ = np.where(under, x, 1.0)
                hi_ = np.where(under, tp, 2.0)
                Gp = np.where(under, c_int(lo_, hi_), 0.0)
                D = D + np.where(under, q2 * Gp - (1.0 - mu) * (tp - x), 0.0)
                G = G + Gp
            return D, G, under

        D, G, under = at(h, True)
        D_h = np.where(under, (1.0 - mu) - q2 * c_of(np.where(under, h, 1.0)), 0.0)
        if anchor is not None:
            ha = np.where(anchor > 0, anchor, 1.0)
            Da, Ga, _ = at(ha, False)
            # below the lowest range: at the top of that range (``_floor_anchor_low``)
            low, k_low = _anchor_below_lowest(edges, unstable, ha)
            low &= self._floor_anchor_low
            Da = np.where(low, Dt[cols, k_low], Da)
            Ga = np.where(low, Gt[cols, k_low], Ga)
            D = D - np.where(anchor > 0, Da, 0.0)
            G = G - np.where(anchor > 0, Ga, 0.0)
        return D, D_h, 2.0 * Qc * G, under

    def _check_two(self):
        """What the two-flow rows are written for, and a clear error elsewhere."""
        if self._energy_form != "step":
            raise ValueError('flow_parts="two" is written for the standard step '
                             '(_energy_form "step")')
        if self.split_weight not in (None, "fitted"):
            raise ValueError('split_weight must be None or "fitted"')
        if self.depth_weight not in (None, "modal"):
            raise ValueError('depth_weight must be None or "modal"')
        if self.exchange_cost not in (None, "dissipative"):
            raise ValueError('exchange_cost must be None or "dissipative"')
        if not 0.0 <= self._depression_position <= 1.0:
            raise ValueError('_depression_position must lie in [0, 1]')
        if self._energy_floor is not None:
            if self._friction_fit is None and self._friction_weight != 0.5:
                raise ValueError('the floor per part (flow_parts="two") is written for the '
                                 'friction weight 1/2 or the fitted weight')
            if self._floodplain_relief > 0:
                raise ValueError('the floor per part (flow_parts="two") is not written for a '
                                 'floodplain with relief: its floodplain is not a rectangle '
                                 '(docs/analysis-floor-per-part/NOTES.md). To fix this, '
                                 'build the solver with floodplain_relief=0 (the default '
                                 'is 0.1 m), or give stability_floor=None')
            if self.split_weight is not None:
                raise ValueError('the floor per part (flow_parts="two") is not written for '
                                 'split_weight="fitted": its weights are not those the floor '
                                 'is derived for (docs/analysis-floor-per-part/NOTES.md)')
            if self._modal_on():
                raise ValueError('the floor per part (flow_parts="two") is not written for '
                                 'depth_weight="modal": its weights couple the two parts '
                                 '(P_h), and each part\'s floor is derived for a row with its '
                                 'own weight (docs/analysis-depth-weight/BUILD.md)')

    def _sigma_dcm(self, h, H, b):
        """sigma of the divided-channel split at the depths ``h``: the root of
        the section's friction slope, Q / (K_c + K_f), the same in both parts
        (zero where there is no discharge). In bank it is the channel's."""
        p = self._geometry_two(h, np.maximum(H, 0.0), b, self._Bn)
        Kt = p["K_c"] + p["K_f"]
        on = (self._Qn > 0) & (Kt > 0)
        return np.where(on, self._Qn / np.where(on, Kt, 1.0), 0.0)

    # The cost of the lateral exchange in two flows (``flow_parts="two"``; AW,
    # 2026-12-08: "Lateral motion always costs energy without gaining any";
    # docs/analysis-exchange-cost/NOTES.md). Without it the rows charge nothing
    # for water moving between the parts: water that crosses into the slower
    # part loses its excess velocity head (each row has its own level), but
    # water that crosses into the faster part is raised to that part's level
    # for free, and water crosses at no cost of friction. The rows then admit
    # circulations (the floodplain down, the channel back up) that no energy
    # pays for (docs/analysis-creek-backflow/NOTES.md). None: no term (the rows
    # as they were). "dissipative": over each reach whose two ends are states,
    # with dQ = w Q_f(below) - Q_f(above) the water that crosses into the
    # floodplain (w the reach's share of the discharge below), each part's row
    # gains a head T_p on the side of its friction:
    #   "head" (the part that receives pays the deficit): the receiving part r,
    #       the floodplain where dQ > 0 and the channel where dQ < 0, raises the
    #       water it receives from the other part's velocity head to its own,
    #           T_r = |dQ| max(u_r**2 - u_s**2, 0) / (2 g u_r A_r) ,
    #       u the reach's mean velocity of each part (signed), A_r the receiving
    #       part's mean area (its share w below); an excess is lost, as before;
    #   "route" (the drag of the crossing water on its way): the crossing
    #       water's lateral discharge |dQ| / L, spread evenly over each part's
    #       width (each part carries its discharge evenly over its width, so
    #       it gains or loses water evenly over it), falls linearly from the
    #       bank to the valley wall over the floodplain (half its width on
    #       each side) and to the channel's center over the channel, at a
    #       lateral velocity v = (discharge) / (depth); the power of bed
    #       friction it adds, per unit of length and weight, is
    #           P = sum over the parts of  K_p**-2 d_p**(-1/3) w_p
    #               [(u_p**2 + v_0,p**2 / 3)**(3/2) - |u_p|**3] ,
    #       v_0,p = |dQ| / (2 L d_p) at the bank, d_p the part's mean depth,
    #       w_p its width (the mean of |V|**3 - |u|**3 over the width with V =
    #       (u, v), exact to second order in v / u), and it is charged to the
    #       parts in proportion to their discharges, each losing in the
    #       direction it flows: T_p = L P Q_p / (Q_c**2 + Q_f**2) (sum of Q_p
    #       T_p = L P; never divides by a part's own discharge).
    # Both terms are losses in the direction each part flows and the sum of
    # the parts' loss of energy flux over a reach is |dQ| |H_c - H_f| + L P >= 0.
    # The reaches that end on a level (the outlet's, the level junction's last)
    # have no term: their lower end is not a state.
    # With relief (``floodplain_relief``; docs/analysis-exchange-relief/NOTES.md;
    # AW, 2026-12-08: the floodplain floods first in its depressions, deeper
    # water over a smaller area, not a thin film): the floodplain's route
    # is that of its WETTED bands, of width W F (F the wetted share, ``_bands``)
    # at their own mean depth d, and the crossing water's route reaches over
    # a length l of each half-width, l = W F / 2 + p (W - W F) / 2, the wetted
    # bands spread evenly along it (share F_r = W F / (2 l) of each lateral
    # line, so the lateral velocity at the bank is v_0 = |dQ| / (2 L F_r d)):
    # p = ``_depression_position``, 0 the wetted bands beside the channel
    # (l = W F / 2, F_r = 1), 1 scattered over the whole half-width (l = W /
    # 2, F_r = F). Bed friction acts over the wetted area alone: P_f =
    # K_fp**-2 d**(-1/3) W F [(u_f**2 + v_0**2 / 3)**(3/2) - |u_f|**3]. Without
    # relief (F = 1, d = y) it is the route as before, whatever p.
    exchange_cost = None
    _exchange_terms = ("head", "route")       # the terms charged (a check)
    # 0 by default (AW, 2026-12-08): the depressions nearest the channel are
    # the first the water reaches, the swale behind an overtopped levee among
    # them, and from there it spreads outwards; it is also the most stable
    _depression_position = 0.0

    def _exchange_two(self, h, sig, Hp, b, Q, B, p, i, dn, w, L):
        """The lateral exchange's heads (``exchange_cost``) of the reaches
        below nodes ``i`` (the nodes below ``dn``, the reaches' shares ``w``
        of the discharge there, lengths ``L``), from the parts ``p`` of
        :meth:`_parts_two` at the state (h, sigma): the channel's T_c and the
        floodplain's T_f, each a :class:`_Fwd` in (h, sigma) above and (h,
        sigma) below. Each row holds ... - L (friction) - T_p."""
        g = self.g
        G = self._geometry_two(h, Hp, b, B)
        W = B - b
        Qf, dQf_h, dQf_s = p["Qf"], p["dQf_dh"], p["dQf_ds"]
        A_c = b * h
        on = A_c > 0
        Acs = np.where(on, A_c, 1.0)
        Qc = Q - Qf
        uc = np.where(on, Qc / Acs, 0.0)
        duc_h = np.where(on, -dQf_h / Acs - Qc * b / Acs ** 2, 0.0)
        duc_s = np.where(on, -dQf_s / Acs, 0.0)
        wet = G["g2"] > 0
        rg = np.sqrt(np.where(wet, G["g2"], 1.0))     # K_f / A_f
        uf = np.where(wet, rg * sig, 0.0)
        duf_h = np.where(wet, G["dg2"] / (2.0 * rg) * sig, 0.0)
        duf_s = np.where(wet, rg, 0.0)
        y = G["y"]
        dy = (y > 0).astype(float)
        rel = self._floodplain_relief > 0
        if rel:      # the wetted bands (``_bands``): their share F and mean depth d
            _, F, _, _, dw, ddw, dF = self._bands(h - Hp)
            dy = F
        zero = np.zeros(np.size(h))
        one = np.ones(np.size(h))

        def ends(v, dh, ds):
            return (_Fwd.node(v[i], (dh[i], ds[i]), (0, 1)),
                    _Fwd.node(v[dn], (dh[dn], ds[dn]), (2, 3)))

        Qf_u, Qf_d = ends(Qf, dQf_h, dQf_s)
        uc_u, uc_d = ends(uc, duc_h, duc_s)
        uf_u, uf_d = ends(uf, duf_h, duf_s)
        y_u, y_d = ends(y, dy, zero)
        h_u, h_d = ends(h, one, zero)
        dQ = w * Qf_d - Qf_u
        Qbc = 0.5 * ((Q[i] - Qf_u) + w * (Q[dn] - Qf_d))
        Qbf = 0.5 * (Qf_u + w * Qf_d)
        ubc, ubf = 0.5 * (uc_u + uc_d), 0.5 * (uf_u + uf_d)
        Tc = _Fwd(np.zeros(i.size), np.zeros((4, i.size)))
        Tf = _Fwd(np.zeros(i.size), np.zeros((4, i.size)))
        terms = self._exchange_terms
        with np.errstate(divide="ignore", invalid="ignore"):
            if "head" in terms:
                dc = ubc * ubc - ubf * ubf                 # > 0 where the channel is the faster
                Abc = 0.5 * (b[i] * h_u + w * b[dn] * h_d)
                Abf = 0.5 * (W[i] * y_u + w * W[dn] * y_d)
                kc = (dQ.v < 0) & (dc.v > 0)               # the channel receives, and is faster
                kf = (dQ.v > 0) & (dc.v < 0)               # the floodplain receives, and is faster
                safe = lambda x, k: x.where(k, 1.0)
                Tc = Tc + ((-dQ) * dc / (2.0 * g * safe(ubc, kc) * safe(Abc, kc))).where(kc)
                Tf = Tf + (dQ * (-dc) / (2.0 * g * safe(ubf, kf) * safe(Abf, kf))).where(kf)
            if "route" in terms:
                yb, hb = 0.5 * (y_u + y_d), 0.5 * (h_u + h_d)
                Wb, bb = 0.5 * (W[i] + W[dn]), 0.5 * (b[i] + b[dn])
                q2 = dQ * dQ / (4.0 * L * L)               # (|dQ| / (2 L))**2, each side's
                P = _Fwd(np.zeros(i.size), np.zeros((4, i.size)))
                fr2 = None
                if rel:      # the wetted bands' width, depth and share of the route
                    F_u, F_d = ends(F, dF, zero)
                    d_u, d_d = ends(dw, ddw, zero)
                    Wfb = 0.5 * (W[i] * F_u + W[dn] * F_d)
                    yb = 0.5 * (d_u + d_d)
                    kf_ = Wfb.v > 0
                    fb = Wfb.where(kf_, 1.0) / Wb
                    pos = self._depression_position
                    fr = fb / (fb + pos * (1.0 - fb))
                    fr2 = (fr * fr).where(kf_, 1.0)
                    Wb = Wfb
                for d, K, wd, u, fpl in ((yb, self._Kfp, Wb, ubf, True),
                                         (hb, self._K, bb, ubc, False)):
                    k = d.v > 0
                    ds = d.where(k, 1.0)
                    s = u * u
                    v2 = q2 / (ds * ds)
                    if fr2 is not None and fpl:        # the route's wetted share
                        v2 = v2 / fr2
                    part = (ds.power(-1.0 / 3.0) * (wd / K ** 2)
                            * ((s + v2 / 3.0).power(1.5) - s.power(1.5)))
                    P = P + part.where(k)
                den = Qbc * Qbc + Qbf * Qbf
                k = den.v > 0
                dens = den.where(k, 1.0)
                Tc = Tc + (L * P * Qbc / dens).where(k)
                Tf = Tf + (L * P * Qbf / dens).where(k)
        return Tc, Tf

    def _energy_rows_two(self, zt, zf, h, sig, b, partials=False):
        """The two energy rows of every node (``flow_parts="two"``) at fixed bed
        and widths: the channel's (rows 0 to n - 1) and the floodplain's (rows
        n to 2 n - 1), and with ``partials`` their Jacobian with respect to
        the depths (columns 0 to n - 1) and sigma (columns n to 2 n - 1).

        Below a node (the standard step, ``psi`` the friction weight of the
        reach, fitted or not, formed from the divided section's friction
        slope as without the split), for each part p of the channel c and the
        floodplain f:

            z_t + l_p (node) - (z_t + l_p) (node below)
                - L (psi S_p (node) + (1 - psi) S_p (node below)) = 0 ,

        l_p the depth plus the part's own velocity head. Below the last node
        of a tributary, the node below is the trunk's first, with its own
        split (``junction="energy"``); with ``junction="level"`` that reach
        ends as the outlet's does on a water level, on a section of the
        tributary's own on the trunk's thalweg under the trunk's water
        surface (the channel's row alone), and the trunk's first node is a
        head of the split. At the outlet: with normal flow, each
        part's friction slope is the slope of the thalweg to base level;
        with a water level, the lower end is the section at base level at
        the depth of that level, its discharge split as the divided channel
        splits it (base level has no state), its channel feeling the level on
        its own (:meth:`_felt_two`). A node with no discharge holds h = 0 and
        sigma = 0."""
        n = self._n
        H = zf - zt
        Hp = np.maximum(H, 0.0)
        Q, B = self._Qn, self._Bn
        p = self._parts_two(h, sig, Hp, b, Q, B, self._floor_two())
        i, L, o = self._inn, self._Ldown, self._out
        dn = self._down[i]
        Lc, Lf = zt + p["lc"], zt + p["lf"]
        fit = self._friction_fit is not None
        if fit:
            # the fitted length's depth X (``_fit_length``): d rho = c (S dX - X dS)
            X, dX = self._fit_depth(h, Hp, b, Q, B)
            psi, dpsi, c_u, c_d, lam_n, S_n = self._fitted_weight({"S": p["S"], "hfit": X}, h)
            rate = p["S"] * dX - X * p["dS"]
        else:
            psi = np.full(n, float(self._friction_weight))
        level = self.junction == "level" and self._trib_end.size > 0
        if level:
            # the reach below each tributary's last node t ends on a section of
            # t's own (channel, banks, valley, discharge) on the trunk's thalweg
            # under the trunk's water surface, as the outlet's ends on a water
            # level given at base level: the channel's row alone, the channel
            # feeling that level on its own (``_felt_two``); with the fitted
            # weight, the reach's weight is formed from node t and that section
            t = self._trib_end
            m = self._down[t]
            v = self._felt_two(h[m], Hp[t], b[t], Q[t], B[t], self._floor_two(t))
            if fit:
                dry_t = Q[t] == 0
                S_v = np.where(dry_t, 1.0, v["S"])
                X_v, dX_v = self._fit_depth(v["hv"], Hp[t], b[t], Q[t], B[t])   # ``_fit_length``
                lam_v = np.where(dry_t, 0.0, X_v / S_v)
                psi[t], dpsi[t], c_u[t], c_d[t] = _fitted_pair(
                    lam_n[t], S_n[t], lam_v, S_v, self._friction_fit * L[t] * 0.5, dry_t)
            i = i[~np.isin(i, t)]              # the other reaches
            dn = self._down[i]
        Gc, Gf = np.zeros(n), np.zeros(n)
        Gc[i] = Lc[i] - Lc[dn] - L[i] * (psi[i] * p["Sc"][i] + (1.0 - psi[i]) * p["Sc"][dn])
        # the floodplain's row of each reach is the row of the node below it
        # (by each reach's share of the discharge arriving there, at a
        # junction): the split relaxes downstream. Here psi is the constant
        # weight and each row is the trapezoid; a fitted weight always takes
        # the split's weight below (decision 4 of docs/analysis-depth-weight/
        # BUILD.md: the floodplain's row with the channel's weight mirrored,
        # 1 - psi on the node above, is gone)
        w = self._q_share[i]
        # with the floor per part (and the fitted weight) the floodplain's row
        # takes the weight 1/2, the weight its floor is derived for
        # (``_floor_two``): mirrored and fitted, its friction term amplifies a
        # departure where the floor acts (docs/analysis-floor-per-part/NOTES.md).
        # ``_floor_floodplain_half = False``: mirrored (a check). Without the
        # floor a fitted weight always takes the split's weight below
        # (decision 4 of docs/analysis-depth-weight/BUILD.md: the floodplain's
        # row with the channel's weight mirrored, 1 - psi on the node above,
        # is gone there); with the constant weight each row is the trapezoid.
        fp_half = self._energy_floor is not None and getattr(self, "_floor_floodplain_half", True)
        pf = np.full(n, 0.5) if fp_half else 1.0 - psi
        np.add.at(Gf, dn, w * (Lf[i] - Lf[dn] - L[i] * (pf[i] * p["Sf"][i]
                                                         + (1.0 - pf[i]) * p["Sf"][dn])))
        # a fitted weight carries the split's (decision 4), but under the floor
        sw = self.split_weight == "fitted" or (fit and self._energy_floor is None)
        if sw:     # the split's own weight (``split_weight``): the two rows above again
            lam, dlam = self._split_length(h, Hp, b, B)
            pss, dpss, e_u, e_d = self._split_pair(lam[i], lam[dn], L[i])
            Sb, dSb_h, dSb_s = self._mean_slope_two(h, sig, Hp, b, Q, B, p)
            kb = psi[i] + pss - 1.0
            fr = lambda S_p: (1.0 - pss) * S_p[i] + pss * S_p[dn] + kb * (Sb[i] - Sb[dn])
            Gc, Gf = np.zeros(n), np.zeros(n)
            Gc[i] = Lc[i] - Lc[dn] - L[i] * fr(p["Sc"])
            np.add.at(Gf, dn, w * (Lf[i] - Lf[dn] - L[i] * fr(p["Sf"])))
        md = self._modal_on()
        if md:     # the modal depth weight (``depth_weight``), held: the two rows again
            Psi = self._held_Psi()
            if level:                          # the reaches other than the tributaries' last
                Psi = Psi[~np.isin(self._inn, t)]
            fc, ff = self._modal_friction(Psi, p["Sc"], p["Sf"], i, dn)
            Gc, Gf = np.zeros(n), np.zeros(n)
            Gc[i] = Lc[i] - Lc[dn] - L[i] * fc
            np.add.at(Gf, dn, w * (Lf[i] - Lf[dn] - L[i] * ff))
        ex = self.exchange_cost is not None
        if ex:     # the lateral exchange's cost (``exchange_cost``), on the side of friction
            Tc, Tf = self._exchange_two(h, sig, Hp, b, Q, B, p, i, dn, w, L[i])
            Gc[i] = Gc[i] - Tc.v
            np.add.at(Gf, dn, -w * Tf.v)
        if level:      # the channel's row of each tributary's last reach
            Lt, pt = L[t], psi[t]
            Gc[t] = Lc[t] - (zt[m] + v["lc"]) - Lt * (pt * p["Sc"][t] + (1.0 - pt) * v["Sc"])
        # where no water arrives from above (a head), the parts have one
        # friction slope: the divided channel's split; so too at the trunk's
        # first node under the level junction, which no floodplain row reaches
        Q_above = np.zeros(n)
        np.add.at(Q_above, self._down[self._inn], Q[self._inn])
        top = np.flatnonzero((Q_above == 0) & (Q > 0))
        if level:
            top = np.union1d(top, m[Q[m] > 0])
        Gf[top] = L[top] * (p["Sf"][top] - p["Sc"][top])
        zt_bl = self.z_bl - Hp[o]
        normal = isinstance(self.water_level, str)
        if normal:
            Gc[o] = p["Sc"][o] * L[o] - (zt[o] - zt_bl)
        else:
            h_b = float(self.water_level) - zt_bl
            if not h_b > 0:
                raise ValueError("the water level at base level is not above the thalweg there")
            one = slice(o, o + 1)
            hb = np.array([h_b])
            # the channel's level as it feels the level given (``_felt_two``)
            pb = self._felt_two(hb, Hp[one], b[one], Q[one], B[one], self._floor_two(one))
            psi_o, out_g = 1.0, None
            if fit and self._outlet_fit:
                dry_o = Q[o] == 0
                S_o = p["S"][o] if not dry_o else 1.0
                lam_o = X[o] / S_o if not dry_o else 0.0
                X_b = self._fit_depth(pb["hv"], Hp[one], b[one], Q[one], B[one])[0][0]
                ps, dps, cu, _ = _fitted_pair(np.array(lam_o), np.array(S_o),
                                              np.array(X_b / pb["S"][0]), np.array(pb["S"][0]),
                                              self._friction_fit * L[o] * 0.5, np.array(dry_o))
                psi_o, out_g = float(ps), (float(dps), float(cu))
            Gc[o] = Lc[o] - (zt_bl + pb["lc"][0]) - L[o] * (psi_o * p["Sc"][o]
                                                            + (1.0 - psi_o) * pb["Sc"][0])
        dry = Q == 0
        Gc = np.where(dry, h, Gc)
        Gf = np.where(dry, sig, Gf)
        G = np.concatenate([Gc, Gf])
        if not partials:
            return G, None
        rows, cols, vals = [], [], []

        def add(r, c, v):
            r = np.atleast_1d(r)
            rows.append(r); cols.append(np.broadcast_to(np.atleast_1d(c), r.shape))
            vals.append(np.broadcast_to(np.asarray(v, float), r.shape))

        for r, wr, ps_i, sgn, dl_h, dl_s, dS_h, dS_s, S_p in (
                (i, 1.0, psi[i], 1.0, p["dlc_dh"], p["dlc_ds"], p["dSc_dh"], p["dSc_ds"], p["Sc"]),
                (n + dn, w, pf[i], -1.0, p["dlf_dh"], p["dlf_ds"], np.zeros(n), p["dSf_ds"],
                 p["Sf"])):
            if sw or md:                       # the split's or the modal weight: below
                break
            add(r, i, wr * (dl_h[i] - L[i] * ps_i * dS_h[i]))
            add(r, n + i, wr * (dl_s[i] - L[i] * ps_i * dS_s[i]))
            add(r, dn, wr * (-dl_h[dn] - L[i] * (1.0 - ps_i) * dS_h[dn]))
            add(r, n + dn, wr * (-dl_s[dn] - L[i] * (1.0 - ps_i) * dS_s[dn]))
            if fit and not (sgn < 0 and fp_half):          # through the weight
                q = -sgn * wr * L[i] * (S_p[i] - S_p[dn]) * dpsi[i]
                add(r, i, q * c_u[i] * rate[i])
                add(r, dn, q * c_d[i] * rate[dn])
        if md:     # the modal weight, held: Psi S(up) + (I - Psi) S(down), no terms through Psi
            self._modal_jacobian(add, p, Psi, i, dn, L[i], w)
        if sw and not md:
            for r, wr, dl_h, dl_s, dS_h, dS_s, S_p in (
                    (i, 1.0, p["dlc_dh"], p["dlc_ds"], p["dSc_dh"], p["dSc_ds"], p["Sc"]),
                    (n + dn, w, p["dlf_dh"], p["dlf_ds"], np.zeros(n), p["dSf_ds"], p["Sf"])):
                add(r, i, wr * (dl_h[i] - L[i] * ((1.0 - pss) * dS_h[i] + kb * dSb_h[i])))
                add(r, n + i, wr * (dl_s[i] - L[i] * ((1.0 - pss) * dS_s[i] + kb * dSb_s[i])))
                add(r, dn, wr * (-dl_h[dn] - L[i] * (pss * dS_h[dn] - kb * dSb_h[dn])))
                add(r, n + dn, wr * (-dl_s[dn] - L[i] * (pss * dS_s[dn] - kb * dSb_s[dn])))
                # through psi_s (lambda of each end, a function of its depth)
                q = -wr * L[i] * (S_p[dn] - S_p[i] + Sb[i] - Sb[dn]) * dpss
                add(r, i, q * e_u * dlam[i])
                add(r, dn, q * e_d * dlam[dn])
                if fit:                        # through psi_h, on the mean slope
                    q = -wr * L[i] * (Sb[i] - Sb[dn]) * dpsi[i]
                    add(r, i, q * c_u[i] * rate[i])
                    add(r, dn, q * c_d[i] * rate[dn])
        if ex:
            for T, r, wr in ((Tc, i, 1.0), (Tf, n + dn, w)):
                for k, col in enumerate((i, n + i, dn, n + dn)):
                    add(r, col, -wr * T.d[k])
        if level:      # each tributary's last reach: node t, and the section below in h_m
            add(t, t, p["dlc_dh"][t] - Lt * pt * p["dSc_dh"][t])
            add(t, n + t, p["dlc_ds"][t] - Lt * pt * p["dSc_ds"][t])
            add(t, m, -(v["lc_h"] + Lt * (1.0 - pt) * v["Sc_h"]))
            if fit:                            # through the weight, of node t and the section below
                q = -Lt * (p["Sc"][t] - v["Sc"]) * dpsi[t]
                add(t, t, q * c_u[t] * rate[t])
                add(t, m, q * c_d[t] * (S_v * dX_v * v["hv_h"] - X_v * v["S_h"]))
        add(n + top, top, -L[top] * p["dSc_dh"][top])
        add(n + top, n + top, L[top] * (p["dSf_ds"][top] - p["dSc_ds"][top]))
        if normal:
            add(o, o, L[o] * p["dSc_dh"][o])
            add(o, n + o, L[o] * p["dSc_ds"][o])
        else:
            add(o, o, p["dlc_dh"][o] - L[o] * psi_o * p["dSc_dh"][o])
            add(o, n + o, p["dlc_ds"][o] - L[o] * psi_o * p["dSc_ds"][o])
            if out_g is not None:
                q = -L[o] * (p["Sc"][o] - pb["Sc"][0]) * out_g[0] * out_g[1]
                add(o, o, q * rate[o])
        rows, cols, vals = (np.concatenate(v) for v in (rows, cols, vals))
        if dry.any():
            on = np.flatnonzero(dry)
            keep = ~np.concatenate([dry, dry])[rows]
            rows = np.concatenate([rows[keep], on, n + on])
            cols = np.concatenate([cols[keep], on, n + on])
            vals = np.concatenate([vals[keep], np.ones(2 * on.size)])
        J = sparse.csr_matrix((vals, (rows, cols)), shape=(2 * n, 2 * n))
        return G, J

    def _sigma_dcm_one(self, h, Hp, b, j):
        """sigma of the divided-channel split of node ``j``'s section (its
        discharge and valley width) at the depth ``h`` (arrays of one)."""
        p = self._geometry_two(h, Hp, b, self._Bn[j:j + 1])
        Kt = p["K_c"] + p["K_f"]
        Q = self._Qn[j]
        return np.where((Q > 0) & (Kt > 0), Q / np.where(Kt > 0, Kt, 1.0), 0.0)

    # The two flows in the scaled form (``flow_parts="two"`` with
    # ``hydraulics_form="scaled"``; docs/analysis-two-flow-level-scaled/NOTES.md).
    # The section's shape is that of :meth:`_conveyance_scaled` (each part over
    # its channel taken wide: k_c, k_f, a_f, and k_f / a_f), with its exact
    # derivatives in the depth; the parts' terms are written in eta = h / h_ref,
    # h_ref = (Q / (K b))**(3/5) (:meth:`_reference_depth`), and the
    # floodplain's share phi = eta**(5/3) k_f sigma, so that the discharge
    # enters through h_ref alone and never divides. Newton's unknowns are those
    # of the plain form (eta of :meth:`_depth_scale` and sigma / sigma_ref).

    def _shape_two_scaled(self, h, Hp, b, B, derivatives=True):
        """The scaled section's shape ratios (:meth:`_conveyance_scaled`) and
        their exact derivatives in the depth: ``kc`` = K_c / (K b h**(5/3)),
        ``kf`` = K_f / (K b h**(5/3)), ``kfa`` = k_f / a_f (the floodplain's
        velocity per unit of sigma over K h**(2/3)), each with ``d`` before
        its name for d/dh, after Debord's drag where it is asked for; ``y``
        the mean depth over the floodplain. Zero where the depth is zero (the
        floodplain's ratios), the flat floodplain's limit with relief.
        ``derivatives=False``: ``kc``, ``kf``, ``kfa`` and ``y`` alone, by the
        same arithmetic (bit-identical)."""
        use_R = self.closure.hydraulic_radius
        K, Kr_f = self._K, self._Kfp
        W = B - b
        inb = (h < Hp).astype(float)
        on = h > 0
        hs = np.where(on, h, 1.0)
        one = np.ones(np.shape(h))
        with np.errstate(divide="ignore", invalid="ignore"):
            if use_R:
                P = b + 2.0 * np.minimum(h, Hp)
                rc = b / P
                if derivatives:
                    drc = -2.0 * b * inb / P ** 2
            else:
                rc, drc = one, 0.0 * one
            kc0 = rc ** (2 / 3.0)
            if derivatives:
                dkc0 = (2 / 3.0) * rc ** (-1 / 3.0) * drc
            s = self._floodplain_relief
            if s > 0:
                # a floodplain with relief (``_conveyance_scaled``): with the
                # bands' mean depth y and m = mean of their depths to the 5/3,
                # a_f = (W / b) y / h, k_f / a_f = (K_fp / K) m / (y h**(2/3))
                y, dy, m, dm = self._bands(h - Hp)[:4]     # (the shape: ``_bands``)
                wet = on & (y > 0)
                ys = np.where(wet, y, 1.0)
                h23 = hs ** (2 / 3.0)
                a_f = np.where(wet, (W / b) * ys / hs, 0.0)
                ratio = np.where(wet, m / ys, 0.0)
                rf = np.where(wet, ratio ** 1.5 / hs, 0.0)
                kfa0 = np.where(wet, (Kr_f / K) * m / (ys * h23), 0.0)
                if derivatives:
                    da_f = np.where(wet, (W / b) * (dy * hs - ys) / hs ** 2, 0.0)
                    drat = np.where(wet, (dm * ys - m * dy) / ys ** 2, 0.0)
                    drf = np.where(wet, 1.5 * ratio ** 0.5 * drat / hs - rf / hs, 0.0)
                    dkfa0 = np.where(wet, (Kr_f / K) * (dm / (ys * h23) - m * dy / (ys ** 2 * h23)
                                                        - (2 / 3.0) * m / (ys * h23 * hs)), 0.0)
            else:
                y = np.maximum(h - Hp, 0.0)
                wet = on & (y > 0)
                ys = np.where(wet, y, 1.0)
                yh = np.where(wet, ys / hs, 0.0)                    # y / h
                dyh = np.where(wet, Hp / hs ** 2, 0.0)
                if use_R:
                    D = W + 2.0 * ys
                    rf, drf = yh * W / D, dyh * W / D - 2.0 * yh * W / D ** 2
                else:
                    rf, drf = yh, dyh
                a_f, da_f = (W / b) * yh, (W / b) * dyh
                rs = np.where(wet, rf, 1.0)
                kfa0 = np.where(wet, (Kr_f / K) * rs ** (2 / 3.0), 0.0)
                if derivatives:
                    dkfa0 = np.where(wet, (Kr_f / K) * (2 / 3.0) * rs ** (-1 / 3.0) * drf, 0.0)
            kf0 = a_f * kfa0
            kc, kf, kfa = kc0, kf0, kfa0
            if derivatives:
                dkf0 = da_f * kfa0 + a_f * dkfa0
                dkc, dkf, dkfa = dkc0, dkf0, dkfa0
            if self.floodplain_interaction == "debord":
                # Debord's factors (``_geometry_two``) in the ratios: r = rf / rc,
                # A_c / A_f = 1 / a_f
                A0 = 0.9 * (Kr_f / K) ** (1 / 6.0)
                r = np.where(wet, rf / rc, 0.0)
                low = r < 0.3
                a = np.pi / 0.3
                A = np.where(low, 0.5 * (1.0 - A0) * np.cos(a * np.minimum(r, 0.3))
                             + 0.5 * (1.0 + A0), A0)
                afs = np.where(wet, a_f, 1.0)
                Gd = np.where(wet, (1.0 - A * A) / afs, 0.0)
                gain = np.sqrt(1.0 + Gd)
                kc, kf, kfa = A * kc0, gain * kf0, gain * kfa0
                if derivatives:
                    dr = np.where(wet, (drf * rc - rf * drc) / rc ** 2, 0.0)
                    dA = np.where(low, -0.5 * (1.0 - A0) * np.sin(a * np.minimum(r, 0.3)) * a * dr, 0.0)
                    dGd = np.where(wet, -da_f / afs ** 2 * (1.0 - A * A) - 2.0 * A * dA / afs, 0.0)
                    dkc = dA * kc0 + A * dkc0
                    dkf = dGd / (2.0 * gain) * kf0 + gain * dkf0
                    dkfa = dGd / (2.0 * gain) * kfa0 + gain * dkfa0
        if not derivatives:
            return dict(kc=kc, kf=kf, kfa=kfa, y=y)
        return dict(kc=kc, dkc=dkc, kf=kf, dkf=dkf, kfa=kfa, dkfa=dkfa, y=y)

    def _geometry_two_scaled(self, h, Hp, b, B, derivatives=True):
        """:meth:`_geometry_two` from the scaled section (:meth:`_shape_two_scaled`):
        K_c = K b h**(5/3) k_c, K_f = K b h**(5/3) k_f, g2 = K**2 h**(4/3)
        (k_f / a_f)**2, each with its derivative in the depth.
        ``derivatives=False``: ``A_c``, ``K_c``, ``K_f`` and ``y`` alone."""
        c = self._shape_two_scaled(h, Hp, b, B, derivatives)
        K = self._K
        on = h > 0
        hs = np.where(on, h, 1.0)
        h53 = hs ** (5 / 3.0)
        Kb = K * b
        K_c = np.where(on, Kb * h53 * c["kc"], 0.0)
        K_f = np.where(on, Kb * h53 * c["kf"], 0.0)
        if not derivatives:
            return dict(A_c=b * h, K_c=K_c, K_f=K_f, y=c["y"])
        h23 = hs ** (2 / 3.0)
        dK_c = np.where(on, Kb * ((5 / 3.0) * h23 * c["kc"] + h53 * c["dkc"]), 0.0)
        dK_f = np.where(on, Kb * ((5 / 3.0) * h23 * c["kf"] + h53 * c["dkf"]), 0.0)
        g2 = np.where(on, K * K * hs ** (4 / 3.0) * c["kfa"] ** 2, 0.0)
        dg2 = np.where(on, K * K * ((4 / 3.0) * hs ** (1 / 3.0) * c["kfa"] ** 2
                                    + 2.0 * hs ** (4 / 3.0) * c["kfa"] * c["dkfa"]), 0.0)
        return dict(A_c=b * h, K_c=K_c, dK_c=dK_c, K_f=K_f, dK_f=dK_f, g2=g2, dg2=dg2, y=c["y"])

    def _parts_two_scaled(self, h, sig, Hp, b, Q, B):
        """:meth:`_parts_two` in the scaled form, the same keys. With eta =
        h / h_ref, the floodplain's share phi = eta**(5/3) k_f sigma and
        Fr_ref**2 = K**2 h_ref**(1/3) / g:

            l_c = h + h_ref Fr_ref**2 (1 - phi)**2 / (2 eta**2) ,
            S_c = v |v| ,   v = Q_c / K_c = (1 - phi) eta**(-5/3) / k_c ,
            l_f = h + K**2 h**(4/3) (k_f / a_f)**2 sigma**2 / (2 g) ,
            S_f = sigma |sigma| ,
            S   = eta**(-10/3) / (k_c + k_f)**2   (the divided section's) ,

        Q_c = Q (1 - phi), Q_f = Q phi. Where there is no discharge (h_ref =
        0) or no depth, phi = 0 and the channel's terms are zero, as in the
        plain form."""
        g, K = self.g, self._K
        c = self._shape_two_scaled(h, Hp, b, B)
        kc, dkc, kf, dkf, kfa, dkfa = (c[k] for k in ("kc", "dkc", "kf", "dkf", "kfa", "dkfa"))
        h_ref = self._reference_depth(Q, b)
        on = (h_ref > 0) & (h > 0)
        hs, hr = np.where(on, h, 1.0), np.where(on, h_ref, 1.0)
        eta = hs / hr
        e53 = eta ** (-5 / 3.0)
        de53 = -(5 / 3.0) * e53 / hs
        eta53 = 1.0 / e53
        kcs = np.where(on, kc, 1.0)
        phi = np.where(on, eta53 * kf * sig, 0.0)
        dphi_h = np.where(on, (5 / 3.0) * phi / hs + eta53 * dkf * sig, 0.0)
        dphi_s = np.where(on, eta53 * kf, 0.0)
        v = np.where(on, (1.0 - phi) * e53 / kcs, 0.0)
        dv_h = np.where(on, (-dphi_h * e53 + (1.0 - phi) * de53) / kcs - v * dkc / kcs, 0.0)
        dv_s = np.where(on, -dphi_s * e53 / kcs, 0.0)
        av = np.abs(v)
        Sc, dSc_dh, dSc_ds = v * av, 2.0 * av * dv_h, 2.0 * av * dv_s
        Cc = np.where(on, K * K * hr ** (4 / 3.0) / (2.0 * g), 0.0)     # h_ref Fr_ref**2 / 2
        q = 1.0 - phi
        lc = h + Cc * q * q / eta ** 2
        dlc_dh = 1.0 + Cc * (-2.0 * q * dphi_h / eta ** 2 - 2.0 * q * q / (eta ** 3 * hr))
        dlc_ds = -2.0 * Cc * q * dphi_s / eta ** 2
        Cf = K * K / (2.0 * g)
        h43 = np.where(h > 0, h, 0.0) ** (4 / 3.0)
        lf = h + Cf * h43 * kfa * kfa * sig * sig
        dlf_dh = 1.0 + Cf * sig * sig * np.where(
            h > 0, (4 / 3.0) * np.where(h > 0, h, 1.0) ** (1 / 3.0) * kfa * kfa
            + 2.0 * h43 * kfa * dkfa, 0.0)
        dlf_ds = 2.0 * Cf * h43 * kfa * kfa * sig
        Sf, dSf_ds = sig * np.abs(sig), 2.0 * np.abs(sig)
        kap = np.where(on, kc + kf, 1.0)
        S = np.where(on, e53 * e53 / kap ** 2, 0.0)
        dS = np.where(on, 2.0 * e53 * de53 / kap ** 2 - 2.0 * e53 * e53 * (dkc + dkf) / kap ** 3, 0.0)
        hs53 = np.where(h > 0, h, 0.0) ** (5 / 3.0)
        return dict(Qc=Q * q, Qf=Q * phi, lc=lc, lf=lf, Sc=Sc, Sf=Sf, dlc_dh=dlc_dh, dlc_ds=dlc_ds,
                    dSc_dh=dSc_dh, dSc_ds=dSc_ds, dlf_dh=dlf_dh, dlf_ds=dlf_ds, dSf_ds=dSf_ds,
                    S=S, dS=dS, K_c=K * b * hs53 * kc, K_f=K * b * hs53 * kf, A_c=b * h, y=c["y"],
                    dQf_dh=Q * dphi_h, dQf_ds=Q * dphi_s)

    # The level junction and the level at base level under two flows (AW,
    # 2026-12-07; docs/analysis-two-flow-level-scaled/NOTES.md). A reach that
    # ends on a level (the outlet's, on a water level given at base level; with
    # ``junction="level"`` each tributary's last reach, on the trunk's water
    # surface) has the channel's row alone: the section at its lower end has no
    # state, its discharge split as the divided channel splits it at the
    # level's depth, and the split, which relaxes downstream, has nothing there
    # to set. So the trunk's first node is a head of the split (one friction
    # slope in both parts), as a node with no water arriving is. The channel
    # feels the level on its own (``_froude_parts``): its specific energy with
    # its discharge held, E_c(h) = h + (Q_c / (b h))**2 / 2g, whose slope
    # x_c = 1 - Fr_c**2 sets the fade (:meth:`_felt`, ``froude_fade_width``).
    # The channel is a rectangle, so the level felt and the depth on its
    # subcritical branch are closed forms in u = h / h_c, h_c the critical
    # depth of its discharge (:meth:`_felt_rectangle`).

    @staticmethod
    def _felt_rectangle(u, dl):
        """The level felt by a rectangle at a depth u critical depths over its
        floor, offered from below, in units of the critical depth: the energy
        head felt F(u) (at u >= u_2, where x = 1 - u**-3 >= delta, the
        specific energy u + 1 / (2 u**2) itself), the depth on its subcritical
        branch G(u), and dF/du = w(x), dG/du = dw/dx (:meth:`_fade_weight`).
        delta = ``dl``. Below the band (x <= -delta) neither depends on u. In
        the band, with w = ((1 + delta) - v**-3)**2 / (4 delta) and dw/dx =
        ((1 + delta) - v**-3) / (2 delta), F(u) = e(u_2) - int_u^u_2 w dv and
        G(u) = u_2 - int_u^u_2 dw/dx dv, integrated in closed form."""
        e = lambda v: v + 0.5 / (v * v)
        us = np.where(np.isfinite(u), u, 1.0)
        if dl == 0.0:
            full = u >= 1.0
            return (np.where(full, e(us), 1.5), np.where(full, 1.0 - us ** -3.0, 0.0),
                    np.where(full, us, 1.0), np.where(full, 1.0, 0.0))
        a = 1.0 + dl
        u2, u1 = (1.0 - dl) ** (-1 / 3.0), a ** (-1 / 3.0)
        P = lambda v: (a * a * v + a / (v * v) - v ** -5.0 / 5.0) / (4.0 * dl)
        R = lambda v: (a * v + 0.5 / (v * v)) / (2.0 * dl)
        ub = np.clip(us, u1, u2)
        F = e(u2) - (P(u2) - P(ub))
        G = u2 - (R(u2) - R(ub))
        band = (u > u1) & (u < u2)
        dF = np.where(band, (a - ub ** -3.0) ** 2 / (4.0 * dl), 0.0)
        dG = np.where(band, (a - ub ** -3.0) / (2.0 * dl), 0.0)
        full = u >= u2
        return (np.where(full, e(us), F), np.where(full, 1.0 - us ** -3.0, dF),
                np.where(full, us, G), np.where(full, 1.0, dG))

    def _felt_two(self, hL, Hp, b, Q, B, floor=None):
        """The sections of bank heights ``Hp`` (>= 0), channel widths ``b``,
        discharges ``Q`` and valley widths ``B`` under a level offered from
        below at the depths ``hL`` (``flow_parts="two"``): the discharge split
        as the divided channel splits it at ``hL`` (sigma = Q / (K_c + K_f)),
        and the channel's energy level the one that it feels with its
        discharge Q_c held (:meth:`_felt_rectangle`), its friction slope taken
        at its depth on its subcritical branch, Q_c |Q_c| / K_c**2 there.
        Where the channel feels the level in full (x_c >= delta) these are the
        terms of :meth:`_parts_two` at ``hL`` exactly. Returns the channel's
        level ``lc`` and friction slope ``Sc``, the divided section's friction
        slope ``S`` and the depth ``hv`` at which it is taken, and each one's
        derivative in hL (``_h``), the split following it. ``floor`` (the
        node's own, :meth:`_floor_two`): the channel's level is lowered by
        the node's channel floor at the depth ``hv`` and the discharge Q_c,
        as the divided channel lowers the level's energy by the node's D
        (``Dc``, ``under_c``)."""
        g, dl = self.g, self.froude_fade_width
        G = self._geometry_two(hL, Hp, b, B)
        Kt, dKt = G["K_c"] + G["K_f"], G["dK_c"] + G["dK_f"]
        on = (Q > 0) & (Kt > 0)
        Kts = np.where(on, Kt, 1.0)
        sig = np.where(on, Q / Kts, 0.0)
        dsig = np.where(on, -Q * dKt / Kts ** 2, 0.0)          # d sigma / d hL
        p = self._parts_two(hL, sig, Hp, b, Q, B)
        out = dict(lc=p["lc"].copy(), lc_h=p["dlc_dh"] + p["dlc_ds"] * dsig,
                   Sc=p["Sc"].copy(), Sc_h=p["dSc_dh"] + p["dSc_ds"] * dsig,
                   S=p["S"].copy(), S_h=p["dS"].copy(),
                   hv=np.array(hL, float), hv_h=np.ones(np.shape(hL)))
        Qc = p["Qc"]
        dQc = -(G["dK_f"] * sig + G["K_f"] * dsig)               # d Q_c / d hL
        with np.errstate(divide="ignore", invalid="ignore"):
            hc = (Qc * Qc / (g * b * b)) ** (1 / 3.0)
            u = np.where((hc > 0) & (hL > 0), hL / np.where(hc > 0, hc, 1.0), np.inf)
        k = np.flatnonzero(u < (1.0 - dl) ** (-1 / 3.0))
        if k.size == 0:
            return self._floor_felt_two(out, Qc, dQc, Hp, b, B, Q, floor)
        F, dF, Gu, dG = self._felt_rectangle(u[k], dl)
        cq = (2 / 3.0) * hc[k] / Qc[k] * dQc[k]                  # d h_c / d hL
        out["lc"][k] = hc[k] * F
        out["lc_h"][k] = dF + (F - u[k] * dF) * cq
        hs = hc[k] * Gu
        hs_h = dG + (Gu - u[k] * dG) * cq
        Gs = self._geometry_two(hs, Hp[k], b[k], B[k])
        Kc, dKc = Gs["K_c"], Gs["dK_c"]
        aQ = np.abs(Qc[k])
        out["Sc"][k] = Qc[k] * aQ / Kc ** 2
        out["Sc_h"][k] = 2.0 * aQ * dQc[k] / Kc ** 2 - 2.0 * Qc[k] * aQ * dKc * hs_h / Kc ** 3
        Ks, dKs = Gs["K_c"] + Gs["K_f"], Gs["dK_c"] + Gs["dK_f"]
        out["S"][k] = (Q[k] / Ks) ** 2
        out["S_h"][k] = -2.0 * Q[k] ** 2 * dKs * hs_h / Ks ** 3
        out["hv"][k], out["hv_h"][k] = hs, hs_h
        return self._floor_felt_two(out, Qc, dQc, Hp, b, B, Q, floor)

    def _floor_felt_two(self, out, Qc, dQc, Hp, b, B, Q, floor):
        """:meth:`_felt_two`'s channel level lowered by the node's channel
        floor at the depth ``hv`` and the discharge ``Qc`` (``dQc`` its
        derivative in hL), with the derivative in hL; ``out`` as it is
        without a floor."""
        if floor is None:
            return out
        hv = out["hv"]
        hs = np.where(hv > 0, hv, 1.0)
        l = hv + np.where(hv > 0, Qc * Qc / (2.0 * self.g * (b * hs) ** 2), 0.0)
        D, D_h, D_Q, under = self._floor_channel(hv, Qc, l, Hp, b, B, Q, floor)
        out["lc"] = out["lc"] - D
        out["lc_h"] = out["lc_h"] - (D_h * out["hv_h"] + D_Q * dQc)
        out.update(Dc=D, under_c=under)
        return out

    def _flow_once_two(self, h, sig, tol=1e-9, max_iter=40):
        """Newton's iteration on the depths and sigma together
        (``flow_parts="two"``), in eta = h / h_ref (:meth:`_depth_scale`) and
        s = sigma / sigma_ref, sigma_ref the root of the slope of
        :meth:`_depth_scale` rounded to a power of two, damped, until both
        rows of every node hold to ``tol`` [m]. Returns the depths, sigma and
        whether it converged; the solver's state is not changed."""
        self._check_two()
        zt, zf, b = self.z_t, self.z_f, self.b
        n = self._n
        h_ref = self._depth_scale()
        s_ref = self._sigma_scale()
        scale = sparse.diags(np.concatenate([h_ref, s_ref]))
        eta, s = h / h_ref, sig / s_ref
        G, J = self._energy_rows_two(zt, zf, h, sig, b, True)
        norm = np.max(np.abs(G))
        self.last_flow_iterations = 0
        for _ in range(int(max_iter)):
            if norm < tol:
                return h, sig, True
            step = spsolve((J @ scale).tocsc(), -G)
            if not np.all(np.isfinite(step)):
                break
            damp, better = 1.0, False
            for _ in range(30):
                eta2 = eta + damp * step[:n]
                s2 = s + damp * step[n:]
                if np.all(np.where(self._Qn == 0, eta2 >= 0, eta2 > 0)):
                    G2 = self._energy_rows_two(zt, zf, h_ref * eta2, s_ref * s2, b)[0]
                    if np.all(np.isfinite(G2)) and np.max(np.abs(G2)) < norm:
                        better = True
                        break
                damp *= 0.5
            if not better:
                break
            eta, s = eta2, s2
            h, sig = h_ref * eta, s_ref * s
            G, J = self._energy_rows_two(zt, zf, h, sig, b, True)
            norm = np.max(np.abs(G))
            self.last_flow_iterations += 1
        return h, sig, norm < tol

    def _sigma_scale(self):
        """sigma_ref of every node: the root of the slope S_ref of
        :meth:`_depth_scale`, rounded to a power of two (1 where there is no
        discharge)."""
        zf = self.z_f
        z_d = np.where(self._down < 0, self.z_bl, zf[np.maximum(self._down, 0)])
        S_ref = np.maximum((zf - z_d) / self._Ldown, 1e-9)
        return np.where(self._Qn > 0, 2.0 ** np.round(0.5 * np.log2(S_ref)), 1.0)

    def _sigma_start(self, h):
        """sigma to start a solve from: the last solve's where it is kept and
        fits the network, else the divided-channel split at the depths ``h``."""
        sig = getattr(self, "_sig", None)
        if sig is None or np.shape(sig) != (self._n,):
            return self._sigma_dcm(h, self.z_f - self.z_t, self.b)
        return np.where(self._Qn > 0, sig, 0.0)

    def _depth_scale(self):
        """The reference depth h_ref [m] of every node, in which Newton's
        iteration takes the depth: h = h_ref eta, eta the unknown. h_ref is the
        normal depth of a wide channel, (Q / (K w_ref S_ref^(1/2)))^(3/5), at the
        discharge as last read, K the channel's resistance coefficient, w_ref
        the channel width and S_ref the slope of the floodplain surface over the
        reach below (to base level at the outlet; at least 1e-9, as for the
        initial channel), both as they stand when it is called, at the start of
        a solve, and held through the solve: it adds no term to the Jacobian.
        eta = 1 is then normal flow at that slope, and eta stays of order one
        however small the discharge. Rounded to a power of two, so that h / h_ref
        and h_ref eta are exact. 1 where there is no discharge (the row there
        is the limit h = 0)."""
        Q = self._Qn
        zf = self.z_f
        z_d = np.where(self._down < 0, self.z_bl, zf[np.maximum(self._down, 0)])
        S_ref = np.maximum((zf - z_d) / self._Ldown, 1e-9)
        h_n = (Q / (self._K * self.b * np.sqrt(S_ref))) ** 0.6
        return np.where(Q > 0, 2.0 ** np.round(np.log2(np.where(Q > 0, h_n, 1.0))), 1.0)

    def _flow_only(self, tol=1e-9, max_iter=40):
        """Solve the flow alone on the present bed and widths (:meth:`_flow_once`).
        With the floor's offset anchored at the depth before
        (``_floor_anchor_rule = "last"``) there is no step before: the solve is
        repeated from its own answer, the anchor at that answer, until the
        depths move by less than ``tol`` (at most ``_floor_anchor_passes``
        times; ``last_anchor_passes`` counts them). With ``flow_parts="two"``
        the depths and sigma are solved together (:meth:`_flow_once_two`);
        sigma is left in ``_sig_trial`` (with the floor per part, anchored
        in the same passes)."""
        if self.flow_parts == "two":
            h, sig = self.h.copy(), self._sigma_start(self.h)
            if self._modal_on():               # the modal weight, lagged (no floor: refused)
                h, sig, ok = self._flow_two_lagged(h, sig, tol, max_iter)
                self._sig_trial = sig
                return h, ok
            if self._energy_floor is None or self._floor_anchor_rule != "last":
                h, sig, ok = self._flow_once_two(h, sig, tol, max_iter)
                self._sig_trial = sig
                return h, ok
            saved = self._floor_anchor
            try:
                for k in range(getattr(self, "_floor_anchor_passes", 50)):
                    self._floor_anchor = h
                    h2, sig, ok = self._flow_once_two(h.copy(), sig, tol, max_iter)
                    self._sig_trial = sig
                    self.last_anchor_passes = k + 1
                    moved = np.max(np.abs(h2 - h))
                    h = h2
                    if not ok:
                        return h, False
                    if moved < tol:
                        return h, True
                return h, False
            finally:
                self._floor_anchor = saved
        if self._energy_floor is None or self._floor_anchor_rule != "last":
            return self._flow_once(self.h.copy(), tol, max_iter)
        saved = self._floor_anchor
        h = self.h.copy()
        try:
            for k in range(getattr(self, "_floor_anchor_passes", 50)):
                self._floor_anchor = h
                h2, ok = self._flow_once(h.copy(), tol, max_iter)
                self.last_anchor_passes = k + 1
                moved = np.max(np.abs(h2 - h))
                h = h2
                if not ok:
                    return h, False
                if moved < tol:
                    return h, True
            return h, False
        finally:
            self._floor_anchor = saved

    def _flow_once(self, h, tol=1e-9, max_iter=40):
        """Newton's iteration on the depths from ``h``, in eta = h / h_ref
        (:meth:`_depth_scale`), damped, until every node's energy equation
        holds to ``tol`` [m]. Returns the depths and whether it converged; the
        solver's state is not changed."""
        zt, zf, b = self.z_t, self.z_f, self.b
        h_ref = self._depth_scale()
        eta = h / h_ref
        G, J = self._energy_rows(zt, zf, h, b, True)
        norm = np.max(np.abs(G))
        for _ in range(int(max_iter)):
            if norm < tol:
                return h, True
            step = spsolve((J @ sparse.diags(h_ref)).tocsc(), -G)     # in eta
            if not np.all(np.isfinite(step)):
                break
            damp, better = 1.0, False
            for _ in range(30):
                eta2 = eta + damp * step
                h2 = h_ref * eta2
                if np.all(np.where(self._Qn == 0, eta2 >= 0, eta2 > 0)):
                    G2 = self._energy_rows(zt, zf, h2, b)[0]
                    if np.all(np.isfinite(G2)) and np.max(np.abs(G2)) < norm:
                        better = True
                        break
                damp *= 0.5
            if not better:
                break
            eta, h = eta2, h2
            G, J = self._energy_rows(zt, zf, h, b, True)
            norm = np.max(np.abs(G))
        return h, norm < tol

    def solve_flow(self, tol=1e-9, max_iter=200, stability_floor=0.1, friction_fit=10.0 / 3.0,
                   store=True):
        """Steady flow over the present bed, banks and widths, which are held:
        the solver as a model of the flow alone. Gradually varied flow in one
        dimension on the network, by the standard step from the water level at
        base level (``water_level``) upstream, at the discharges of the network.

        It is well posed below, through and above critical flow: normal flow
        at a Froude number above one is held, and a profile passes through
        critical depth. It places no hydraulic jump as a jump: one appears as
        a ramp over a few cells, and next to a jump or a break of slope the
        depth can be off by half of itself. It has no unsteady flow.

        Parameters
        ----------
        tol : float
            Every node's energy equation holds to this [m].
        max_iter : int
            Newton iterations allowed.
        stability_floor : float or None
            The margin mu of the floor on the step's stability quantity
            (docs/note-stability-limit): where the standard step would amplify
            a departure of the depth from node to node (at and above critical
            flow on cells that resolve the backwater), the specific energy is
            continued so that it damps it. Elsewhere the energy equation is
            exact. None: no floor; the solve then fails near and above
            critical flow on short cells.
        friction_fit : float or None
            kappa of the fitted friction weight: the weight of the upper
            node's friction slope in each reach follows the reach's length
            over the decay length of the section's energy row (``_fit_length
            = "section"``; with two flows the channel's linearized backwater
            length, "exact"), which keeps cells longer than the backwater
            accurate. 10 / 3: Manning's friction in a wide
            channel. None: the mean of the two friction slopes.
        store : bool
            Write the result to the network: the depth ``h`` (the state),
            ``water_surface``, and each quantity returned, as segment fields
            of those names.

        Returns
        -------
        dict of arrays over the solver's nodes (segment by segment, in the
        order of the network's segments)
            ``h`` depth over the thalweg [m]; ``water_surface`` [m];
            ``velocity`` discharge over wetted area [m/s]; ``friction_slope``;
            ``energy_head`` thalweg plus specific energy, with all of the
            velocity head and the velocity-distribution coefficient of the
            divided section [m]; ``froude_channel`` and ``froude_floodplain``
            the Froude numbers of the channel and of the floodplain, each of
            its own flow, u / sqrt(g A / T) with the part's discharge (by
            conveyance), area and surface width (zero where a part is dry);
            ``froude`` the greater of the two; ``overbank`` whether the
            floodplain is wet; ``supercritical`` whether either part's Froude
            number is above one (criticality is judged part by part: the two
            parts taken as one section read as critical just over the banks,
            where each is subcritical); ``floored`` where the floor acts on
            the energy equation (all False without it); with
            ``flow_parts="two"`` where either part's floor acts, and
            ``floored_channel``, ``floored_floodplain`` each part's.

        Raises
        ------
        RuntimeError
            If Newton's iteration does not converge. The state is not changed.

        The two options act in this solve alone: :meth:`evolve` is as it was.
        """
        self._take_state()
        saved = self._energy_floor, self._friction_fit, self._outlet_fit
        self._energy_floor, self._friction_fit = stability_floor, friction_fit
        self._outlet_fit = friction_fit is not None
        try:
            h, ok = self._flow_only(tol=tol, max_iter=max_iter)
            H = np.maximum(self.z_f - self.z_t, 0.0)
            floored_parts = None
            if stability_floor is None:
                floored = np.zeros(self._n, bool)
            elif self.flow_parts == "two":     # each part's own floor
                pf = self._parts_two(h, self._sig_trial, H, self.b, self._Qn, self._Bn,
                                     self._floor_two())
                floored_parts = (pf["under_c"], pf["under_f"])
                floored = pf["under_c"] | pf["under_f"]
            else:
                floored = self._floor_drop(h, self._floor_raw(h, H, self.b)[0], H, self.b,
                                           stability_floor)[1]
        finally:
            self._energy_floor, self._friction_fit, self._outlet_fit = saved
            self._floor_key = None
        if ok:
            self._tell_supercritical_junctions(
                h, self._sig_trial if self.flow_parts == "two" else None)
        if not ok:
            raise RuntimeError(
                "the flow solve did not converge in %d iterations (stability_floor=%r, "
                "friction_fit=%r)" % (max_iter, stability_floor, friction_fit))
        W, y, A_c, R_c, K_c, A_f, R_f, K_f = self._flow(h, H, self.b, self._Qn, self._Bn)
        A = A_c + A_f
        u = (self._hydraulics_scaled(h, H, self.b, self._Qn, self._Bn, None, True)["u"]
             if self.hydraulics_form == "scaled" else self._Qn / A)
        E, S_f = self._floor_raw(h, H, self.b)
        sig = self._sig_trial if self.flow_parts == "two" else None
        Fr_c, Fr_f = self._froude_parts(h, H, self.b, sig)
        names = ["velocity", "friction_slope", "energy_head", "froude",
                 "froude_channel", "froude_floodplain", "supercritical", "floored"]
        extra = {}
        if sig is not None:
            # each part's own energy head and friction slope; the section's are
            # their means weighted by discharge (the energy flux and its loss)
            p = self._parts_two(h, sig, H, self.b, self._Qn, self._Bn)
            Qd = np.where(self._Qn > 0, self._Qn, 1.0)
            phi = np.where(self._Qn > 0, p["Qf"] / Qd, 0.0)
            E = (1.0 - phi) * p["lc"] + phi * p["lf"]
            S_f = (1.0 - phi) * p["Sc"] + phi * p["Sf"]
            extra = dict(floodplain_share=phi, discharge_channel=p["Qc"], discharge_floodplain=p["Qf"],
                         energy_head_channel=self.z_t + p["lc"], energy_head_floodplain=self.z_t + p["lf"],
                         friction_slope_channel=p["Sc"], friction_slope_floodplain=p["Sf"])
            if floored_parts is not None:
                extra.update(floored_channel=floored_parts[0], floored_floodplain=floored_parts[1])
            names += list(extra)
        out = dict(h=h, water_surface=self.z_t + h, velocity=u, friction_slope=S_f,
                   energy_head=self.z_t + E, froude=np.maximum(Fr_c, Fr_f),
                   froude_channel=Fr_c, froude_floodplain=Fr_f,
                   overbank=y > 0, supercritical=(Fr_c > 1.0) | (Fr_f > 1.0), floored=floored,
                   **extra)
        if store:
            self.h = h.copy()
            if sig is not None:
                self._sig = sig.copy()
            self._write_fields()
            for name in names:
                for si, seg in enumerate(self._segs):
                    sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
                    self.network.set_segment_field(seg, name, out[name][sl].copy())
            self._seen = self._state_bytes()
        return out

    def _settle_flow(self):
        """After an edit of the bed between two parts (``_flow_after_edit``)."""
        if not self._flow_after_edit:
            return
        h, ok = self._flow_only()
        if ok:
            self.h = h
            if self.flow_parts == "two":
                self._sig = self._sig_now = self._sig_trial
            self.last_flow_solves += 1

    def _channel_filled(self, j, t, rate=None):
        """The error for a held channel that has filled at node ``j``, ``t``
        seconds into the step (AW, 2026-12-06: a known limit, to be said
        plainly, with what changes it); with ``rate`` [m/s], for one that is
        filling at that rate where the solve has stopped converging."""
        si = int(np.searchsorted(self._starts, j, side="right") - 1)
        H = float(self.z_f[j] - self.z_t[j])
        sec = self._section(self.h, np.maximum(self.z_f - self.z_t, 0.0), self.b)
        where = "node %d (segment %s, its node %d)" % (j, self._segs[si], j - int(self._starts[si]))
        yr = 3.15576e7
        if rate is None:
            what = ("a held channel (width=\"fixed\") has filled with bed material at %s, "
                    "%.3g yr into the step: its banks are lower than 0.1 mm, and its load "
                    "there is %.3g m3/s." % (where, t / yr, float(sec["Qc"][j])))
            state = "The state on the network is that of the moment it filled."
        else:
            what = ("a held channel (width=\"fixed\") is filling with bed material at %s, "
                    "and the solve no longer converges at any length of step, %.3g yr into "
                    "the step: its banks are %.3g m high and fell at %.3g m/yr over the "
                    "last part, at which they are gone in %.3g yr; its load there is "
                    "%.3g m3/s." % (where, t / yr, H, rate * yr, H / rate / yr,
                                    float(sec["Qc"][j])))
            state = "The state on the network is that of the last part that converged."
        return ChannelFilledError(
            what + " This is a known limit of the "
            "held-width channel with one grain size, not a fault of the solve: where the "
            "bed is below its threshold of motion, or more load arrives than the channel "
            "carries, the channel fills, the flow leaves it for the floodplain, and it "
            "carries still less; bed load does not leave with the water, and a held "
            "channel can neither widen nor move. " + state + " What changes it: a "
            "discharge, width or slope at which "
            "the bed moves along the whole river (Shields number above critical); a "
            "smaller supply; or the width on its law (width=\"dynamic\").")

    def _march(self, dt, tol, max_iter):
        """One step of length ``dt`` with each cell's state (a channel, or none)
        held through every solve, in parts whose length is managed here: halved
        after a failed solve, or cut to just short of the time forecast for a
        channel to fill (from the rate at which its banks fell over the part
        before) where that is sooner, doubled
        after a part that went through; the length in use is kept for the next
        step. With the relief floor (``_floor_on``) every cell with no channel or
        with banks below s is put at the floor at the start of each part, and
        none is erased or formed; without it, between parts, channels are erased
        and formed:

        - erased, where the channel carries no more bed material per unit width
          than its floodplain does in the mean (chi below ``_chi_gone``: the point
          at which taking it away changes no transport; AW, 2026-11-29), where
          the bank is lower than 0.1 mm, the channel as wide as 0.99
          of its valley, or as narrow as twice its bank height: thalweg and
          floodplain are put at their mean over the valley, which conserves the
          bed material, and the water surface stays;
        - formed, where a cell with none had more bed material leaving than
          arriving over the last part, its floodplain balance would deepen a
          channel, and it has cut down without a break by as much as the channel
          holds (its area over the valley's width): the smallest channel that
          does not heal (:meth:`_nucleus`), cut out of the floor with the floor
          raised by what is cut, which puts the floor back where the cutting
          began."""
        B = self._Bn
        if self._floor_on():
            # set after construction (private attributes) or not: the floor
            # refuses what it is not written for here too, never quietly
            self._check_floor(self.width, self.channel_blend, self.flow_parts,
                              self._energy_floor)
        if self._closed is None:
            self._closed = (self.z_f - self.z_t) <= 0.0
        if self._cut is None:
            self._cut = np.zeros(self._n)
        left = float(dt)
        part = min(self._part or dt, dt)
        taken = failed = 0                 # parts of this step, and solves that failed
        while left > 1e-12 * dt:
            if self.max_parts is not None and taken >= self.max_parts:
                raise StepStalledError(
                    "the step of %.4g yr has been taken in %d parts (max_parts) and is "
                    "not done: it has come %.4g yr (%.3g of it), the part in use is "
                    "%.3g yr long, and %d solves failed on the way. The state on the "
                    "network is that of the last part. What changes it: shorter steps; "
                    "a larger max_parts (None: no limit); or the cause, which the "
                    "warnings of this step may name (a solve that does not converge, "
                    "supercritical flow, a channel that fills or forms)."
                    % (dt / 3.15576e7, taken, (dt - left) / 3.15576e7, (dt - left) / dt,
                       part / 3.15576e7, failed))
            step = min(part, left)         # the last part of a step may be shorter
            if self._floor_on() and self._lift_to_floor():
                # the relief floor (``_relief_floor``): cells with no channel, or
                # with banks below s, are put at the floor, and none is closed
                self._fill_rate = None
                self._settle_flow()
            if self._net_accepted is not None and self.width != "fixed":
                born = np.flatnonzero(self._closed & (self._F_ok < 0)
                                      & (self._net_accepted > 0))
                self._net_accepted = None                  # asked once per part
                if born.size:
                    S = self._section(self.h, self.z_f - self.z_t, self.b)["S"]
                    zt, zf, h, b = (a.copy() for a in (self.z_t, self.z_f, self.h, self.b))
                    cut, closed = self._cut.copy(), self._closed.copy()
                    for j in born:
                        nucleus = self._nucleus(j, S[j])
                        if nucleus is None:
                            continue
                        # it forms when the cell has cut down by as much as the
                        # channel holds (AW, 2026-11-29: "the area associated with
                        # the amount of material that's eroded"): a floor that
                        # only wavers between cutting and filling forms none
                        if cut[j] < nucleus[0] * nucleus[1] / B[j]:
                            continue
                        cut[j] = 0.0
                        H, b[j], _ = nucleus
                        surface = zt[j] + h[j]
                        zf[j] += H * b[j] / B[j]
                        zt[j] = zf[j] - H
                        # the water surface stays where it was: the solve that
                        # follows starts from an energy line that still falls
                        # downstream (the depth of the scan, normal flow at the
                        # cell's friction slope, can stand below its neighbors')
                        h[j] = surface - zt[j]
                        closed[j] = False
                        self.last_births += 1
                        self.last_events += 1
                    self.z_t, self.z_f, self.h, self.b = zt, zf, h, b
                    self._cut, self._closed = cut, closed
                    self._fill_rate = None
                    if self.last_births:
                        self._settle_flow()
            H0 = self.z_f - self.z_t
            zf_before = self.z_f
            self._closed_fixed = self._closed.copy()
            zt, zf, h, b, ok, norm = self._newton(step, tol, max_iter)
            if ok and self._cut_at_bank_top and step > dt * 2.0 ** -20:
                # a part may not carry the water of a node with a channel across
                # its bank top: where it does, it is taken again, ending at the
                # crossing forecast by the part itself (the depth over the banks
                # taken as linear in time over it), a little past it
                t_c = self._bank_top_crossing(H0, zt, zf, h, step)
                if t_c < 0.95 * step:
                    self.last_bank_cuts += 1
                    part = max(1.05 * t_c, dt * 2.0 ** -20)
                    if self.flow_parts == "two":
                        self._sig_now = self._sig
                    continue
            bed_worst = 0.0
            if ok and self._bed_cap is not None:
                # a part may not change a node's bed by more than the cap: where
                # it does, it is taken again at the length that its own change,
                # linear in time, says meets the cap (0.9 of it), but not below
                # the least part, which is accepted as it is
                least = dt * self._bed_cap_least
                bed_worst = float(np.max(self._bed_change_measure(zt)))
                if bed_worst > self._bed_cap and step > least * (1.0 + 1e-9):
                    self.last_bed_cuts += 1
                    part = max(0.9 * step * self._bed_cap / bed_worst, least)
                    if self.flow_parts == "two":
                        self._sig_now = self._sig
                    continue
            taken += int(ok)
            failed += int(not ok)
            if not ok:
                if step > dt * 2.0 ** -24:
                    # to just short of the time forecast for a channel to fill,
                    # where that is sooner than half the part; else half the part
                    short = 0.5 * step
                    if self._fill_rate is not None and not self._floor_on():
                        # (with the relief floor a channel cannot fill)
                        fills = ~self._closed & (self._fill_rate > 0)
                        if fills.any():
                            short = min(short, 0.98 * float(np.min(
                                H0[fills] / self._fill_rate[fills])))
                    part = max(short, dt * 2.0 ** -25)
                    if self.flow_parts == "two":   # the next solve starts from the state kept
                        self._sig_now = self._sig
                    continue
                if self.width == "fixed" and self._fill_rate is not None:
                    # a held channel on its way to filling (the forecast kept
                    # from the last part that converged: gone before the step
                    # ends) is the known limit, and is said so; any other
                    # failure keeps its own message below
                    going = ~self._closed & (self._fill_rate > 0)
                    going &= H0 < self._fill_rate * left
                    if going.any():
                        j = int(np.flatnonzero(going)[np.argmin(
                            (H0 / np.where(going, self._fill_rate, 1.0))[going])])
                        raise self._channel_filled(j, float(dt - left),
                                                   rate=float(self._fill_rate[j]))
                fast = (self._supercritical(None, self._sig) if self.flow_parts == "two"
                        else self._supercritical())
                if fast.any():
                    raise RuntimeError(
                        "the evolving-channel solver does not converge at any length "
                        "of step down to %.3g s, and the flow is supercritical in %d "
                        "cells (first: %d). The energy equation is solved from "
                        "downstream, for subcritical flow."
                        % (step, int(fast.sum()), int(np.flatnonzero(fast)[0])))
                if not np.isfinite(norm):
                    # no shorter part can help: the state at the start is refused
                    raise RuntimeError(
                        "the evolving-channel solver cannot leave its present state: "
                        "at every length of step down to %.3g s the first trial state "
                        "has no value (a width that the width equation cannot "
                        "give)." % step)
                warnings.warn("Newton did not converge to tol=%g m (residual %g m); "
                              "result may be under-converged." % (tol, norm),
                              RuntimeWarning)
            self._agg_rate = np.maximum((zt - self.z_t) / step, 0.0)   # for the trial reset
            self.z_t, self.z_f, self.h, self.b = zt, zf, h, b
            if self.flow_parts == "two":
                self._sig = self._sig_now = self._sig_newton.copy()
            taken += int(not ok)           # a part accepted under-converged is a part
            self.last_substeps += 1
            self.last_substep_lengths.append(step)
            if ok:
                H1 = zf - zt
                # how far each cell with no channel has cut down without a break
                lowered = zf_before - zf
                self._cut = np.where(self._closed & (lowered > 0), self._cut + lowered, 0.0)
                self._fill_rate = np.where(self._closed, 0.0, (H0 - H1) / step)
                self._F_ok = self._F_accepted.copy()
                self._net_accepted = self._last_net_ok.copy()
                erase = ~self._closed & ((H1 < 1e-4) | (b >= 0.99 * B)
                                         | (b <= 2.0 * H1 * (1.0 + 1e-3)))
                if self.width == "fixed":  # a held channel is neither erased nor formed
                    filled = ~self._closed & (H1 < 1e-4)
                    if filled.any():
                        raise self._channel_filled(int(np.flatnonzero(filled)[0]),
                                                   float(dt - left + step))
                    erase[:] = False
                if self.channel_blend:
                    erase = erase | (~self._closed & (self._section(
                        h, H1, b, only_width=True)["chi"] < self._chi_gone))
                if self._floor_on():       # the relief floor: no cell loses its channel
                    erase[:] = False
                if erase.any():
                    mean = (b * zt + (B - b) * zf) / B
                    surface = zt + h
                    self.z_t = np.where(erase, mean, zt)
                    self.z_f = np.where(erase, mean, zf)
                    self.h = np.where(erase, np.maximum(surface - mean, 1e-6), h)
                    self.b = np.where(erase, np.minimum(b, 0.99 * B), b)
                    self._closed = self._closed | erase
                    self.last_erased += int(erase.sum())
                    self.last_events += int(erase.sum())
                    self._settle_flow()
            self._finish_step()
            left -= step
            if step == part:               # a part cut by the end of the step does not
                part = min(2.0 * part, dt) # shorten the next step's
                if bed_worst > 0.0:        # nor grow past the cap's forecast
                    part = min(part, max(0.9 * step * self._bed_cap / bed_worst,
                                         dt * self._bed_cap_least))
        self._part = part
        self._tell_supercritical_junctions(self.h, self._sig if self.flow_parts == "two" else None)

    def _bed_change_measure(self, zt):
        """The bed change of a converged part at every node
        with discharge, from the solver's state at the part's start to the
        thalweg ``zt`` at its end, in the measure ``_bed_cap_form``:
        "absolute", |dz_t| [m]; "depth", |dz_t| / h at the part's start. Zero at
        a node with no discharge."""
        dz = np.abs(zt - self.z_t)
        wet = self._Qn > 0
        if self._bed_cap_form == "absolute":
            m = dz
        elif self._bed_cap_form == "depth":
            m = dz / np.where(wet, np.maximum(self.h, 1e-12), 1.0)
        else:
            raise ValueError('_bed_cap_form must be "absolute" or "depth"')
        return np.where(wet, m, 0.0)

    def _bank_top_crossing(self, H0, zt, zf, h, step):
        """The time into a part of length ``step`` at which the first node with a
        channel (held through the part, ``_closed_fixed``) and discharge carries
        its water across its bank top: the depth over the banks y = h - H, taken
        as linear in time between the part's start (``self.h``, ``H0``) and its
        end (``zt``, ``zf``, ``h``), passing up through +``_bank_top_band`` or
        down through -``_bank_top_band``. Infinity where none does."""
        e = self._bank_top_band
        y0 = self.h - H0
        y1 = h - (zf - zt)
        on = (self._Qn > 0) & ~self._closed_fixed
        up = on & (y0 < e) & (y1 >= e)
        down = on & (y0 > -e) & (y1 <= -e)
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = np.where(up, (e - y0) / (y1 - y0), np.where(down, (y0 + e) / (y0 - y1), np.inf))
        return float(np.min(frac)) * step if frac.size else np.inf

    def _tell_supercritical_junctions(self, h, sig=None):
        """A :class:`SupercriticalJunctionWarning`, once for each junction of
        this solver, where a tributary's last node and the trunk's first node
        are both supercritical at the depths ``h`` (channel or floodplain, each
        of its own flow: :meth:`_supercritical`). It changes nothing in the
        solve."""
        t = self._trib_end
        if t.size == 0:
            return
        fast = self._supercritical(h, sig)
        told = self.__dict__.setdefault("_junctions_told", set())
        for j in t[fast[t] & fast[self._down[t]]]:
            m = int(self._down[j])
            if (int(j), m) in told:
                continue
            told.add((int(j), m))
            sj = int(np.searchsorted(self._starts, j, side="right") - 1)
            sm = int(np.searchsorted(self._starts, m, side="right") - 1)
            warnings.warn(
                "segment %s arrives supercritical at segment %s, which is supercritical "
                "at its first node (nodes %d and %d). The trunk's first node is set by "
                "the reach below it; the arriving flow does not set it, as it would in "
                "such a junction. A known limit: the depth of that one node may be off "
                "(30 %% in the case measured, docs/analysis-section-below/NOTES.md), and "
                "the trunk recovers within a few tens of meters. Nothing else is changed."
                % (self._segs[sj], self._segs[sm], int(j), m),
                SupercriticalJunctionWarning, stacklevel=2)

    def _width(self, h, H, b, b_old, dt):
        """The width at the end of the step: held (``width="fixed"``), by the
        relaxation (:meth:`_width_relaxation`), or the root of the width
        equation (:meth:`_width_root`)."""
        if self.width == "fixed":
            return b_old
        if self._width_relaxed:
            out = self._width_relaxation(h, H, b_old, dt)
        else:
            out = self._width_root(h, H, b, b_old, dt)
        if self._floor_on():
            # the relief floor's width (``_relief_floor``), rounded over a band
            r = self._floor_width()
            out = _band_max(out, r, self._relief_floor_band * r)
        if self._closed_fixed is not None:
            # a cell with no channel has no banks to retreat or to build: its
            # width is a label, kept, and the bank laws are not asked
            out = np.where(self._closed_fixed, b_old, out)
        return out

    def _width_relaxation(self, h, H, b_old, dt):
        """:meth:`_width_relaxation_reference`, the same answer to the last bit,
        in fewer calls of the rate of the width (docs/analysis-width-speed). At
        the sizes of the networks run here a call of :meth:`_section` costs
        mostly its overhead (case D there, 101 cells: 30 us for one row of
        widths, 47 us for eight), so where the widths to be tried are known
        before the rate is, they are tried in one call, as rows of an array:

        - the march: the widths it visits, in chunks of 1, 2, 4, ... rows (up
          to ``_width_batch_cells`` cell-points a call);
        - the two ends of the bracket before the Illinois steps.

        Each decision (which end moves, when the march stops) is the
        reference's, taken from the same values, so the result is bitwise the
        reference's. The bisections, Illinois steps and parts of the relaxation
        each need the value before them, and are taken one call at a time, as
        in the reference. (Trees of the midpoints of several bisections in one
        call were tried and were slower: their bookkeeping cost more than the
        calls saved.)"""
        B = self._Bn
        floor = self._least_width(H)
        cap = (1.0 - 1e-9) * B
        x0 = np.clip(b_old, floor, cap)
        rows = max(1, int(self._width_batch_cells) // max(np.size(x0), 1))

        def G(x):
            return self._section(h, H, x, only_width=True)["dbdt"]

        g0 = G(x0)
        up = g0 > 0
        moving = g0 != 0
        s0 = np.sign(g0)
        # march from x0 in the direction of motion until the rate changes sign
        lo, hi = x0.copy(), x0.copy()
        found = np.zeros(x0.shape, bool)
        at_bound = ~moving
        x = x0.copy()
        k, chunk = 0, 1
        while k < 80:
            todo = moving & ~found & ~at_bound
            if not todo.any():
                break
            m = min(chunk, rows, 80 - k)
            xs = np.empty((m,) + x.shape)
            for i in range(m):
                x = np.where(up, np.minimum(x * 1.25, cap), np.maximum(x / 1.25, floor))
                xs[i] = x
            gs = G(xs)
            for i in range(m):
                todo = moving & ~found & ~at_bound
                if not todo.any():
                    break
                crossed = todo & (np.sign(gs[i]) != s0)
                hi = np.where(crossed, xs[i], hi)
                found |= crossed
                still = todo & ~crossed
                lo = np.where(still, xs[i], lo)
                at_bound |= still & ((xs[i] >= cap) | (xs[i] <= floor))
                k += 1
            # (x is now the last width of the chunk, where the next one starts;
            # a chunk left early ends the march)
            chunk *= 2
        for _ in range(20):                                # bisect the bracket
            mid = 0.5 * (lo + hi)
            same = np.sign(G(mid)) == s0
            lo = np.where(found & same, mid, lo)
            hi = np.where(found & ~same, mid, hi)
        bound = lo.copy()                  # where there is no balance: the bound reached
        g_lo, g_hi = G(np.stack([lo, hi]))
        for _ in range(6):                                 # the Illinois form
            with np.errstate(divide="ignore", invalid="ignore"):
                x = lo - g_lo * (hi - lo) / (g_hi - g_lo)
            x = np.where(np.isfinite(x) & (x >= np.minimum(lo, hi))
                         & (x <= np.maximum(lo, hi)), x, 0.5 * (lo + hi))
            gx = G(x)
            same = np.sign(gx) == s0
            g_hi = np.where(same, 0.5 * g_hi, gx)
            g_lo = np.where(same, gx, 0.5 * g_lo)
            lo, hi = np.where(same, x, lo), np.where(same, hi, x)
        for _ in range(60):
            if np.all(~found | (np.abs(hi - lo) <= 4e-16 * np.abs(lo) + 1e-300)):
                break
            mid = 0.5 * (lo + hi)
            same = np.sign(G(mid)) == s0
            lo = np.where(found & same, mid, lo)
            hi = np.where(found & ~same, mid, hi)
        root = 0.5 * (lo + hi)
        self._last_bracket = np.where(found, np.abs(hi - lo) / np.maximum(root, 1e-300), 0.0)
        b_eq = np.where(found, root, bound)
        m = max(int(self._width_relax_parts), 1)
        x, g = x0, g0
        for k in range(m):
            gap = b_eq - x
            with np.errstate(divide="ignore", invalid="ignore"):
                arg = np.where(gap != 0, (dt / m) * g / np.where(gap != 0, gap, 1.0), 0.0)
            on = moving & (gap != 0) & (arg > 0)
            x = np.where(on, b_eq - gap * np.exp(-np.where(on, arg, 0.0)), x)
            if k < m - 1:
                g = G(x)
        return x

    def _width_relaxation_reference(self, h, H, b_old, dt):
        """The width after ``dt`` as a relaxation towards the balance of widening
        and narrowing (AW, 2026-11-29; docs/note-width-relaxation):

            b = b_eq + (b_old - b_eq) exp(-dt / tau),   tau = (b_eq - b_old) / G(b_old),

        ``G`` the rate of change of the width (widening less narrowing) at this
        trial state's depths and bank heights, and ``b_eq`` the nearest width at
        which it vanishes in the direction in which the channel is moving; where
        there is none, the least width or the valley's. One value for any step:
        the law's own rate at the start, its own balance at the end."""
        B = self._Bn
        floor = self._least_width(H)
        cap = (1.0 - 1e-9) * B
        x0 = np.clip(b_old, floor, cap)

        def G(x):
            return self._section(h, H, x, only_width=True)["dbdt"]

        g0 = G(x0)
        up = g0 > 0
        moving = g0 != 0
        # march from x0 in the direction of motion until the rate changes sign
        lo, hi = x0.copy(), x0.copy()                      # lo: rate as g0; hi: beyond
        found = np.zeros(x0.shape, bool)
        at_bound = ~moving
        x = x0.copy()
        for _ in range(80):
            todo = moving & ~found & ~at_bound
            if not todo.any():
                break
            x = np.where(up, np.minimum(x * 1.25, cap), np.maximum(x / 1.25, floor))
            gx = G(x)
            crossed = todo & (np.sign(gx) != np.sign(g0))
            hi = np.where(crossed, x, hi)
            found |= crossed
            still = todo & ~crossed
            lo = np.where(still, x, lo)
            at_bound |= still & ((x >= cap) | (x <= floor))
        for _ in range(20):                                # bisect the bracket
            mid = 0.5 * (lo + hi)
            same = np.sign(G(mid)) == np.sign(g0)
            lo = np.where(found & same, mid, lo)
            hi = np.where(found & ~same, mid, hi)
        # then the root inside the bracket to rounding: the width is differenced
        # through this root for the Jacobian, and a root known to one part in 1e7
        # (or in 1e13, with banks that respond at once) gave derivatives too
        # noisy for Newton's iteration
        bound = lo.copy()                  # where there is no balance: the bound reached
        g_lo, g_hi = G(lo), G(hi)
        for _ in range(6):                                 # the Illinois form
            with np.errstate(divide="ignore", invalid="ignore"):
                x = lo - g_lo * (hi - lo) / (g_hi - g_lo)
            x = np.where(np.isfinite(x) & (x >= np.minimum(lo, hi))
                         & (x <= np.maximum(lo, hi)), x, 0.5 * (lo + hi))
            gx = G(x)
            same = np.sign(gx) == np.sign(g0)
            # the end that is kept a second time has its value halved
            g_hi = np.where(same, 0.5 * g_hi, gx)
            g_lo = np.where(same, gx, 0.5 * g_lo)
            lo, hi = np.where(same, x, lo), np.where(same, hi, x)
        # the balance is where the rate changes sign, which with a sharp bank
        # threshold is a corner of the rate (not where it is smallest, and not
        # found by the secant): bisect whatever bracket is still open
        for _ in range(60):
            if np.all(~found | (np.abs(hi - lo) <= 4e-16 * np.abs(lo) + 1e-300)):
                break
            mid = 0.5 * (lo + hi)
            same = np.sign(G(mid)) == np.sign(g0)
            lo = np.where(found & same, mid, lo)
            hi = np.where(found & ~same, mid, hi)
        root = 0.5 * (lo + hi)
        self._last_bracket = np.where(found, np.abs(hi - lo) / np.maximum(root, 1e-300), 0.0)
        # (the refinement above moves lo and hi of every cell, so the bound of a
        # cell with no balance is the one kept before it: taking lo here gave such
        # cells a target next to their present width, 2026-11-29 to 11-30)
        b_eq = np.where(found, root, bound)
        # The approach to the balance, in parts of the step: over each, the
        # exponential with the law's own rate at the width that part begins with.
        # One part is the single exponential of the note; more follow a rate that
        # changes along the way (narrowing reinforces itself), towards the law's
        # own solution at this depth and bank height, T(b) = integral of db / G.
        m = max(int(self._width_relax_parts), 1)
        x, g = x0, g0
        for k in range(m):
            gap = b_eq - x
            with np.errstate(divide="ignore", invalid="ignore"):
                arg = np.where(gap != 0, (dt / m) * g / np.where(gap != 0, gap, 1.0), 0.0)
            # the rate must still point at the balance (it does between the start
            # and the balance; at the balance itself nothing moves). exp(-arg) is
            # taken for those cells alone: elsewhere arg can be large and negative
            # (a cell at its balance to rounding, whose rate is rounding of the
            # other sign), where exp(-arg) overflows and is not used.
            on = moving & (gap != 0) & (arg > 0)
            x = np.where(on, b_eq - gap * np.exp(-np.where(on, arg, 0.0)), x)
            if k < m - 1:
                g = G(x)
        return x

    def _width_root(self, h, H, b, b_old, dt):
        """The width that satisfies the width equation of every cell at depths ``h``
        and bank heights ``H``: the root in ``b`` of ``(b - b_old) - dt db/dt``,
        nearest the guess ``b``. The equation of a cell involves that cell alone,
        so this is one scalar root per cell: bracketed, then Newton's method inside
        the bracket with bisection as its fallback. ``nan`` where there is no root
        inside the valley.

        The channel is never narrower than its least width (:meth:`_least_width`):
        where the width equation asks for less, the width is that bound."""
        B = self._Bn
        floor = self._least_width(H)
        w = 1.0 / (1.0 + dt * self.intermittency * 1.2 * self.k_w * self._tau_c / b_old)

        def g(x):
            return w * ((x - b_old)
                        - dt * self._section(h, H, x, only_width=True)["dbdt"])

        b = np.clip(b, floor, (1.0 - 1e-12) * B)
        gb = g(b)
        lo, hi = b.copy(), b.copy()
        glo, ghi = gb.copy(), gb.copy()
        for _ in range(60):                                # widen the bracket
            up, down = ghi < 0, (glo > 0) & (lo > floor)
            if not (up.any() or down.any()):
                break
            hi = np.where(up, np.minimum(2.0 * hi, (1.0 - 1e-12) * B), hi)
            lo = np.where(down, np.maximum(0.5 * lo, floor), lo)
            ghi, glo = np.where(up, g(hi), ghi), np.where(down, g(lo), glo)
        at_floor = glo > 0                                 # narrower than 2:1 asked for
        b, gb = np.where(at_floor, floor, b), np.where(at_floor, 0.0, gb)
        bad = (ghi < 0) & ~at_floor
        for _ in range(100):
            done = (np.abs(gb) < 1e-12) | (hi - lo < 1e-14 * b) | bad | at_floor
            if done.all():
                break
            db = 1e-7 * b
            slope = (g(b + db) - gb) / db
            with np.errstate(divide="ignore", invalid="ignore"):
                trial = b - gb / slope
            inside = np.isfinite(trial) & (trial > lo) & (trial < hi)
            trial = np.where(inside, trial, 0.5 * (lo + hi))
            b = np.where(done, b, trial)
            gb = np.where(done, gb, g(b))
            below = gb < 0
            lo, hi = np.where(below & ~done, b, lo), np.where(~below & ~done, b, hi)
        return np.where(bad, np.nan, b)

    def _reduced(self, zt, zf, h, b, old, dt, jacobian, width_known=False):
        """The system at a trial state: the width of every cell is first put on its
        own equation (:meth:`_width`, from the guess ``b``), then the residuals and
        the Jacobian are those of :meth:`_system`. Solving the width equation
        exactly at every trial state keeps a fast-responding width on its
        constraint, which a Newton step in all four unknowns leaves by an amount
        that grows with the square of the step. ``width_known``: ``b`` is already
        the width of this state (:meth:`_newton`, at a trial it has accepted)."""
        if not width_known:
            b = self._width(h, zf - zt, b, old[2], dt)
        if not np.all(np.isfinite(b)):
            return None, b, None
        res, s, J = self._system(zt, zf, h, b, *old, dt, jacobian)
        return res, b, J

    def _newton(self, dt, tol, max_iter):
        """Newton's iteration of the coupled system, damped, in the unknowns
        (z_t, z_f, eta), eta = h / h_ref (:meth:`_depth_scale`): the Jacobian's
        depth columns are those of :meth:`_system` times h_ref."""
        n = self._n
        zt, zf, h = self.z_t.copy(), self.z_f.copy(), self.h.copy()
        if self._floor_anchor_rule == "last":
            self._floor_anchor = h.copy()           # the depth of the part before
        h_ref = self._depth_scale()
        eta = h / h_ref
        two = self.flow_parts == "two"
        if two:
            # sigma a fourth unknown, in s = sigma / sigma_ref (``_flow_once_two``)
            self._check_two()
            if (self._friction_fit is not None and not self._modal_on()) \
                    or self._face_rule != "law" or self.junction != "energy":
                raise ValueError('flow_parts="two" in evolve is written for no fitted '
                                 'friction weight (or the modal depth weight, depth_weight="modal"), '
                                 'the face rule "law" and junction="energy"')
            if self.exchange_cost is not None:
                raise ValueError('the exchange cost (exchange_cost) is written for the flow '
                                 'alone (solve_flow), not for the coupled system of evolve '
                                 '(docs/analysis-exchange-cost/NOTES.md)')
            sig = self._sigma_start(h)
            if self._modal_on():
                # the modal weights of the part, from the state it starts from, held
                # through its Newton's iteration (lagged: no terms in the Jacobian)
                self._Psi_held = self._modal_weights(h, sig, zf - zt, self.b)[2]
            s_ref = self._sigma_scale()
            sv = sig / s_ref
            self._sig_now = sig
            self._sig_newton = sig
            columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref, s_ref]))
        else:
            columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref]))
        old = (self.z_t, self.z_f, self.b)
        res, b, J = self._reduced(zt, zf, h, self.b.copy(), old, dt, True)
        self.last_iterations = 0
        if res is None:
            return zt, zf, h, self.b.copy(), False, np.inf
        norm = np.max(np.abs(res))
        self._F_accepted = self._last_F.copy()
        self._last_net_ok = self._last_net.copy()
        for k in range(int(max_iter)):
            if norm < tol:
                break
            step = spsolve((J @ columns).tocsc(), -res)      # in (z_t, z_f, eta)
            if not np.all(np.isfinite(step)):
                break
            damp, improved = 1.0, False
            for _ in range(30):
                zt2, zf2, eta2 = (zt + damp * step[:n], zf + damp * step[n:2 * n],
                                  eta + damp * step[2 * n:3 * n])
                h2 = h_ref * eta2
                if two:
                    sv2 = sv + damp * step[3 * n:]
                    self._sig_now = s_ref * sv2
                if np.all(np.where(self._Qn == 0, eta2 >= 0, eta2 > 0)) and (
                        self._closed_fixed is None or np.all(
                        (zf2 - zt2)[~self._closed_fixed] > 0)):   # no bank upside down
                    res2, b2, _ = self._reduced(zt2, zf2, h2, b, old, dt, False)
                    if res2 is not None and np.all(np.isfinite(res2)) \
                            and np.max(np.abs(res2)) < norm:
                        improved = True
                        break
                damp *= 0.5
            if not improved:
                if two:
                    self._sig_now = s_ref * sv
                break
            zt, zf, eta, h = zt2, zf2, eta2, h2
            if two:
                sv = sv2
                self._sig_now = self._sig_newton = s_ref * sv
            # the width of the accepted trial is that of this state: the
            # relaxation (and a held width) depends on the state alone, not on
            # the guess, so it is not solved again (the root of the width
            # equation, which starts from the guess, is)
            res, b, J = self._reduced(zt, zf, h, b2, old, dt, True,
                                      width_known=self._width_relaxed or self.width == "fixed")
            if res is None:        # far from the solution a cell can have two widths
                return zt, zf, h, b2, False, np.inf
            norm = np.max(np.abs(res))
            self._F_accepted = self._last_F.copy()
            self._last_net_ok = self._last_net.copy()
            self.last_iterations = k + 1
        return zt, zf, h, b, norm < tol, norm

    def _finish_step(self):
        """After a step. (The lower bound of the bank height is held inside the
        solve; the merging below is a guard that a converged step does not reach.)"""
        B = self._Bn
        over = self.z_t > self.z_f
        if over.any():
            mean = (self.b * self.z_t + (B - self.b) * self.z_f) / B
            self.z_t = np.where(over, mean, self.z_t)
            self.z_f = np.where(over, mean, self.z_f)

    # ------------------------------------------------------------------ #
    # Output
    # ------------------------------------------------------------------ #

    def stored_volume(self):
        """Bed material stored in the valley above elevation zero [m^3]."""
        return float(np.sum((1.0 - self.lambda_p) * self._Lcell
                            * (self.b * self.z_t + (self._Bn - self.b) * self.z_f)))

    def boundary_fluxes(self):
        """Bed material entering at the heads, and leaving through the outlet
        (channel plus floodplain) [m^3/s], for the current state. What the
        sources bring inside the valley is :meth:`source_volume_rate`."""
        H = self.z_f - self.z_t
        s = self._section(self.h, H, self.b)
        o = self._out
        if self._face_rule == "law" and self._base_level_section(H, self.b) is not None:
            s = self._faces(self.h, H, self.b, s, None)[0]     # the face below the outlet
        return float(self._supply.sum()), float(s["Qc"][o] + s["Qf"][o])

    def _write_fields(self):
        H = self.z_f - self.z_t
        s = self._section(self.h, H, self.b)
        out = {"z": self.z_f, "thalweg": self.z_t, "b": self.b, "bank_height": H,
               "h": self.h, "water_surface": self.z_t + self.h,
               "overbank": s["y"] > 0, "Q_s_channel": s["Qc"]}
        for si, seg in enumerate(self._segs):
            sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
            for name, values in out.items():
                self.network.set_segment_field(seg, name, values[sl].copy())
