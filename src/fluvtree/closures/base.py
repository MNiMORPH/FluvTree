"""
The transport-closure interface: the template solver's plug socket.

An alluvial long-profile model is the shared :class:`DiffusionSolver` plus
a small, swappable *closure* -- the sediment-transport law and the channel
hydraulic geometry. Gravel-bed (GRLP) and sand-bed (SRLP) rivers differ *only* in
this closure; the solver (network assembly, implicit time stepping, Exner mass
balance) is identical. This module is that seam: the abstract ``TransportClosure``
contract only. The concrete gravel and sand closures live *outside* the diffusion solver,
in the thin ``gravel`` and ``sand`` modules that depend on this interface -- adding
a transport law is a new module, never a core edit.

Every closure shares one flux form:

    Q_s = k_Qs * I * Q * S**p        (signed by the slope)

and supplies three things: the lumped coefficient ``k_Qs``, the slope exponent
``p`` (gravel 7/6, sand 5/6), and the width/depth relations. The exponent also
threads into the *implicit* solver, whose sediment-flux conductance goes as
``S**(p - 1)`` (gravel ``S**(1/6)``, sand ``S**(-1/6)``); the solver reads ``p``
and this ``conductance_exponent`` off the closure rather than hard-coding them.
"""

import numpy as np


class TransportClosure(object):
    """
    Base class for an alluvial-river transport + hydraulic-geometry closure.

    Subclasses set the slope exponent ``p`` and provide ``k_Qs`` and the
    ``channel_width`` / ``channel_depth`` relations. The solver consumes ``k_Qs``,
    ``p`` (and ``conductance_exponent`` = ``p - 1``), and ``lambda_p``.
    """

    #: sediment-flux slope exponent (``Q_s`` proportional to ``S**p``)
    p = None

    #: sediment porosity, used by the solver's Exner balance ``(1 - lambda_p)``
    lambda_p = 0.35

    @property
    def k_Qs(self):
        """Lumped sediment-transport coefficient (model-specific)."""
        raise NotImplementedError

    #: Slope exponent of the implicit sediment-flux conductance (``= p - 1``).
    #: Declared as an explicit literal by each closure (gravel 1/6, sand -1/6) so
    #: the solver matches the source model *bit-for-bit* -- ``p - 1`` computed in
    #: float differs from the literal in the last bits. The base value is the
    #: computed fallback for custom closures.
    @property
    def conductance_exponent(self):
        """Slope exponent of the implicit sediment-flux conductance (``p - 1``)."""
        return self.p - 1.0

    def sediment_discharge(self, Q, S, intermittency=1.0):
        """
        During-flood sediment discharge ``Q_s = k_Qs * I * Q * S**p``, signed by
        the slope (positive downhill). Shared functional form; ``k_Qs`` and ``p``
        carry the model.
        """
        S = np.asarray(S, dtype=float)
        if self.hydraulic_radius:        # the fixed-width law at the self-formed width
            return self.sediment_discharge_fixed_width(
                Q, S, self.channel_width(Q, np.abs(S)), intermittency)
        return (np.sign(S) * self.k_Qs * intermittency
                * np.asarray(Q, dtype=float) * np.abs(S) ** self.p)

    def channel_width(self, Q, S):
        """Channel width ``b`` (model-specific)."""
        raise NotImplementedError

    def channel_depth(self, S):
        """Channel flow depth ``h`` (model-specific)."""
        raise NotImplementedError

    # ---- fixed width: the channel width is given, not self-formed ----
    #
    # The width-selection code (``fluvtree.width``) chooses the channel width from
    # the valley width, ``channel_width`` above (this closure's proposal), and any
    # imposed width, then asks the closure for its rate at that width. All of the
    # physics -- flow resistance, the transport law, thresholds -- stays here.

    #: ``False`` for a closure with no self-forming theory (``channel_width`` is
    #: then never asked for, and the channel fills its valley or an imposed width).
    self_formed = True

    def sediment_discharge_fixed_width(self, Q, S, b, intermittency=1.0):
        """Sediment discharge at discharge ``Q``, slope ``S`` and a given channel
        width ``b``, signed by the slope. At ``b = channel_width(Q, S)`` it must
        equal ``sediment_discharge(Q, S)``."""
        raise NotImplementedError(
            "%s has no fixed-width transport law" % type(self).__name__)

    def flow_depth_fixed_width(self, Q, S, b):
        """Normal depth of flow ``Q`` in a channel of width ``b`` at slope ``S``."""
        raise NotImplementedError(
            "%s has no fixed-width flow depth" % type(self).__name__)

    # ---- varied flow: the depth is given by the water-surface profile ----
    #
    # With backwater the depth is no longer the normal depth, and the slope that
    # drives the flow and the sediment is the friction slope. These two relations
    # turn a depth into a friction slope; the rate and the proposed width above are
    # then asked for at that friction slope, unchanged.

    def friction_slope_fixed_width(self, Q, h, b):
        """Friction slope of flow ``Q`` at depth ``h`` in a channel of width ``b``:
        the inverse of ``flow_depth_fixed_width``."""
        raise NotImplementedError(
            "%s has no fixed-width flow resistance" % type(self).__name__)

    def friction_slope_self_formed(self, h):
        """Friction slope at which the self-formed channel has depth ``h``. The banks
        of a self-formed channel sit at their threshold stress, ``rho g h S``, so
        the product ``h S`` is fixed: this is the inverse of ``channel_depth``."""
        return self.channel_depth(1.0) / np.asarray(h, dtype=float)

    # ---- hydraulic radius in place of flow depth (optional per closure) ----
    #
    # The closures above use the wide-channel approximation: the hydraulic radius
    # R_h = A / P of the flow is taken equal to its depth h. A closure built with
    # ``hydraulic_radius=True`` drops it for a rectangular channel of width b and
    # depth h, R_h = b h / (b + 2 h), in the two places where the flow feels its
    # boundary: the flow resistance and the bed shear stress.
    #
    # The closure supplies only its physics, through two hooks: the coefficient K
    # of its resistance law u = K S**0.5 R_h**(2/3), and its transport rate per
    # unit width at a given R_h and slope. The algebra of the rectangular section
    # is the same for every closure and lives here.
    #
    # Self-formed channel. The banks hold the hydraulic radius at
    # R* = channel_depth(S) (which is a hydraulic radius, see Wickert's note on the
    # hydraulic-radius correction, GRLP issue #20). Continuity then gives the bed
    # width b = (b_w + sqrt(b_w**2 - 8 R* b_w)) / 2, with b_w the wide-channel width,
    # and the sediment discharge is that of the wide-channel law times
    # f = b / b_w = R* / h. No such channel exists for b_w < 8 R* (it would be
    # narrower than twice its depth). Below that floor the width is held at the
    # floor's own, 4 R*: the bed stress then falls below the bank threshold and the
    # transport declines continuously. (This last rule is provisional: properly the
    # width there is inherited from the channel's history.)

    #: use the hydraulic radius of a rectangular channel in place of its depth
    hydraulic_radius = False

    def _resistance_coefficient(self):
        """``K`` of the resistance law ``u = K S**0.5 R_h**(2/3)``."""
        raise NotImplementedError

    def critical_bank_stress(self):
        """Shear stress [Pa] at which the bank material begins to move. The banks of
        the self-formed channel sit at it: ``rho g channel_depth(S) S / (1 + epsilon)``.
        A solver that carries the channel width as a state widens the channel where
        the bank stress exceeds it."""
        raise NotImplementedError(
            "%s has no critical bank stress" % type(self).__name__)

    def _unit_sediment_discharge(self, R_h, S):
        """Sediment discharge per unit bed width at hydraulic radius ``R_h`` and
        slope ``S`` (``S >= 0``)."""
        raise NotImplementedError

    def hydraulic_radius_fixed_width(self, Q, S, b):
        """Hydraulic radius of flow ``Q`` in a rectangular channel of width ``b``
        at slope ``S`` (the depth itself under the wide-channel approximation)."""
        h = self.flow_depth_fixed_width(Q, S, b)
        if not self.hydraulic_radius:
            return h
        b = np.asarray(b, dtype=float)
        return b * h / (b + 2.0 * h)

    def _rh_flow_depth(self, Q, S, b):
        """Depth ``h`` solving ``Q = K S**0.5 R_h(h)**(2/3) b h``: Newton iteration
        from the wide-channel depth (which lies below the root)."""
        Q, S, b = np.broadcast_arrays(np.asarray(Q, float), np.abs(S),
                                      np.asarray(b, float))
        c = self._resistance_coefficient() * S ** 0.5
        h = (Q / (c * b)) ** (3 / 5.0)
        for _ in range(60):
            R = b * h / (b + 2.0 * h)
            f = c * b * h * R ** (2 / 3.0) - Q
            dR = (b / (b + 2.0 * h)) ** 2
            df = c * b * (R ** (2 / 3.0) + h * (2 / 3.0) * R ** (-1 / 3.0) * dR)
            h_new = np.clip(h - f / df, 0.25 * h, 4.0 * h)
            done = np.max(np.abs(h_new - h) / h_new) < 1e-14
            h = h_new
            if done:
                break
        return h

    def _rh_friction_slope(self, Q, h, b):
        Q, h, b = (np.asarray(v, dtype=float) for v in (Q, h, b))
        R = b * h / (b + 2.0 * h)
        return (Q / (self._resistance_coefficient() * b * h * R ** (2 / 3.0))) ** 2

    def _rh_sediment_discharge_fixed_width(self, Q, S, b, intermittency=1.0):
        S = np.asarray(S, dtype=float)
        h = self._rh_flow_depth(Q, S, b)
        b = np.asarray(b, dtype=float)
        R = b * h / (b + 2.0 * h)
        return (np.sign(S) * intermittency * b
                * self._unit_sediment_discharge(R, np.abs(S)))

    def _rh_channel_width(self, b_wide, S):
        """Bed width of the self-formed channel from its wide-channel width."""
        R_star = self.channel_depth(np.abs(S))
        b_wide = np.asarray(b_wide, dtype=float)
        disc = b_wide * b_wide - 8.0 * R_star * b_wide
        return np.where(disc >= 0, 0.5 * (b_wide + np.sqrt(np.maximum(disc, 0.0))),
                        4.0 * R_star)

    def minimum_self_formed_discharge(self, S):
        """Discharge below which no self-formed rectangular channel exists at slope
        ``S``: ``Q_min = 8 u R***2``, where the channel is twice as wide as deep."""
        R_star = self.channel_depth(np.abs(S))
        u = self._resistance_coefficient() * np.abs(S) ** 0.5 * R_star ** (2 / 3.0)
        return 8.0 * u * R_star ** 2
