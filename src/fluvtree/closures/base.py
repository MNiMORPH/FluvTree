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

from fluvtree.width import select_channel_width

#: Gauss-Legendre nodes and weights on (0, 1), for the Rouse integrals
_GAUSS = (0.5 * (np.polynomial.legendre.leggauss(48)[0] + 1.0),
          0.5 * np.polynomial.legendre.leggauss(48)[1])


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

    def self_formed_at_depth(self, Q, h):
        """Friction slope and width of the self-formed channel that carries ``Q``
        at depth ``h``: ``(S, b)``.

        On the depth, ``S = friction_slope_self_formed(h)`` and ``b =
        channel_width(Q, S)``. On the hydraulic radius, the banks hold ``R_h S`` at
        the threshold, ``R_h`` depends on the width, and the slope and the width
        are found together (:meth:`_rh_self_formed_at_depth`)."""
        if self.hydraulic_radius:
            return self._rh_self_formed_at_depth(Q, h)
        S = self.friction_slope_self_formed(h)
        return S, self.channel_width(Q, S)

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

    # Where the load is in the water column. The transport law gives the sediment
    # discharge of a section and not its height above the bed; the Rouse profile
    # gives that, and so the part of a channel's load that stands above its banks.

    #: kinematic viscosity of water [m^2/s]
    nu = 1.0e-6
    #: von Karman's constant
    kappa = 0.41
    #: height of the base of the Rouse profile, as a fraction of the flow depth
    rouse_reference_height = 0.05

    def settling_velocity(self):
        """Settling velocity [m/s] of the grain size ``D`` (Ferguson and Church,
        2004, with their constants for natural grains, 18 and 1.0)."""
        RgD = self.R * self.g * self.D
        return RgD * self.D / (18.0 * self.nu + np.sqrt(0.75 * RgD * self.D ** 2))

    def rouse_number(self, R_h, S):
        """``w_s / (kappa u_*)`` with ``u_* = (g R_h S)**0.5``."""
        with np.errstate(divide="ignore"):
            return self.settling_velocity() / (
                self.kappa * np.sqrt(self.g * R_h * np.maximum(S, 0.0)))

    def load_above(self, eta, R_h, S):
        """Of the load of a flow at hydraulic radius ``R_h`` and slope ``S``, the
        part carried above the height ``eta`` (a fraction of the flow depth), and
        the mean concentration of that upper layer as a multiple of the mean
        concentration of the whole flow.

        The load is distributed over the depth by the Rouse profile from
        ``rouse_reference_height`` upwards, and the velocity is taken as uniform
        over the depth. Both are zero at and above the water surface."""
        a = self.rouse_reference_height
        eta = np.atleast_1d(np.asarray(eta, dtype=float))
        P = np.broadcast_to(self.rouse_number(R_h, S), eta.shape)
        lo = np.clip(eta, a, 1.0)
        x, w = _GAUSS

        def integral(e0):
            # from e0 to the surface, in the logarithm of the height
            l0 = np.log(e0)[:, None]
            e = np.exp(l0 * (1.0 - x[None, :]))
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                c = ((1.0 - e) / e * (a / (1.0 - a))) ** P[:, None]
            return np.sum(w[None, :] * np.nan_to_num(c) * e, axis=1) * (-l0[:, 0])

        total = integral(np.full(eta.shape, a))
        above = integral(lo)
        # all of the load where the height is at or below the profile's base,
        # whatever the Rouse number; above it, none where the load lies at the
        # base (the Rouse number without bound, as where the flow has no
        # depth: the profile's integral is zero there)
        with np.errstate(divide="ignore", invalid="ignore"):
            part = np.where(lo <= a, 1.0,
                            np.where(total > 0, above / np.where(total > 0, total, 1.0), 0.0))
            layer = 1.0 - np.clip(eta, 0.0, 1.0)           # its share of the water
            ratio = np.where(layer > 0, part / np.where(layer > 0, layer, 1.0), 0.0)
        return part + 0.0, ratio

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

    # Self-formed channel at a given depth (backwater). With c1 = channel_depth(1),
    # the banks hold R = c1 / S; with R = b h / (b + 2 h) and Q = K S**0.5 R**(2/3)
    # b h, and eps = 1 - R / h,
    #
    #   eps (1 - eps)**(-7/6) = beta,   beta = 2 K c1**0.5 h**(13/6) / Q,
    #
    # then R = h (1 - eps), S = c1 / R, b = 2 R / eps. The left side rises from 0
    # to 2**(1/6) as eps goes to 1/2 (b = 4 R, the discharge floor), so the root
    # above the floor is unique. This is the channel of the branch above the floor,
    # whose depth falls as the slope rises. Below the floor (where the width is
    # held at 4 R* under normal flow) the depth rises with the slope instead, so
    # the depth of a self-formed channel has a maximum at the floor,
    # h_max = (2**(-5/6) Q / (K c1**0.5))**(6/13), and no self-formed channel is
    # deeper. A section deeper than that (deep standing water) keeps the width of
    # the floor's channel, b_floor = 2 h_max, and its friction slope is that of the
    # flow at that width and depth. (PROPOSAL for AW, provisional as the floor rule
    # itself: docs/analysis-backwater-hydraulic-radius/NOTES.md.)

    def _rh_self_formed_at_depth(self, Q, h):
        Q, h = np.broadcast_arrays(np.asarray(Q, float), np.asarray(h, float))
        K = self._resistance_coefficient()
        c1 = self.channel_depth(1.0)
        beta = 2.0 * K * c1 ** 0.5 * h ** (13 / 6.0) / Q
        floor = beta >= 2.0 ** (1 / 6.0)
        t_max = np.log(0.5)
        log_beta = np.log(np.where(floor, 1.0, beta))
        t = np.minimum(log_beta, t_max)    # from above the root: Newton descends
        for _ in range(60):
            e = np.exp(t)
            F = t - (7 / 6.0) * np.log1p(-e) - log_beta
            t_new = np.minimum(t - F / (1.0 + (7 / 6.0) * e / (1.0 - e)), t_max)
            done = np.all(np.abs(t_new - t) <= 1e-15)
            t = t_new
            if done:
                break
        eps = np.exp(t)
        R = h * (1.0 - eps)
        S, b = c1 / R, 2.0 * R / eps
        if np.any(floor):
            b_floor = 2.0 * (2.0 ** (-5 / 6.0) * Q / (K * c1 ** 0.5)) ** (6 / 13.0)
            b = np.where(floor, b_floor, b)
            S = np.where(floor, self._rh_friction_slope(Q, h, b_floor), S)
        return S, b

    def minimum_self_formed_discharge(self, S):
        """Discharge below which no self-formed rectangular channel exists at slope
        ``S``: ``Q_min = 8 u R***2``, where the channel is twice as wide as deep."""
        R_star = self.channel_depth(np.abs(S))
        u = self._resistance_coefficient() * np.abs(S) ** 0.5 * R_star ** (2 / 3.0)
        return 8.0 * u * R_star ** 2

    # ---- the self-formed channel capped by its valley walls ----
    #
    # One rule for every solver (AW: the valley width is "the widest the channel can
    # be"): the channel width is the self-formed width, limited to the valley width
    # (``fluvtree.width.select_channel_width``, which also takes an imposed width), and
    # the flux is that of the regime the width puts the channel in: the self-formed law
    # (``sediment_discharge``) where the channel forms its own width, the fixed-width law
    # on ``b`` where it is wall-bound or its width is imposed.

    def width_and_flux_in_valley(self, Q, S, B_valley, intermittency=1.0, imposed=None,
                                 valley_confined=True):
        """Channel width ``b``, wall-bound flag and sediment discharge (signed by the
        slope) of the channel in a valley of width ``B_valley``.

        ``b = min(channel_width(Q, |S|), B_valley)`` (the valley width itself for a
        closure with no self-forming theory, ``self_formed = False``), or ``imposed``
        where that is given (``nan`` elsewhere). The flux is ``sediment_discharge``
        where the channel keeps its self-formed width and
        ``sediment_discharge_fixed_width`` at ``b`` elsewhere; the two are equal at the
        self-formed width, so the flux is continuous where the channel meets the walls.
        ``valley_confined=False`` lets the self-formed width exceed the valley.
        """
        S = np.asarray(S, dtype=float)
        proposed = self.channel_width(Q, np.abs(S)) if self.self_formed else None
        b, wall_bound = select_channel_width(B_valley, proposed, imposed, valley_confined)
        # at zero slope the self-formed width is zero and the fixed-width flux is
        # 0 * inf; it is not used there (the self-formed flux, zero, is)
        with np.errstate(divide="ignore", invalid="ignore"):
            fixed = self.sediment_discharge_fixed_width(Q, S, b, intermittency)
        if proposed is None:
            return b, wall_bound, fixed
        own = ~wall_bound
        if imposed is not None:
            own = own & ~np.isfinite(np.asarray(imposed, dtype=float) + 0.0 * b)
        return b, wall_bound, np.where(own, self.sediment_discharge(Q, S, intermittency),
                                       fixed)

    def sediment_discharge_capped(self, Q, S, B_valley, intermittency=1.0):
        """Sediment discharge of a self-formed channel capped by the valley walls:
        :meth:`width_and_flux_in_valley`'s flux."""
        return self.width_and_flux_in_valley(Q, S, B_valley, intermittency)[2]

    def effective_channel_width(self, Q, S, B_valley):
        """Channel width capped by the valley walls, ``min(channel_width, B_valley)``:
        :meth:`width_and_flux_in_valley`'s width."""
        return self.width_and_flux_in_valley(Q, S, B_valley)[0]
