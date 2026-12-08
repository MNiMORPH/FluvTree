"""
Gravel-bed transport closure (GRLP) for the long-profile solvers.

A thin, external concrete closure: it subclasses ``fluvtree.closures.TransportClosure``
and supplies the gravel-bed transport law and hydraulic geometry. It depends on
the closure interface, never the reverse -- adding a transport law is a new
module like this one, not a core edit.

Naming: "gravel" is conventional shorthand, **not** a grain-size switch. The
discriminators are (1) **noncohesive**, grain-threshold banks (which set the
channel width) and (2) the **absence of form drag** (which sets the slope exponent
``p = 7/6``). Grain size ``D`` only resolves the diagnostic width and depth, not
the profile evolution. The common name is kept because the field uses it and it is
the usual gravel-bed river combination; this docstring defines what it means.

Provenance: GRLP v2.1.0 (grlp@366fb3e) -- Wong & Parker MPM, threshold width.
Other transport laws (a tapered Wong and Parker; Parker, 1990; Wilcock and Crowe,
2003) are options of the closure; the default is GRLP's.
"""

import numpy as np

from fluvtree.closures.base import TransportClosure


class GravelClosure(TransportClosure):
    """
    Gravel-bed closure (GRLP): **noncohesive** (grain-threshold) banks, **no form
    drag**. Wong & Parker MPM bedload under the threshold-width assumption -- the
    channel widens until the bed sits at ``(1+epsilon)`` times the grain-motion
    threshold.

    ``Q_s proportional to Q * S**(7/6)``. Grain size ``D`` is needed only to
    resolve width and depth, not to evolve the profile.

    **Transport law** (``transport_law``), the dimensionless bed-load discharge
    ``q* = q_s / ((R g)**0.5 D**1.5)`` as a function of the Shields stress
    ``tau*``. The banks keep the threshold ``tau_star_c`` under every law, so the
    self-formed channel always sits at ``(1 + epsilon) tau_star_c``.

    ``"wong_parker"`` (default)
        Wong and Parker (2006), ``q* = phi (tau* - tau*_c)**1.5``, and nothing at
        or below the threshold. The law of GRLP.
    ``"wong_parker_tapered"``
        Wong and Parker above a join, and below it a power law in the stress with
        the same value and slope at the join. In terms of
        ``W* = q* / tau***1.5``, the tail is ``W* = W*_j (tau* / tau*_j)**m`` with
        ``m = taper_exponent``, and equal slopes put the join at
        ``tau*_j = tau*_c (m + 1.5) / m``. The default ``m = 7.5`` is the exponent
        that Wilcock and Crowe (2003) fitted below their reference stress, and puts
        the join at ``1.2 tau*_c``: with ``epsilon = 0.2`` the law is then
        unchanged at and above the stress of the self-formed channel.
        ``m = 14.2`` is the exponent of Parker (1990).
    ``"parker_1990"``
        Parker (1990, eq. 5 and 9) for one grain size: ``W* = 0.00218 G(phi)``,
        ``phi = tau* / tau*_r``; ``G = phi**14.2`` below 1,
        ``exp(14.2 (phi - 1) - 9.28 (phi - 1)**2)`` to 1.59, and
        ``5474 (1 - 0.853 / phi)**4.5`` above. ``tau_star_r`` defaults to his
        0.0386.
    ``"wilcock_crowe"``
        Wilcock and Crowe (2003, eq. 7) for one grain size:
        ``W* = 0.002 phi**7.5`` below ``phi = 1.35`` and
        ``14 (1 - 0.894 / phi**0.5)**4.5`` above. ``tau_star_r`` defaults to
        0.036, their reference stress for a bed surface with no sand
        (``0.021 + 0.015 exp(-20 F_s)``, eq. 6).

    The last three move bed material at every stress above zero. Under the last
    two the load of the self-formed channel is not GRLP's; ``k_Qs`` follows the
    law in use.
    """

    TRANSPORT_LAWS = ("wong_parker", "wong_parker_tapered", "parker_1990",
                      "wilcock_crowe")

    p = 7 / 6.0
    conductance_exponent = 1 / 6.0    # GRLP's literal (== p - 1, declared exactly)

    def __init__(self, D=None, lambda_p=0.35, rho_s=2650.0, rho=1000.0,
                 g=9.805, epsilon=0.2, tau_star_c=0.0495, phi=3.97,
                 hydraulic_radius=False, transport_law="wong_parker",
                 taper_exponent=7.5, tau_star_r=None):
        if transport_law not in self.TRANSPORT_LAWS:
            raise ValueError("transport_law must be one of %s"
                             % ", ".join(self.TRANSPORT_LAWS))
        if not taper_exponent > 0:
            raise ValueError("taper_exponent must be positive")
        self.transport_law = transport_law
        self.taper_exponent = float(taper_exponent)
        self.tau_star_r = tau_star_r
        self.D = D
        self.hydraulic_radius = bool(hydraulic_radius)
        self.lambda_p = lambda_p
        self.rho_s = rho_s
        self.rho = rho
        self.g = g
        self.epsilon = epsilon
        self.tau_star_c = tau_star_c
        self.phi = phi

    @property
    def R(self):
        """Submerged specific gravity ``(rho_s - rho) / rho``."""
        return (self.rho_s - self.rho) / self.rho

    @property
    def k_Qs(self):
        # GRLP Segment.bedload_lumped_constants: k_Qs = k_b * k_qs
        k_qs = (self.phi * self.R ** 0.5 * self.g ** 0.5
                * self.epsilon ** 1.5 * self.tau_star_c ** 1.5)
        if self.transport_law != "wong_parker":     # the law at the channel's stress
            k_qs = (self.R * self.g) ** 0.5 * float(self.dimensionless_transport(
                (1 + self.epsilon) * self.tau_star_c))
        k_b = (0.17 * self.g ** (-0.5) * self.R ** (-5 / 3.0)
               * (1 + self.epsilon) ** (-5 / 3.0) * self.tau_star_c ** (-5 / 3.0))
        return k_b * k_qs

    def _require_D(self):
        if self.D is None:
            raise ValueError("grain size D is required to resolve width/depth")

    def channel_width(self, Q, S):
        self._require_D()
        coeff = 0.17 / (self.g ** 0.5 * self.R ** (5 / 3.0)
                        * (1 + self.epsilon) ** (5 / 3.0)
                        * self.tau_star_c ** (5 / 3.0))
        b_wide = coeff * Q * S ** (7 / 6.0) / self.D ** 1.5
        return self._rh_channel_width(b_wide, S) if self.hydraulic_radius else b_wide

    def channel_depth(self, S):
        self._require_D()
        return self.R * (1 + self.epsilon) * self.tau_star_c * self.D / S

    # ---- fixed width: the channel width is given, not self-formed ----
    #
    # Wickert and Schildgen (2019), Sect. 2.2. The same flow resistance as the
    # threshold-width channel (their Eq. 12, u = 5.9 g**0.5 h**(2/3) S**0.5 / D**(1/6),
    # with 1/5.9 = 0.17) gives the depth of flow Q in a channel of width b, and so
    # the Shields stress on the bed,
    #
    #   tau*_b = 0.17**(3/5) Q**(3/5) S**(7/10) / (R g**(3/10) D**(9/10) b**(3/5)).
    #
    # Wong and Parker's Meyer-Peter and Mueller law then gives
    # Q_s = b phi (R g)**0.5 D**1.5 (tau*_b - tau*_c)**1.5, and no transport at or
    # below the threshold. The coefficient is 0.17**(3/5), not the 0.345 printed in
    # the paper (the same number rounded): at b equal to the threshold width the
    # stress is then exactly (1 + epsilon) tau*_c and the flux equals the
    # threshold-width flux, so a channel that meets its valley walls does so with no
    # step in Q_s.

    def flow_depth_fixed_width(self, Q, S, b):
        """Normal depth of flow ``Q`` in a channel of width ``b`` at slope ``S``."""
        self._require_D()
        if self.hydraulic_radius:
            return self._rh_flow_depth(Q, S, b)
        return (0.17 * np.asarray(Q, dtype=float) * self.D ** (1 / 6.0)
                / (np.asarray(b, dtype=float) * self.g ** 0.5
                   * np.abs(S) ** 0.5)) ** (3 / 5.0)

    def shields_stress_fixed_width(self, Q, S, b):
        """Shields stress ``tau*_b`` on the bed of a channel of width ``b``."""
        return (self.hydraulic_radius_fixed_width(Q, S, b) * np.abs(S)
                / (self.R * self.D))

    # the two hooks of the hydraulic-radius form (see closures.base)

    def _resistance_coefficient(self):
        self._require_D()
        return self.g ** 0.5 / (0.17 * self.D ** (1 / 6.0))

    def critical_bank_stress(self):
        # noncohesive banks of the bed's own gravel: the threshold of grain motion
        self._require_D()
        return self.tau_star_c * (self.rho_s - self.rho) * self.g * self.D

    def dimensionless_transport(self, tau_star):
        """``q*`` at the Shields stress ``tau_star`` under ``transport_law``."""
        t = np.asarray(tau_star, dtype=float)
        tc = self.tau_star_c
        law = self.transport_law
        if law == "wong_parker":
            return self.phi * np.maximum(t - tc, 0.0) ** 1.5
        if law == "wong_parker_tapered":
            m = self.taper_exponent
            tj = tc * (m + 1.5) / m                          # the join
            return np.where(
                t >= tj, self.phi * np.maximum(t - tc, 0.0) ** 1.5,
                self.phi * (tj - tc) ** 1.5 * (np.maximum(t, 0.0) / tj) ** (m + 1.5))
        t = np.maximum(t, 0.0)
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            if law == "parker_1990":
                p = t / (0.0386 if self.tau_star_r is None else self.tau_star_r)
                W = 0.00218 * np.where(
                    p > 1.59, 5474.0 * np.maximum(1.0 - 0.853 / p, 0.0) ** 4.5,
                    np.where(p >= 1.0,
                             np.exp(14.2 * (p - 1.0) - 9.28 * (p - 1.0) ** 2),
                             p ** 14.2))
            else:                                            # wilcock_crowe
                p = t / (0.036 if self.tau_star_r is None else self.tau_star_r)
                W = np.where(p < 1.35, 0.002 * p ** 7.5,
                             14.0 * np.maximum(1.0 - 0.894 / np.sqrt(p), 0.0) ** 4.5)
        return np.where(t > 0, W * t ** 1.5, 0.0)

    def _unit_sediment_discharge(self, R_h, S):
        if self.transport_law != "wong_parker":
            return ((self.R * self.g) ** 0.5 * self.D ** 1.5
                    * self.dimensionless_transport(R_h * S / (self.R * self.D)))
        excess = np.maximum(R_h * S / (self.R * self.D) - self.tau_star_c, 0.0)
        return self.phi * (self.R * self.g) ** 0.5 * self.D ** 1.5 * excess ** 1.5

    def sediment_discharge_fixed_width(self, Q, S, b, intermittency=1.0):
        if self.hydraulic_radius:
            return self._rh_sediment_discharge_fixed_width(Q, S, b, intermittency)
        S = np.asarray(S, dtype=float)
        if self.transport_law != "wong_parker":
            return (np.sign(S) * intermittency * np.asarray(b, dtype=float)
                    * (self.R * self.g) ** 0.5 * self.D ** 1.5
                    * self.dimensionless_transport(
                        self.shields_stress_fixed_width(Q, S, b)))
        excess = np.maximum(
            self.shields_stress_fixed_width(Q, S, b) - self.tau_star_c, 0.0)
        return (np.sign(S) * intermittency * np.asarray(b, dtype=float) * self.phi
                * (self.R * self.g) ** 0.5 * self.D ** 1.5 * excess ** 1.5)

    def friction_slope_fixed_width(self, Q, h, b):
        if self.hydraulic_radius:
            return self._rh_friction_slope(Q, h, b)
        return (0.17 * np.asarray(Q, dtype=float) * self.D ** (1 / 6.0)
                / (np.asarray(b, dtype=float) * self.g ** 0.5
                   * np.asarray(h, dtype=float) ** (5 / 3.0))) ** 2
