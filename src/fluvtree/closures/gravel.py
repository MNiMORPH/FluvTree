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
    """

    p = 7 / 6.0
    conductance_exponent = 1 / 6.0    # GRLP's literal (== p - 1, declared exactly)

    def __init__(self, D=None, lambda_p=0.35, rho_s=2650.0, rho=1000.0,
                 g=9.805, epsilon=0.2, tau_star_c=0.0495, phi=3.97,
                 hydraulic_radius=False):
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

    def _unit_sediment_discharge(self, R_h, S):
        excess = np.maximum(R_h * S / (self.R * self.D) - self.tau_star_c, 0.0)
        return self.phi * (self.R * self.g) ** 0.5 * self.D ** 1.5 * excess ** 1.5

    def sediment_discharge_fixed_width(self, Q, S, b, intermittency=1.0):
        if self.hydraulic_radius:
            return self._rh_sediment_discharge_fixed_width(Q, S, b, intermittency)
        S = np.asarray(S, dtype=float)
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
