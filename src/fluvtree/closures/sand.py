"""
Sand-bed transport closure (SRLP) for the long-profile solvers.

A thin, external concrete closure: it subclasses ``fluvtree.closures.TransportClosure``
and supplies the sand-bed transport law and hydraulic geometry. It depends on
the closure interface, never the reverse -- adding a transport law is a new
module like this one, not a core edit.

Naming: "sand" is conventional shorthand, **not** a grain-size switch. The
discriminators are (1) **cohesive** (mud) banks -- the width is set by the critical
stress to erode them (``tau_crit_bank``), not by a grain-motion threshold -- and
(2) the effect of **form drag** (bedforms partitioning the total boundary stress),
which lowers the transport slope exponent to ``p = 5/6``. Grain size ``D`` only
resolves the diagnostic width and depth. The common name is kept because the field
uses it and it is the usual sand-bed river combination; this docstring defines what
it means.

Provenance: SRLP (MNiMORPH/SRLP) -- sand-bed transport, Manning friction.
"""

import numpy as np

from fluvtree.closures.base import TransportClosure


class SandClosure(TransportClosure):
    """
    Sand-bed closure (SRLP): **cohesive** (mud) banks plus the effect of **form
    drag** on transport. The width is set by the critical stress to erode cohesive
    mud banks (``tau_crit_bank``); form drag lowers the transport slope exponent to
    5/6.

    ``Q_s proportional to Q * S**(5/6)``. Requires grain size ``D``, Manning's
    roughness ``n``, and the critical bank stress ``tau_crit_bank`` (mud banks).
    """

    p = 5 / 6.0
    conductance_exponent = -1 / 6.0   # SRLP's literal (== p - 1, declared exactly)

    def __init__(self, D, n, tau_crit_bank, lambda_p=0.35, rho_s=2650.0,
                 rho=1000.0, g=9.805, epsilon=0.2, hydraulic_radius=False):
        self.D = D
        self.hydraulic_radius = bool(hydraulic_radius)
        self.n = n
        self.tau_crit_bank = tau_crit_bank
        self.lambda_p = lambda_p
        self.rho_s = rho_s
        self.rho = rho
        self.g = g
        self.epsilon = epsilon

    @property
    def R(self):
        """Submerged specific gravity ``(rho_s - rho) / rho``."""
        return (self.rho_s - self.rho) / self.rho

    @property
    def k_Qs(self):
        # SRLP Segment.sediment_lumped_constants
        return ((0.05 / self.n) * 1.0 / (self.g ** 0.5 * self.R ** 2)
                * ((1 + self.epsilon) * self.tau_crit_bank
                   / (self.rho * self.g)) ** (7 / 6.0) * (1.0 / self.D))

    def channel_width(self, Q, S):
        # SRLP compute_channel_width (paper draft Eq. 11)
        b_wide = (self.n * (self.rho * self.g) ** (5 / 3.0)
                  * ((1 + self.epsilon) * self.tau_crit_bank) ** (-5 / 3.0)
                  * Q * S ** (7 / 6.0))
        return self._rh_channel_width(b_wide, S) if self.hydraulic_radius else b_wide

    def channel_depth(self, S):
        # SRLP compute_flow_depth (paper draft Eq. 7)
        return (1 + self.epsilon) * self.tau_crit_bank / (self.rho * self.g * S)

    # ---- fixed width: the channel width is given, not self-formed ----
    #
    # The same Engelund-Hansen law and Manning friction as the self-formed channel,
    # on a width ``b`` that is given rather than set by the bank stress. Manning gives
    # h = (n Q / (b S**0.5))**(3/5); Engelund-Hansen,
    # q_s = 0.05 / C_f * sqrt(R g D) D tau***(5/2) with C_f = g n**2 / h**(1/3),
    # then gives Q_s = k_w Q**(17/10) b**(-7/10) S**(33/20). At b equal to the
    # self-formed width the depth equals the self-formed depth, so the two fluxes
    # match and a channel that meets its valley walls does so with no step in Q_s.
    # (Derived on the branch feature/valley-wall-width, 382c687.)

    @property
    def k_Qs_fixed_width(self):
        """Lumped coefficient ``k_w`` of ``Q_s = k_w Q**1.7 b**-0.7 S**1.65``."""
        return 0.05 * self.n ** (-3 / 10.0) / (self.g ** 0.5 * self.R ** 2 * self.D)

    def flow_depth_fixed_width(self, Q, S, b):
        """Manning normal depth of flow ``Q`` in a channel of width ``b`` at slope
        ``S``."""
        if self.hydraulic_radius:
            return self._rh_flow_depth(Q, S, b)
        return (self.n * np.asarray(Q, dtype=float)
                / (np.asarray(b, dtype=float) * np.abs(S) ** 0.5)) ** (3 / 5.0)

    # the two hooks of the hydraulic-radius form (see closures.base)

    def _resistance_coefficient(self):
        return 1.0 / self.n                                  # Manning

    def critical_bank_stress(self):
        return self.tau_crit_bank

    def _unit_sediment_discharge(self, R_h, S):
        # Engelund-Hansen, q_s = 0.05 / C_f * sqrt(R g D) D tau***(5/2), with
        # C_f = g n**2 / R_h**(1/3) and tau* = R_h S / (R D)
        C_f = self.g * self.n ** 2 / R_h ** (1 / 3.0)
        tau_star = R_h * S / (self.R * self.D)
        return (0.05 / C_f * (self.R * self.g * self.D) ** 0.5 * self.D
                * tau_star ** 2.5)

    def sediment_discharge_fixed_width(self, Q, S, b, intermittency=1.0):
        if self.hydraulic_radius:
            return self._rh_sediment_discharge_fixed_width(Q, S, b, intermittency)
        S = np.asarray(S, dtype=float)
        return (np.sign(S) * self.k_Qs_fixed_width * intermittency
                * np.asarray(Q, dtype=float) ** (17 / 10.0)
                * np.asarray(b, dtype=float) ** (-7 / 10.0)
                * np.abs(S) ** (33 / 20.0))

    def friction_slope_fixed_width(self, Q, h, b):
        if self.hydraulic_radius:
            return self._rh_friction_slope(Q, h, b)
        # Manning: S_f = (n Q / (b h**(5/3)))**2
        return (self.n * np.asarray(Q, dtype=float)
                / (np.asarray(b, dtype=float)
                   * np.asarray(h, dtype=float) ** (5 / 3.0))) ** 2
