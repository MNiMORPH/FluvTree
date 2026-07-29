"""
Transport closures: the model-specific physics of an alluvial river.

An alluvial long-profile model is a shared numerical engine plus a small,
swappable *closure* -- the sediment-transport law and the channel hydraulic
geometry. GRLP (gravel-bed) and SRLP (sand-bed) differ *only* in this closure;
the engine (network assembly, implicit/explicit time stepping, Exner mass
balance) is identical. This module is that closure seam.

Both closures share one flux form:

    Q_s = k_Qs * I * Q * S**p        (signed by the slope)

and differ in three things: the lumped coefficient ``k_Qs``, the slope exponent
``p`` (gravel 7/6, sand 5/6), and the width/depth relations. The exponent also
threads into the *implicit* engine, whose sediment-flux conductance goes as
``S**(p - 1)`` (gravel ``S**(1/6)``, sand ``S**(-1/6)``); the engine reads
``p`` from the closure rather than hard-coding it.

Provenance of the constants:
  - gravel: GRLP v2.1.0 (grlp@366fb3e) -- Wong & Parker MPM, threshold width.
  - sand: SRLP (MNiMORPH/SRLP) -- sand-bed transport, Manning friction.
"""

import numpy as np


class TransportClosure(object):
    """
    Base class for an alluvial-river transport + hydraulic-geometry closure.

    Subclasses set the slope exponent ``p`` and provide ``k_Qs`` and the
    ``channel_width`` / ``channel_depth`` relations. The engine consumes ``k_Qs``,
    ``p`` (and ``conductance_exponent`` = ``p - 1``), and ``lambda_p``.
    """

    #: sediment-flux slope exponent (``Q_s`` proportional to ``S**p``)
    p = None

    #: sediment porosity, used by the engine's Exner balance ``(1 - lambda_p)``
    lambda_p = 0.35

    @property
    def k_Qs(self):
        """Lumped sediment-transport coefficient (model-specific)."""
        raise NotImplementedError

    #: Slope exponent of the implicit sediment-flux conductance (``= p - 1``).
    #: Declared as an explicit literal by each closure (gravel 1/6, sand -1/6) so
    #: the engine matches the source model *bit-for-bit* -- ``p - 1`` computed in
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
        return (np.sign(S) * self.k_Qs * intermittency
                * np.asarray(Q, dtype=float) * np.abs(S) ** self.p)

    def channel_width(self, Q, S):
        """Channel width ``b`` (model-specific)."""
        raise NotImplementedError

    def channel_depth(self, S):
        """Channel flow depth ``h`` (model-specific)."""
        raise NotImplementedError


class GravelClosure(TransportClosure):
    """
    Threshold-width gravel-bed closure (GRLP): Wong & Parker MPM bedload.

    ``Q_s proportional to Q * S**(7/6)``. Grain size ``D`` is needed only to
    resolve width and depth, not to evolve the profile.
    """

    p = 7 / 6.0
    conductance_exponent = 1 / 6.0    # GRLP's literal (== p - 1, declared exactly)

    def __init__(self, D=None, lambda_p=0.35, rho_s=2650.0, rho=1000.0,
                 g=9.805, epsilon=0.2, tau_star_c=0.0495, phi=3.97):
        self.D = D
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
        return coeff * Q * S ** (7 / 6.0) / self.D ** 1.5

    def channel_depth(self, S):
        self._require_D()
        return self.R * (1 + self.epsilon) * self.tau_star_c * self.D / S


class SandClosure(TransportClosure):
    """
    Sand-bed closure (SRLP): sand-bed transport with Manning friction.

    ``Q_s proportional to Q * S**(5/6)``. Requires grain size ``D``, Manning's
    roughness ``n``, and the critical bank stress ``tau_crit_bank`` (mud banks).
    """

    p = 5 / 6.0
    conductance_exponent = -1 / 6.0   # SRLP's literal (== p - 1, declared exactly)

    def __init__(self, D, n, tau_crit_bank, lambda_p=0.35, rho_s=2650.0,
                 rho=1000.0, g=9.805, epsilon=0.2):
        self.D = D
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
        return (self.n * (self.rho * self.g) ** (5 / 3.0)
                * ((1 + self.epsilon) * self.tau_crit_bank) ** (-5 / 3.0)
                * Q * S ** (7 / 6.0))

    def channel_depth(self, S):
        # SRLP compute_flow_depth (paper draft Eq. 7)
        return (1 + self.epsilon) * self.tau_crit_bank / (self.rho * self.g * S)
