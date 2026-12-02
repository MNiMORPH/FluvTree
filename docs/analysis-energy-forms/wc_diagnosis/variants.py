"""Variants of the law face, installed over an instance's _faces (nothing in
src/ is edited). install(s, width=, rs=, fp=) with
  width: how the channel width b and the floodplain width W go to the face:
         "ratio" (the solver's: own times ratios), "linear" (the same three-cell
         weights on the values themselves), "own" (the cell's own),
         "mean2" (mean of the cell and the cell below; own beside a cell without a channel),
         "ratio:<e>" (the solver's ratio rule with a floor of e meters inside the ratios, not 1e-12)
  rs:    how the channel's hydraulic radius and the two slopes go: "ratio", "linear", "own"
  fp:    the depth of water over the floodplain: "linear" (the solver's), "own",
         "mean2" (the solver's at a head)
The code is the "law" branch of EvolvingChannelSolver._faces with `carried` generalized."""
import numpy as np


def install(s, width="ratio", rs="ratio", fp="linear"):
    def faces(h, H, b, sec, Sf, d=None):
        self = s
        i, dn = self._inn, self._down[self._inn]
        wq = self._q_share[i]
        closed = self._closed_fixed if self._closed_fixed is not None else np.zeros(self._n, bool)
        c, e, ka = self.closure, self._face_log_floor, self._face_kappa
        up = self._up_one[i]
        one = up >= 0
        upc = np.where(one, up, i)
        plain = (closed[i] | closed[dn] | closed[upc]) & self._face_plain_beside_closed
        wa = np.where(plain, 0.0, np.where(one, 0.5 * (1.0 - ka), 0.0))
        wb = np.where(plain, 0.0, np.where(one, 0.5 * (1.0 + ka), 1.0))
        wm = np.where(plain, 0.0, 1.0)

        def carried(x, share, mode):
            xi, xu, xd = x[i], x[upc], share * x[dn]
            if mode.startswith("ratio:"):      # the ratio rule with its own floor [units of x]
                ee = float(mode.split(":")[1])
                E = ((xi + ee) / (xu + ee)) ** (0.5 * wa) * ((xd + ee) / (xi + ee)) ** (0.5 * wb)
                return xi * E, (E * (1.0 + 0.5 * (wa - wb) * xi / (xi + ee)),
                                0.5 * wb * xi * E / (xd + ee) * share,
                                -0.5 * wa * xi * E / (xu + ee))
            if mode == "ratio":
                E = ((xi + e) / (xu + e)) ** (0.5 * wa) * ((xd + e) / (xi + e)) ** (0.5 * wb)
                return xi * E, (E * (1.0 + 0.5 * (wa - wb) * xi / (xi + e)),
                                0.5 * wb * xi * E / (xd + e) * share,
                                -0.5 * wa * xi * E / (xu + e))
            if mode == "linear":
                return xi + 0.5 * (wa * (xi - xu) + wb * (xd - xi)), (
                    1.0 + 0.5 * (wa - wb), 0.5 * wb * share, -0.5 * wa)
            if mode == "own":
                return xi.copy(), (np.ones(i.size), np.zeros(i.size), np.zeros(i.size))
            if mode == "mean2":
                return xi + 0.5 * wm * (xd - xi), (1.0 - 0.5 * wm, 0.5 * wm * share, np.zeros(i.size))
            raise ValueError(mode)

        over = h - np.maximum(H, 0.0)
        yF, gy = carried(over, 1.0, fp)
        sf = {k: sec[k].copy() for k in self._face_keys}
        parts = {}
        for k, (kw, kR, kS) in (("Qc", ("b", "Rc", "S_channel")),
                                ("Qf", ("W", "over", "S_floodplain"))):
            wid = b if kw == "b" else sec["W"]
            wF, gw = carried(wid, wq, width)
            SF, gS = carried(sec[kS], 1.0, rs)
            if k == "Qc":
                RF, gR = carried(sec[kR], 1.0, rs)
                R_w = 0.0
            else:
                yp = np.maximum(yF, 0.0)
                RF, R_y, R_w = yp, 1.0, 0.0
                gR = tuple(R_y * g for g in gy)
            wet = RF > 0
            Rs = np.where(wet, RF, 1.0)
            q = np.where(wet, c._unit_sediment_discharge(Rs, SF), 0.0)
            sf[k][i] = self.intermittency * wF * q
            if d is not None:
                qR = np.where(wet, (c._unit_sediment_discharge(Rs * (1 + 1e-7), SF) - q) / (1e-7 * Rs), 0.0)
                qS = np.where(wet, (c._unit_sediment_discharge(Rs, SF * (1 + 1e-7)) - q) / (1e-7 * SF), 0.0)
                parts[k] = ((kw, self.intermittency * (q + wF * qR * R_w), gw),
                            (kR, self.intermittency * wF * qR, gR),
                            (kS, self.intermittency * wF * qS, gS))
        if d is None:
            return sf, None
        d = {name: dict(d[name]) for name in ("h", "H")}
        d["h"]["over"], d["H"]["over"] = np.ones(self._n), -(H > 0).astype(float)
        zero = {k: np.zeros(self._n) for k in self._face_keys}
        dF = {"own": {"z": zero}, "dn": {"z": zero}, "up": {"z": zero}}
        for name in ("h", "H"):
            for side in dF:
                dF[side][name] = {}
            for k in self._face_keys:
                own = d[name][k].copy()
                below, above = np.zeros(self._n), np.zeros(self._n)
                if k in parts:
                    own[i] = 0.0
                    for key, dQ, g in parts[k]:
                        own[i] += dQ * g[0] * d[name][key][i]
                        below[i] += dQ * g[1] * d[name][key][dn]
                        above[i] += dQ * g[2] * d[name][key][upc]
                dF["own"][name][k], dF["dn"][name][k] = own, below
                dF["up"][name][k] = above
        return sf, dF
    assert not s.closure.hydraulic_radius and s._floodplain_relief == 0
    s._faces = faces
    return s




VARIANTS = {            # name: (width, rs, fp)
    "base":        ("ratio", "ratio", "linear"),
    "w_linear":    ("linear", "ratio", "linear"),
    "w_own":       ("own", "ratio", "linear"),
    "w_mean2":     ("mean2", "ratio", "linear"),
    "rs_linear":   ("ratio", "linear", "linear"),
    "fp_own":      ("ratio", "ratio", "own"),
    "w_mean2+fp_own": ("mean2", "ratio", "own"),
    "w_own+fp_own": ("own", "ratio", "own"),
    "w_linear+fp_own": ("linear", "ratio", "own"),
    "w_mean2+rs_linear": ("mean2", "linear", "linear"),
    "w_floor1":    ("ratio:1", "ratio", "linear"),      # width ratios with a floor of 1 m
    "w_floor10":   ("ratio:10", "ratio", "linear"),     # ... of 10 m
    "w_floor100":  ("ratio:100", "ratio", "linear"),    # ... of 100 m
    "all_linear":  ("linear", "linear", "linear"),
    "w_mean2+rs_linear+fp_own": ("mean2", "linear", "own"),
}
