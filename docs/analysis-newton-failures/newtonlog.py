"""
Every Newton solve of the evolving channel, logged (docs/analysis-newton-failures).

    python docs/analysis-newton-failures/newtonlog.py OUT_DIR CASE [--plain]

CASE: A, B, C, D (docs/analysis-width-speed/bench.py) or E (the long-tier
dynamic-confluence test with the whole tributary stripped of its channel,
tests/test_dynamic_confluence.py, capped at E_STEPS steps of 5 yr).

The logging `_newton` below is the solver's own, line for line, with records
added; nothing it computes is changed (checked: end states bitwise equal to
an unpatched run, --plain). Writes OUT_DIR/CASE.log.pkl: one record a solve,
and OUT_DIR/CASE.snaps.pkl: a deep copy of the solver at the entry of the
first SNAP_MAX solves that failed (for the experiments of experiments.py).

A trial of the line search is one of:
  'neg'   refused before evaluation (a depth or a held bank height <= 0)
  'none'  the width has no value
  'nonfin' a residual not finite
  'worse' evaluated, max |residual| not below the current one
  'ok'    accepted
"""
import copy
import os
import pickle
import sys
import time
import warnings

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "tests"))
sys.path.insert(0, os.path.join(ROOT, "docs", "analysis-width-speed"))

import numpy as np                                             # noqa: E402
from scipy import sparse                                       # noqa: E402
from scipy.sparse.linalg import spsolve                        # noqa: E402

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as ECS  # noqa: E402
import bench                                                   # noqa: E402

YR = 3.15576e7
SNAP_MAX = int(os.environ.get("NL_SNAP", "40"))
# a trial stopping rule (replay.py "stall5"): stop when max |res| has fallen by
# less than 10 % over the last NL_STALL iterations; 0: off (the solver's own rule)
STALL = int(os.environ.get("NL_STALL", "0"))
# a trial line search: "max" the solver's own (max |res| must fall), "l2" (the
# 2-norm must fall), "nm" (non-monotone: max |res| below the largest of the last
# five accepted)
MERIT = os.environ.get("NL_MERIT", "max")


def _better(res2, norm, hist, res_now):
    if MERIT == "l2":
        return np.linalg.norm(res2) < np.linalg.norm(res_now)
    if MERIT == "nm":
        return np.max(np.abs(res2)) < max(hist[-5:])
    return np.max(np.abs(res2)) < norm
E_STEPS = 12
LOG, SNAPS = [], []
_orig_newton = ECS._newton


def where_largest(s, res):
    """Block, node and state at the largest residual."""
    n = s._n
    k = int(np.argmax(np.abs(res)))
    blk, j = ["R_t", "R_f", "G", "Gf"][k // n], k % n
    return blk, j


def state_at(s, zt, zf, h, b, j):
    H = zf - zt
    sig = getattr(s, "_sig_now", None) if s.flow_parts == "two" else None
    with np.errstate(all="ignore"):
        Fr_c, Fr_f = s._froude_parts(h, H, b, sig)
        g = s._section(h, H, b, only_width=True)["dbdt"]
    return dict(y=float(h[j] - H[j]), H=float(H[j]), b=float(b[j]), B=float(s._Bn[j]),
                Fr_c=float(Fr_c[j]), Fr_f=float(Fr_f[j]), dbdt=float(g[j]),
                bmin=float(2 * max(H[j], 0)), closed=bool(s._closed_fixed[j])
                if s._closed_fixed is not None else None, Q=float(s._Qn[j]))


def logging_newton(self, dt, tol, max_iter):
    rec = dict(dt=dt, iters=[], t0=time.perf_counter(), nres=0)
    snap = copy.deepcopy(self) if len(SNAPS) < SNAP_MAX else None
    # ---- the solver's own _newton, records added -------------------------
    n = self._n
    zt, zf, h = self.z_t.copy(), self.z_f.copy(), self.h.copy()
    if self._floor_anchor_rule == "last":
        self._floor_anchor = h.copy()
    h_ref = self._depth_scale()
    eta = h / h_ref
    two = self.flow_parts == "two"
    if two:
        self._check_two()
        if (self._friction_fit is not None and not self._modal_on()) \
                or self._face_rule != "law" or self.junction != "energy":
            raise ValueError("as in the solver")
        if self.exchange_cost is not None:
            raise ValueError("as in the solver")
        sig = self._sigma_start(h)
        if self._modal_on():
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
    rec["nres"] += 1
    self.last_iterations = 0
    rec["norms"] = []
    if res is None:
        rec.update(ok=False, end="first state has no width", norm=np.inf)
        _finish(self, rec, snap)
        return zt, zf, h, self.b.copy(), False, np.inf
    norm = np.max(np.abs(res))
    rec["norms"].append(norm)
    rec["where0"] = where_largest(self, res)
    self._F_accepted = self._last_F.copy()
    self._last_net_ok = self._last_net.copy()
    end = "max_iter"
    for k in range(int(max_iter)):
        if norm < tol:
            end = "converged"
            break
        step = spsolve((J @ columns).tocsc(), -res)
        if not np.all(np.isfinite(step)):
            end = "step not finite"
            break
        damp, improved = 1.0, False
        trials = []
        for _ in range(30):
            zt2, zf2, eta2 = (zt + damp * step[:n], zf + damp * step[n:2 * n],
                              eta + damp * step[2 * n:3 * n])
            h2 = h_ref * eta2
            if two:
                sv2 = sv + damp * step[3 * n:]
                self._sig_now = s_ref * sv2
            okh = np.all(np.where(self._Qn == 0, eta2 >= 0, eta2 > 0))
            okH = (self._closed_fixed is None or np.all((zf2 - zt2)[~self._closed_fixed] > 0))
            if okh and okH:
                res2, b2, _ = self._reduced(zt2, zf2, h2, b, old, dt, False)
                rec["nres"] += 1
                if res2 is None:
                    trials.append(("none", damp, np.nan))
                elif not np.all(np.isfinite(res2)):
                    trials.append(("nonfin", damp, np.nan))
                elif _better(res2, norm, rec["norms"], res):
                    trials.append(("ok", damp, float(np.max(np.abs(res2)))))
                    improved = True
                    break
                else:
                    trials.append(("worse", damp, float(np.max(np.abs(res2))),
                                   where_largest(self, res2)))
            else:
                bad = []
                if not okh:
                    bad.append(("h", np.flatnonzero(np.where(self._Qn == 0, eta2 < 0, eta2 <= 0))[:5].tolist()))
                if not okH:
                    bad.append(("H", np.flatnonzero((zf2 - zt2 <= 0) & ~self._closed_fixed)[:5].tolist()))
                trials.append(("neg", damp, np.nan, bad))
            damp *= 0.5
        it = dict(trials=trials, where=where_largest(self, res), norm=norm,
                  steprel=float(np.max(np.abs(step[2 * n:3 * n]))))
        rec["iters"].append(it)
        if not improved:
            if two:
                self._sig_now = s_ref * sv
            end = "line search"
            it["state"] = state_at(self, zt, zf, h, b, it["where"][1])
            it["res"] = res.copy()
            break
        zt, zf, eta, h = zt2, zf2, eta2, h2
        if two:
            sv = sv2
            self._sig_now = self._sig_newton = s_ref * sv
        res, b, J = self._reduced(zt, zf, h, b2, old, dt, True,
                                  width_known=self._width_relaxed or self.width == "fixed")
        rec["nres"] += 1
        if res is None:
            rec.update(ok=False, end="accepted state has no width", norm=np.inf)
            _finish(self, rec, snap)
            return zt, zf, h, b2, False, np.inf
        norm = np.max(np.abs(res))
        rec["norms"].append(norm)
        self._F_accepted = self._last_F.copy()
        self._last_net_ok = self._last_net.copy()
        self.last_iterations = k + 1
        if STALL and len(rec["norms"]) > STALL and norm >= tol \
                and norm > 0.9 * rec["norms"][-1 - STALL]:
            end = "stall"
            break
    else:
        end = "converged" if norm < tol else "max_iter"
    if norm < tol:
        end = "converged"
    rec.update(ok=bool(norm < tol), end=end, norm=float(norm))
    if not rec["ok"]:
        rec["state_end"] = state_at(self, zt, zf, h, b, where_largest(self, res)[1])
        rec["where_end"] = where_largest(self, res)
    _finish(self, rec, snap)
    return zt, zf, h, b, norm < tol, norm


def _finish(self, rec, snap):
    rec["secs"] = time.perf_counter() - rec.pop("t0")
    rec["sid"] = len(LOG)
    LOG.append(rec)
    if not rec["ok"] and snap is not None:
        SNAPS.append((rec["sid"], snap))


def case_E():
    import test_dynamic_confluence as T
    s = T._twin_tributaries_one_without_a_channel(T.NT)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(E_STEPS):
            s.evolve(1, 5 * YR)
    return {"s": bench._state(s)}, {}


CASES = dict(bench.CASES, E=case_E)


def main():
    out, name = sys.argv[1], sys.argv[2]
    plain = "--plain" in sys.argv
    os.makedirs(out, exist_ok=True)
    if not plain:
        ECS._newton = logging_newton
    t0 = time.perf_counter()
    states, _ = CASES[name]()
    wall = time.perf_counter() - t0
    flat = {"%s_%s" % (k, f): a for k, v in states.items()
            for f, a in zip(("z_t", "z_f", "b", "h"), v)}
    np.savez(os.path.join(out, name + ("_plain" if plain else "") + ".npz"), **flat)
    if not plain:
        with open(os.path.join(out, name + ".log.pkl"), "wb") as f:
            pickle.dump(LOG, f)
        with open(os.path.join(out, name + ".snaps.pkl"), "wb") as f:
            pickle.dump(SNAPS, f)
    print("case %s%s: %.1f s, %d solves" % (name, " plain" if plain else "", wall, len(LOG)))


if __name__ == "__main__":
    main()
