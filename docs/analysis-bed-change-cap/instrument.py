"""Instrument a solver's march, without changing its results: every Newton solve of a part is
recorded (length, converged or not), and for each converged part, per node,

- dz:  the channel bed's change over the part, z_t(end) - z_t(start) [m];
- r:   dz over the depth at the part's start, dz / h0;
- Cr:  the bed Courant number of the channel bed, c_b dt / dx, from the solver's own Jacobian at the
       part's end state (``_system``): the change of the cell's net bed-material outflow (channel and
       floodplain, leaving less arriving) with its own thalweg z_t, the flow following through the
       energy rows (h, and sigma with two flows, eliminated by their Jacobian), z_f held, the width
       held (``width="fixed"`` for this evaluation only, so the storage term is b/B exactly), divided
       by that storage:  Cr_j = dt / ((1 - lambda) b_j dx_j) * d(net_j)/d(z_t,j).
       So c_b = d(net)/d(z_t) / ((1 - lambda) b), the load per unit channel width per meter of bed;
       Cr_up the same with respect to the node above (minus the advective Courant number in a
       uniform reach), and eig_min the least real part of the eigenvalues of the whole matrix C
       (a backward-Euler mode with eigenvalue e is multiplied by 1 / (1 + e); e < 0 grows, e < -1
       turns over, e < -2 grows turned over).
Case builders: case(name, method) for the light Y and the lone 5- and 8-node bankfull fills of
docs/analysis-bed-odd-even (reach.py) at +0.1 and +0.3 m.
"""
import os, sys, time, warnings
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-bed-odd-even"))
import numpy as np
import reach
import beaver_y as Y
YR = 3.15576e7
warnings.simplefilter("ignore")


def flips(d):
    df = np.diff(d)
    return int(np.sum((df[:-1] * df[1:] < 0) & (np.abs(df[:-1]) > 1e-3) & (np.abs(df[1:]) > 1e-3)))


def case(name, method):
    """name: "Y", or (n, rise); method: "exact" (divided, fitted weight 10/3, its "exact" length) or
    "modal" (two flows, the modal weight, which needs the fitted weight 10/3: without it the modal
    weight is off, ``_modal_on``). Returns the solver and the nodes reported."""
    parts = "two" if method == "modal" else "divided"
    if name == "Y":
        net, s = Y.build(parts)
        k = np.arange(5, 10)
        s._friction_fit = 10.0 / 3.0
    else:
        n, rise = name
        net, s = reach.build(n=n, rise=rise, fit=10.0 / 3.0,
                             flow_parts=parts)
        k = np.arange(n)
    if parts == "two":
        s.depth_weight = "modal"
        assert s._modal_on()
    return s, k


def courant(s, zt, zf, h, b, dt):
    """The matrix C (n x n) of the docstring at the state (zt, zf, h, b), a part of length dt
    starting from the solver's present state."""
    n = s._n
    keep = {k: getattr(s, k, None) for k in ("width", "_sig_now", "_last_F", "_last_a", "_last_net")}
    s.width = "fixed"
    if s.flow_parts == "two":
        s._sig_now = s._sig_newton
    try:
        res, sec, J = s._system(zt, zf, h, b, s.z_t, s.z_f, b, dt, True)
    finally:
        for k, v in keep.items():
            setattr(s, k, v)
    J = J.toarray()
    F = np.arange(2 * n, J.shape[0])            # the flow's unknowns, and its rows
    dflow = -np.linalg.solve(J[np.ix_(F, F)], J[np.ix_(F, np.arange(n))])
    tot = J[:n, :n] + J[:n, F] @ dflow          # d R_t / d z_t, the flow following
    store = b / s._Bn
    return (tot - np.diag(store)) / store[:, None]


def attach(s, with_courant=True):
    """Wrap s._newton; the records go to s._rec (a list of dicts)."""
    s._rec = []
    newton = s._newton

    def wrapped(dt, tol, max_iter):
        zt0, h0 = s.z_t.copy(), s.h.copy()
        out = newton(dt, tol, max_iter)
        zt, zf, h, b, ok, norm = out
        r = dict(dt=dt, ok=bool(ok))
        if ok:
            r["dz"] = zt - zt0
            r["r"] = (zt - zt0) / np.maximum(h0, 1e-9)
            r["h0"] = h0
            r["y1"] = h - (zf - zt)
            if with_courant:
                C = courant(s, zt, zf, h, b, dt)
                r["Cr"] = np.diag(C).copy()
                up = np.zeros(s._n)
                for i in s._inn:
                    up[s._down[i]] = min(up[s._down[i]], C[s._down[i], i])
                r["Cr_up"] = up
                r["eig_min"] = float(np.min(np.linalg.eigvals(C).real))
        s._rec.append(r)
        return out
    s._newton = wrapped
    return s


def run(name, method, N, total=0.1, with_courant=True):
    s, k = case(name, method)
    attach(s, with_courant)
    z0 = s.z_t.copy()
    t0 = time.time()
    for _ in range(N):
        s.evolve(1, total * YR / N)
    return dict(dz=(s.z_t - z0)[k], k=k, rec=s._rec, time=time.time() - t0, s=s)
