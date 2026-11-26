"""Throwaway prototype: two sediment stores (channel, floodplain), two fluxes, one exchange by lateral migration.
Normal flow on the water-surface slope; gravel closure (wide-channel forms); explicit fluxes, exact local exchange.
Question: does the full-exchange limit reproduce the single-store (GRLP) long profile, and what does no exchange do?"""
import sys, time
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/src')
from fluvtree.closures.gravel import GravelClosure

c = GravelClosure(D=0.03); lam = c.lambda_p; yr = 3.15e7
Q, B, S0, L, n = 100.0, 500.0, 0.005, 100e3, 101
x = np.linspace(0.0, L, n); dx = x[1] - x[0]
K = c._resistance_coefficient()
FACTOR = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0          # supply change at t = 0
Qs_eq = float(c.sediment_discharge(Q, S0)); Qs_in = FACTOR * Qs_eq
S_new = (Qs_in / (c.k_Qs * Q)) ** (1 / c.p)

def unit_flux(h, S):
    return c._unit_sediment_discharge(h, S)

def normal_depth(S, b, H, h):
    """Channel depth of flow Q on slope S in a channel (b, H) with a floodplain of width B - b: Newton, warm start."""
    for _ in range(4):
        y = np.maximum(h - H, 0.0)
        f = K * np.sqrt(S) * (b * h ** (5 / 3) + (B - b) * y ** (5 / 3)) - Q
        df = K * np.sqrt(S) * (5 / 3) * (b * h ** (2 / 3) + (B - b) * y ** (2 / 3))
        h = np.maximum(h - f / df, 0.2 * h)
    return h

def run_two_store(Xi, T, dt, log_every):
    b0 = float(c.channel_width(Q, S0)); h0 = float(c.channel_depth(S0))
    zf = S0 * (L + dx - x); zt = zf - h0                      # bankfull self-formed start
    h = np.full(n, h0); out = []; t = 0.0; k = 0
    eta_bl = 0.0                                              # water surface at base level (one cell past the outlet)
    while t < T:
        H = np.maximum(zf - zt, 0.0)
        eta = zt + h
        S = np.maximum(np.diff(np.append(eta, eta_bl)) / -dx, 1e-7)        # water-surface slope below each node
        b = np.minimum(c.channel_width(Q, S), B)                           # width at its threshold value (fast)
        h = normal_depth(S, b, H, h)
        y = np.maximum(h - H, 0.0)
        Qc = b * unit_flux(h, S); Qf = (B - b) * unit_flux(y, S)           # leaving each node, channel and floodplain
        Qc_in = np.append(Qs_in, Qc[:-1]); Qf_in = np.append(0.0, Qf[:-1])
        zt = zt + dt * (Qc_in - Qc) / ((1 - lam) * b * dx)
        zf = zf + dt * (Qf_in - Qf) / ((1 - lam) * np.maximum(B - b, 1e-9) * dx)
        # exchange: migration at zetadot = Xi Q_s,c / ((1 - lam) b h) moves (h - H) between the stores, exactly over dt
        if Xi > 0:
            zeta = Xi * Qc / ((1 - lam) * b * h)
            r = zeta * B / (b * np.maximum(B - b, 1e-9))
            Hn = zf - zt
            Hnew = h + (Hn - h) * np.exp(-r * dt)
            mean = (b * zt + (B - b) * zf) / B                             # conserved
            zt = mean - (B - b) / B * Hnew; zf = mean + b / B * Hnew
        over = zt > zf                                                     # bank height cannot be negative
        if over.any():
            mean = (b * zt + (B - b) * zf) / B
            zt = np.where(over, mean, zt); zf = np.where(over, mean, zf)
        t += dt; k += 1
        if k % log_every == 0:
            out.append((t, zt.copy(), zf.copy(), b.copy(), h.copy(), (b * zt + (B - b) * zf) / B, Qc.copy(), Qf.copy()))
    return out

def run_single_store(T, dt, log_every):
    z = S0 * (L + dx - x); out = []; t = 0.0; k = 0
    while t < T:
        S = np.maximum(np.diff(np.append(z, 0.0)) / -dx, 1e-7)
        Qs = c.sediment_discharge(Q, S)
        z = z + dt * (np.append(Qs_in, Qs[:-1]) - Qs) / ((1 - lam) * B * dx)
        t += dt; k += 1
        if k % log_every == 0:
            out.append((t, z.copy()))
    return out

if __name__ == "__main__":
    dt = 0.05 * yr; T = 60000 * yr; every = int(round(T / dt / 6))
    print("gravel, D = %.2f m, Q = %g m3/s, valley B = %g m, initial slope %g, %d nodes over %g km; supply x %.1f at t = 0; dt = %.2f yr, explicit" % (c.D, Q, B, S0, n, L / 1e3, FACTOR, dt / yr))
    print("initial channel: b = %.1f m, h = %.3f m; GRLP steady slope after the change: %.6f" % (c.channel_width(Q, S0), c.channel_depth(S0), S_new))
    t0 = time.time(); ref = run_single_store(T, dt, every); print("single store (GRLP form): %.1f s" % (time.time() - t0))
    for Xi in (1.0, 0.1, 0.01, 0.0):
        t0 = time.time(); res = run_two_store(Xi, T, dt, every)
        print("--- Xi = %g  (%.1f s)" % (Xi, time.time() - t0))
        for (t, zt, zf, b, h, zmean, Qc, Qf), (_, z) in zip(res, ref):
            H = zf - zt
            print("  t = %6.0f yr: max |z_mean - z_GRLP| = %8.4f m (GRLP change so far %7.3f m at the head); head: thalweg %8.3f, floodplain %8.3f, H/h = %.3f, b = %6.1f m; mid H/h = %.3f; Q_s,f/Q_s,c at the head = %.3f"
                  % (t / yr, np.max(np.abs(zmean - z)), z[0] - S0 * (L + dx), zt[0], zf[0], H[0] / h[0], b[0], H[n // 2] / h[n // 2], Qf[0] / max(Qc[0], 1e-30)))
