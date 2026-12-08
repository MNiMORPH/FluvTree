"""
The stability floor with ``_fit_length = "section"`` (docs/analysis-section-default/NOTES.md).

With kappa = 10/3 the section's length is e / s wherever e > 0, so n = (r/2) coth(r / (2e)) there and
n = e + r/2 where e <= 0 (psi = 1), as with "exact" in bank; the corner of n is at e = 0 of the divided
section, which over a wide floodplain lies at both ends of its false control, just over the bank top.
What each test reads is where the mechanism acts:
- the floor's corners: e of the section at each is zero (the identity that defines them);
- the floored n itself over the upper range (the quantity the floor acts on), which the quadrature
  split at those corners holds at mu; split at critical depth alone it falls to 0.078 (0.089 on the
  61 depths read); and over a range narrower than the floor's scan, found through the least n over
  the banks.
Size: TWO_STEEP (Froude 1.3 in bank, banks 1.5 critical depths, valley 2000 m) on 5-m nodes, 20 nodes
(the short reach of test_fixed_channel_flow), n read at the head node: the one section at hand whose
upper range holds both corners; on 20-m nodes (20 nodes) its upper range is 2.7 mm wide.
"""

import numpy as np

import mixed_regime_cases as C
import test_fixed_channel_flow as F


def _solver(monkeypatch):
    monkeypatch.setattr(C, "LENGTH", 100.0)
    s, x = C.solver(F.TWO_STEEP, F.DX_TWO)
    s._friction_fit, s._fit_length = F.FIT, "section"
    return s


def test_the_floors_corners_are_where_the_sections_e_is_zero(monkeypatch):
    s = _solver(monkeypatch)
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    kinks = s._floor_kink(Hp, s.b, s._Qn, s._Bn)
    k = np.array([kk[0] for kk in kinks])
    H = Hp[0]
    # critical depth in bank, both ends of the false control over the banks (0.7109, 0.7474 m)
    assert k.size == 3 and k[0] < H < k[1] < k[2] < H + 0.05
    one = lambda v: np.full(k.size, v)
    e = s._section_e_s(k, one(H), one(s.b[0]), one(s._Qn[0]), one(s._Bn[0]))[0]
    assert np.max(np.abs(e)) < 1e-6
    # and a sign change at each
    e_lo = s._section_e_s(k - 1e-5, one(H), one(s.b[0]), one(s._Qn[0]), one(s._Bn[0]))[0]
    e_hi = s._section_e_s(k + 1e-5, one(H), one(s.b[0]), one(s._Qn[0]), one(s._Bn[0]))[0]
    assert np.all(e_lo * e_hi < 0)


def test_the_floor_holds_over_the_false_control(monkeypatch):
    # the upper range 0.7086-0.7534 m; without the split at e = 0 the floored n falls to 0.0783 at
    # 0.7097 m (docs/analysis-section-default/n_floor_before.out)
    s = _solver(monkeypatch)
    depths = np.linspace(0.700, 0.760, 61)
    raw = np.array([F._stability_quantity(s, d / s.h)[0] for d in depths])
    assert raw.min() < 0.0                                  # the range is there
    s._energy_floor = F.FLOOR
    n = np.array([F._stability_quantity(s, d / s.h)[0] for d in depths])
    assert n.min() > F.FLOOR - 1e-4


def test_the_floor_finds_a_range_narrower_than_its_scan(monkeypatch):
    # TWO_STEEP's section on 20-m nodes: n < mu over 0.7244-0.7272 m alone (2.7 mm, 2.4 cm over the
    # banks), between two depths of the scan; found through the least n over the banks (golden
    # section). With the scan alone the floor finds no range there and n stays at 0.0989
    # (docs/analysis-section-default/bite.out, "least"). 20 nodes, read at the head node.
    monkeypatch.setattr(C, "LENGTH", 400.0)
    s, x = C.solver(F.TWO_STEEP, 20.0)
    s._friction_fit, s._fit_length = F.FIT, "section"
    depths = np.linspace(0.722, 0.730, 41)
    raw = np.array([F._stability_quantity(s, d / s.h)[0] for d in depths])
    assert 0.098 < raw.min() < F.FLOOR - 1e-3                # the range is there, and shallow
    s._energy_floor = F.FLOOR
    n = np.array([F._stability_quantity(s, d / s.h)[0] for d in depths])
    assert n.min() > F.FLOOR - 1e-4


def test_jacobian_of_the_divided_rows_with_the_floor_acting_over_the_false_control(monkeypatch):
    # the depths in the upper range (0.709-0.753 m), each node different, the anchor off the state;
    # the rows' Jacobian (a forward difference over 1e-7 h of the floored energy) against central
    # differences. Measured 7.1e-6 of the largest entry (exact 2.3e-7), the same against central
    # differences over 1e-5, 1e-6, 1e-7 h, and 4.5e-6 without the floor: the length's derivative
    # (central over 1e-5 h of a secant over 1e-6 h), not the floor (jacobian_false_control.out)
    s = _solver(monkeypatch)
    s._energy_floor, s._outlet_fit = F.FLOOR, True
    k = np.arange(s._n)
    h = 0.731 + 0.018 * np.sin(1.3 * k + 0.5)
    s._floor_anchor = h * (1.0 + 0.01 * np.cos(k))
    H = np.maximum(s.z_f - s.z_t, 0.0)
    under = s._floor_drop(h, s._floor_raw(h, H, s.b)[0], H, s.b, F.FLOOR)[1]
    assert under.sum() > s._n // 2
    J = s._energy_rows(s.z_t, s.z_f, h, s.b, True)[1].toarray()
    Jn = np.zeros_like(J)
    for c in range(s._n):
        d = 1e-6 * h[c]
        hp, hm = h.copy(), h.copy()
        hp[c] += d
        hm[c] -= d
        Jn[:, c] = (s._energy_rows(s.z_t, s.z_f, hp, s.b)[0] - s._energy_rows(s.z_t, s.z_f, hm, s.b)[0]) / (2 * d)
    assert np.max(np.abs(J - Jn)) < 2e-5 * np.max(np.abs(J))
