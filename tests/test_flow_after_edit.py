"""
After a channel is cut or erased between two parts of a step, the flow is solved
alone on the new bed (AW, 2026-11-30), so that the next solve starts from depths
that carry the discharge. The simpler first guess, the water surface kept where it
was, stays as an option (``_flow_after_edit = False``) and as the fallback.
"""
import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(__file__))
from test_dynamic_confluence import (                        # noqa: E402
    NT, YR, _twin_tributaries_one_without_a_channel)


def _system_energy_rows(s):
    n = s._n
    s._closed_fixed = s._closed.copy()
    return s._system(s.z_t, s.z_f, s.h, s.b, s.z_t, s.z_f, s.b, 1.0, False)[0][2 * n:]


def test_the_flow_alone_is_the_energy_block_of_the_system_and_is_solved_to_tolerance():
    """A confluence with the channel of one tributary taken away over three cells
    by hand, the water surface kept: a bed on which the depths no longer carry
    the discharge. Read: the flow-only residual, and the depths it is solved to.
    Expected: that residual is the energy block of the full system's (the other
    code path), far from zero here; after the solve the full system's energy
    block is below 1e-8 m at every node, with the bed and the widths untouched."""
    s = _twin_tributaries_one_without_a_channel(3)
    before = _system_energy_rows(s)
    own = s._energy_rows(s.z_t, s.z_f, s.h, s.b)[0]
    np.testing.assert_allclose(own, before, rtol=1e-12, atol=1e-12)
    assert np.max(np.abs(before)) > 1e-2
    bed = (s.z_t.copy(), s.z_f.copy(), s.b.copy())
    h, ok = s._flow_only()
    assert ok
    s.h = h
    assert np.max(np.abs(_system_energy_rows(s))) < 1e-8
    for was, now in zip(bed, (s.z_t, s.z_f, s.b)):
        np.testing.assert_array_equal(now, was)


def _run(flow_after_edit, steps=40):
    """The last three cells of a tributary without a channel, steps of 5 yr; the
    largest energy residual at the start of each solve that follows the cutting
    of a channel."""
    s = _twin_tributaries_one_without_a_channel(3)
    s._flow_after_edit = flow_after_edit
    seen, newton = [], s._newton
    state = dict(births=0)

    def watched(dt, tol, max_iter):
        if s.last_births > state["births"]:
            state["births"] = s.last_births
            seen.append(np.max(np.abs(s._energy_rows(s.z_t, s.z_f, s.h, s.b)[0])))
        return newton(dt, tol, max_iter)
    s._newton = watched
    formed = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        warnings.filterwarnings("error", message=".*did not converge.*")
        for _ in range(steps):
            state["births"] = 0
            s.evolve(1, 5 * YR)
            formed += s.last_births
    return s, formed, np.array(seen)


@pytest.mark.long
def test_a_solve_after_a_channel_is_cut_starts_from_a_flow_that_holds():
    """Expected with the flow solved after edits: at the start of every solve
    that follows a cutting, the energy equation holds to 1e-8 m, the three
    channels form, and after 200 yr every cell has its channel. With only the
    water surface kept: the energy equation does not hold at those starts (more
    than 1 mm somewhere).

    Until 2026-12-03 (centered energy slope, face sections) the two runs also
    agreed after 200 yr, to 2 cm in the floodplain and 0.2 % in width: the first
    guess was corrected by the solve that followed it. With the standard step
    and the law face the run that only keeps the water surface forms the three
    channels and loses them again (cells 59 to 61 without a channel at 200 yr,
    1.19 m from the other run in the floodplain), so that agreement is no longer
    asserted; the option is not the default."""
    solved, formed_a, start_a = _run(True)
    kept, formed_b, start_b = _run(False)
    assert formed_a == 3 and formed_b == 3
    assert start_a.size > 0 and start_a.max() < 1e-8
    assert not solved._closed.any()
    assert start_b.max() > 1e-3
