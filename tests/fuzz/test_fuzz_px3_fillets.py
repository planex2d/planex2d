# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's fillets and chamfers on every edge of a thin-walled box, the pattern of OpenCASCADE's reports 1808 and 1821 (a
rounding about the wall's thickness crosses itself, or OpenCASCADE's build crashes): an open cup or a closed hollow box,
its walls t thick, every edge rounded with a size from a fifth of t to one and a half times t, the box placed anywhere.
Each call raises a ValueError named after the call, or gives a valid closed solid no larger than the box; the box stays as
it was."""
import pytest

pytest.importorskip("hypothesis")

from hypothesis import assume  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

import fuzzlib  # noqa: E402
import planex as px  # noqa: E402
from planex import px3  # noqa: E402

REL = 1e-9


@st.composite
def thin_boxes(draw):
    dims = tuple(draw(st.floats(5.0, 40.0)) for _ in range(3))
    t = draw(st.floats(0.2, 3.0))
    assume(4.0 * t < min(dims))
    is_open = draw(st.booleans())
    kind = draw(st.sampled_from(("Fillet", "Chamfer")))
    size = draw(st.floats(0.2, 1.5)) * t
    direction = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(3))
    assume(sum(d * d for d in direction) > 0.01)
    placement = direction, draw(st.floats(0.0, 360.0)), tuple(draw(fuzzlib.coordinate(-100.0, 100.0)) for _ in range(3))
    return dims, t, is_open, kind, size, placement


def thin_box(dims, t, is_open):
    a, b, c = dims
    inside = px3.Box((t, t, t), a - 2 * t, b - 2 * t, c if is_open else c - 2 * t)
    return px3.Box((0, 0, 0), a, b, c) - inside


def state(part):
    return part.mass, len(part.faces), len(part.edges)


def check_rounding(spec):
    dims, t, is_open, kind, size, (direction, angle, offset) = spec
    part = thin_box(dims, t, is_open).Rotated((0, 0, 0), direction, angle).Translated(offset)
    before = state(part)
    try:
        out = getattr(part, kind + "ed")(part.edges, size)
    except ValueError as x:
        assert str(x).startswith(kind + ": "), (str(x), spec)
        out = None
    assert state(part) == before, spec
    if out is None:
        return
    check = px.debug.CheckShape(out)
    assert check["valid"] and check["closed"], (check, spec)
    assert 0.0 < out.mass <= dims[0] * dims[1] * dims[2] * (1.0 + REL), (out.mass, spec)


# a cup and a hollow box rounded at a third, at half and at the whole of their wall's thickness, in place and turned
PINNED = [((20.0, 15.0, 10.0), 1.0, is_open, kind, size, ((0.0, 0.0, 1.0), 0.0, (0.0, 0.0, 0.0)))
          for is_open in (True, False) for kind in ("Fillet", "Chamfer") for size in (1.0 / 3.0, 0.5, 1.0)]
PINNED += [((20.0, 15.0, 10.0), 1.0, True, "Fillet", 0.5, ((1.0, 1.0, 1.0), 37.0, (3.0, -7.0, 11.0)))]


@pytest.mark.fuzz
def test_roundings_of_every_edge_of_a_thin_walled_box(fuzz_budget):
    fuzzlib.run(check_rounding, thin_boxes(), fuzz_budget, pinned=PINNED)
