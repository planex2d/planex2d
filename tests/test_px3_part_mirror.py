import pytest

from planex import px3, _planex as px
from planex._partbody import _OwnPart

XZ = px.Plane(px.XZ)
PARTS = [px3.Part, _OwnPart]


def _unify(cls, parts):
    return (px3.Unify if cls is px3.Part else cls._calls.Unify)(parts)


def _wire(cls):
    part = cls(id="W")
    part.Spline([(0, 1, 0), (20, 10, 5), (40, 6, 20)], id="S1")
    part.Spline([(0, 0, 0), (20, 0, 5), (40, 0, 20)], id="S0")
    part.Polyline([(0, 2, 0), (50, 3, 0), (50, 40, 30)], radii=8)
    part.Arc((0, 1, 0), (20, 1, 0), through=(10, 6, 5))
    return part


def _ends(part):
    return {k: [tuple(v.p) for v in shape.vertices] for k, shape in part._curves.items.items()}


def _negated(points):
    return [(x, -y, z) for x, y, z in points]


def _half_solid(cls):
    part = cls(id="H")
    sk = part.Sketch(px.XY)
    sk.Rectangle((0, 0), (40, 30))
    return part.Pad(sk, 8)


@pytest.mark.parametrize("cls", PARTS)
def test_mirrored_wireframe(cls):
    part = _wire(cls)
    image = part.Mirrored(XZ)
    a, b = _ends(part), _ends(image)
    assert list(a) == list(b)
    assert all(_negated(a[k]) == b[k] for k in a)
    assert all(image._curves.through[k] == _negated(v) for k, v in part._curves.through.items())
    assert a["S0"] == b["S0"] or _negated(a["S0"]) == b["S0"]


@pytest.mark.parametrize("cls", PARTS)
def test_mirror_in_place_and_mirrored_alone(cls):
    part = _wire(cls)
    before, ids = _ends(part), [e.id for e in part.curves]
    image = part.Mirrored((0, 0, 0), (0, 1, 0))
    assert _ends(part) == before and image.id != part.id
    assert part.Mirror((0, 0, 0), (0, 1, 0)) is part
    assert _ends(part) == _ends(image) and part.id == "W"
    assert [e.id for e in part.curves] == ids


@pytest.mark.parametrize("cls", PARTS)
def test_mirrored_solid_unified(cls):
    part = _half_solid(cls)
    whole = _unify(cls, [part, part.Mirrored(XZ)])
    assert whole.Measure()["volume"] == 2 * part.Measure()["volume"]
    assert len(whole.solids) == 1


@pytest.mark.parametrize("cls", PARTS)
def test_mirror_plane_forms(cls):
    part = _half_solid(cls)
    volume = part.Measure()["volume"]
    for args in [((0, 0, 0), (0, 1, 0)), (XZ,), (px.XZ,), (part.faces("Pad.1.Face.*")[0],)]:
        assert part.Mirrored(*args).Measure()["volume"] == volume
    with pytest.raises(ValueError, match="not flat"):
        round_part = cls(id="C")
        sk = round_part.Sketch(px.XY)
        sk.Circle((0, 0), 5)
        round_part.Pad(sk, 4)
        curved = [f for f in round_part.faces if f.kind != "plane"]
        part.Mirrored(curved[0])
    with pytest.raises(ValueError, match="zero"):
        part.Mirrored((0, 0, 0), (0, 0, 0))
