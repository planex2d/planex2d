# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import sys
import types

import pytest

import planex as px
from helpers import stub_webgui

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ


def square():
    return px.Move((0, 0)).Rectangle(1, 1).Face()


@pytest.fixture
def viewer(monkeypatch):
    """planex2d-webgpu standing in: its plot3d keeps what it was given (the real one waits for a browser)"""
    calls = []
    module = types.ModuleType("planex2d_webgpu")
    module.plot3d = lambda shape, **kwargs: calls.append((shape, kwargs)) or "view"
    module.write_html = lambda shape, path, **kwargs: calls.append((shape, dict(kwargs, path=path)))
    monkeypatch.setitem(sys.modules, "planex2d_webgpu", module)
    return calls


def test_px_has_no_plot3d_any_more():
    assert not hasattr(px, "Plot3d") and not hasattr(px.Face, "Plot3d") and not hasattr(px.QuickSketch, "Plot3d")
    assert hasattr(px3.Shape, "Plot3d")


def test_the_webgui_compound_holds_everything():
    from planex._plot3d import _plot3d_compound

    f = square()
    lifted = f.Translated((0, 0, 2))
    s = px.Move((0, 0)).Line((2, 0))
    compound = _plot3d_compound([f, lifted, [px.Line((0, 0), (1, 1)), s], px.Compound([f]),
                                 occ.Box((3, 0, 0), (4, 1, 1))])
    assert len(compound.faces) == 3 + 6 and len(compound.solids) == 1
    assert max(face.center.z for face in compound.faces) == pytest.approx(2)
    with pytest.raises(TypeError, match="px3.Plot3d"):
        px3.Plot3d([f, 1], backend="webgui")
    with pytest.raises(ValueError, match="nothing to draw"):
        px3.Plot3d([px.QuickSketch()], backend="webgui")


def test_webgui_draws_the_compound_and_takes_no_options(monkeypatch):
    calls = []
    stub_webgui(monkeypatch, lambda obj, **kwargs: calls.append((obj, kwargs)) or "webgui scene")
    assert px3.Plot3d([square(), px3.Box((3, 0, 0), 1, 1, 1)], backend="webgui", width=640, height=400) == "webgui scene"
    (shape, kwargs), = calls
    assert len(shape.shape.faces) == 1 + 6 and kwargs == {"width": 640, "height": 400}
    from planex._plot3d import SOLID

    assert shape.colors == [px._planex._SURFACE] + [SOLID] * 6
    with pytest.raises(TypeError, match="options=.*webgpu"):
        px3.Plot3d(square(), backend="webgui", options={"display": "faces"})
    with pytest.raises(ValueError, match="'vtk'.*'webgpu' or 'webgui'"):
        px3.Plot3d(square(), backend="vtk")


def test_webgpu_without_planex2d_webgpu_says_how_to_install(monkeypatch):
    monkeypatch.setitem(sys.modules, "planex2d_webgpu", None)
    with pytest.raises(ImportError, match="pip install planex2d-webgpu.*backend='webgui'"):
        px3.Plot3d(px3.Box((0, 0, 0), 1, 1, 1))


def test_webgpu_hands_the_shape_the_settings_and_what_the_cursor_names(viewer):
    box = px3.Box((0, 0, 0), 10, 20, 5, id="block")
    box.faces[5].name = "top"
    assert px3.Plot3d(box, options={"display": "faces"}, width=640, height=480) == "view"
    (shape, kwargs), = viewer
    assert isinstance(shape, occ.TopoDS_Shape) and len(shape.faces) == 6
    assert kwargs["options"] == {"display": "faces"} and (kwargs["width"], kwargs["height"]) == (640, 480)
    assert kwargs["tessellation"] == dict(px.config.tessellation)
    assert kwargs["overlay"] == {"sketch": None, "planes": []}
    assert kwargs["info"]("face", 5, None) == {"name": "top", "idx": 5, "id": box.id + ".block.Face.6"}
    corner = kwargs["info"]("vertex", 0, (10.0, 20.0, 5.0))
    assert corner["id"].startswith(box.id + ".block.Vertex.")
    assert kwargs["measure"]([("face", 5, None)])["area"] == pytest.approx(200)
    assert kwargs["measure"]([("face", 0, None), ("face", 5, None)])["distance"] == pytest.approx(5)
    assert box.Plot3d(width=300) == "view" and viewer[1][1]["width"] == 300


def test_a_face_is_drawn_in_its_own_color_a_surface_pale_yellow_a_solids_face_in_the_views_grey(viewer):
    box = px3.Box((0, 0, 0), 10, 10, 10)
    box.faces[0].col = (1, 0, 0)
    skin = px3.Revolve(px.QuickSketch(px.XZ).Move((20, 0)).Line((20, 10)), px.V, solid=False)
    px3.Plot3d([box, skin])
    colors = viewer[0][1]["face_colors"]
    assert colors[0] == (1.0, 0.0, 0.0, 1.0) and colors[1:6] == [None] * 5
    assert colors[6:] == [px._planex._SURFACE] * len(skin.faces)
    assert px._planex._SURFACE == pytest.approx((1.0, 242 / 255, 168 / 255, 1.0))


def test_a_sketch_is_drawn_over_the_part_with_its_plane_and_planes_as_squares(viewer):
    box = px3.Box((0, 0, 0), 10, 10, 10)
    sk = px.QuickSketch(px.Plane(px.XY, (0, 0, 10)))
    sk.Move((2, 2)).Rectangle(4, 4)
    px3.Plot3d([box, sk, px.XZ])
    overlay = viewer[0][1]["overlay"]
    assert len(overlay["sketch"]["lines"]) == 4 and len(overlay["planes"]) == 1
    assert all(abs(p[2] - 10) < 1e-9 for line in overlay["sketch"]["lines"] for p in line["pts"])
    with pytest.raises(ValueError, match="one sketch at a time.*sketch.Wires"):
        px3.Plot3d([box, sk, px.QuickSketch()])
    px3.Plot3d(sk)
    assert len(viewer[-1][0].edges) == 4


def test_netgens_plain_view_draws_planes_as_squares_beside_a_part():
    pytest.importorskip("netgen.webgui")
    box = px3.Box((0, 0, 0), 4, 4, 4)
    assert px3.Plot3d([box, px.Plane(px.XY)], backend="webgui") is not None


def test_write_html_hands_the_view_its_page_path_and_what_the_cursor_names(viewer, tmp_path):
    box = px3.Box((0, 0, 0), 10, 20, 5, id="block")
    box.faces[5].name = "top"
    px3.WriteHtml(box, tmp_path / "block", options={"display": "faces"}, width=640, height=480)
    (shape, kwargs), = viewer
    assert kwargs["path"] == str(tmp_path / "block.html") and kwargs["options"] == {"display": "faces"}
    assert (kwargs["width"], kwargs["height"]) == (640, 480)
    assert kwargs["info"]("face", 5, None)["name"] == "top" and kwargs["measure"]([("face", 5, None)])["area"] == pytest.approx(200)


def test_write_html_without_planex2d_webgpu_says_how_to_install(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "planex2d_webgpu", None)
    with pytest.raises(ImportError, match="pip install planex2d-webgpu"):
        px3.WriteHtml(px3.Box((0, 0, 0), 1, 1, 1), tmp_path / "x")
