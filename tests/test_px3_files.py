# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math
from pathlib import Path

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ

MESHES = Path(__file__).parent / "data" / "brep_meshes"


def box():
    b = px3.Box((0, 0, 0), 10, 20, 5)
    b.faces.Max(px.z).name = "top"
    return b


def test_px3_reads_and_writes_files_with_the_px_calls():
    for name in ("FromIges", "FromOCC", "WriteStep", "WriteBrep", "WriteIges"):
        assert getattr(px3, name) is getattr(px, name)
    assert px3.Shape.WriteStep is px.WriteStep


def test_px3_reads_a_planar_file_through_occ_as_a_px3_shape(tmp_path):
    plate = px.Face([px.FromPolyline([(0, 0), (40, 0), (40, 20), (0, 20)], closed=True)])
    px.WriteBrep(plate, tmp_path / "plate.brep")
    px.WriteStep(plate, tmp_path / "plate.step")
    assert isinstance(px.FromBrep(tmp_path / "plate.brep"), px.Face)
    assert isinstance(px.FromStep(tmp_path / "plate.step"), px.Face)
    for read in (px3.FromBrep(tmp_path / "plate.brep"), px3.FromStep(tmp_path / "plate.step"),
                 px3.FromStep(tmp_path / "plate.step", scale=1)):
        assert isinstance(read, px3.Shape) and len(read.faces) == 1
        assert read.mass == pytest.approx(800, rel=1e-9)


def test_a_meshed_occ_file_with_curved_faces_reads_through_occ():
    cylinder = MESHES / "meshed_cylinder.brep"
    for read in (px.FromBrep(cylinder), px3.FromBrep(cylinder)):
        assert isinstance(read, px3.Shape) and read.mass == pytest.approx(250 * math.pi, rel=1e-9)


def test_px_readers_go_through_occ_where_their_own_reader_fails(tmp_path, monkeypatch):
    box().WriteBrep(tmp_path / "box.brep")
    box().WriteStep(tmp_path / "box.step")
    (tmp_path / "no.brep").write_text("not a BREP file")
    with pytest.raises(ValueError, match=r"not a BRep file"):
        px.FromBrep(tmp_path / "no.brep")

    def cannot_follow(*args):
        raise ValueError("cannot follow")

    monkeypatch.setattr(px._planex, "_FromBrepText", cannot_follow)
    monkeypatch.setattr(px._planex, "_FromStepText", cannot_follow)
    assert px.FromBrep(tmp_path / "box.brep").mass == pytest.approx(1000, rel=1e-9)
    assert px.FromStep(tmp_path / "box.step").mass == pytest.approx(1000, rel=1e-9)
    with pytest.raises(ValueError, match=r"^cannot follow$"):
        px.FromBrep(tmp_path / "no.brep")


def test_a_part_goes_through_step_in_the_unit_asked(tmp_path):
    box().WriteStep(tmp_path / "box")
    back = px3.FromStep(tmp_path / "box.step")
    assert isinstance(back, px3.Shape) and back.mass == pytest.approx(1000, rel=1e-9)
    assert [f.name for f in back.faces if f.name] == ["top"]
    text = (tmp_path / "box.step").read_text(encoding="latin-1")
    assert ".MILLI." not in text
    box().WriteStep(tmp_path / "inch.step", unit=px.inch)
    assert "INCH" in (tmp_path / "inch.step").read_text(encoding="latin-1").upper()
    assert px3.FromStep(tmp_path / "inch.step").mass == pytest.approx(1000, rel=1e-9)
    assert px3.FromStep(tmp_path / "inch.step", scale=1).mass == pytest.approx(1000 / 0.0254 ** 3, rel=1e-9)
    with pytest.raises(TypeError, match=r"^WriteStep: the export options \(fit_arcs\) are for planex objects"):
        box().WriteStep(tmp_path / "x.step", fit_arcs=True)


@pytest.mark.parametrize("profile", ["circle", "rounded"])
@pytest.mark.parametrize("reverse", [False, True])
def test_a_pad_of_a_curved_profile_keeps_its_names_through_step(tmp_path, profile, reverse):
    face = px.QuickSketch().Circle((0, 0), 10).Face() if profile == "circle" else px.QuickSketch().RectangleC(110, 64).Face()
    if profile == "rounded":
        face.Fillet(face.vertices, 12)
    pad = px3.Pad(face, 30, reverse=reverse)
    pad.faces.Max(px.z).name = "top"
    pad.faces.Min(px.z).name = "bottom"
    pad.edges.Max(px.z).name = "rim"
    pad.WriteStep(tmp_path / "pad")
    back = px3.FromStep(tmp_path / "pad.step")
    assert sorted(f.name for f in back.faces if f.name) == ["bottom", "top"]
    assert "rim" in {e.name for e in back.edges}
    assert back.faces(name="top")[0].center[2] == pytest.approx(pad.faces(name="top")[0].center[2], abs=1e-6)


def test_an_assembly_of_a_named_circle_pad_writes_the_name(tmp_path):
    disc = px3.Pad(px.QuickSketch().Circle((0, 0), 10).Face(), 10)
    disc.faces.Max(px.z).name = "top"
    px3.Assembly().Add(disc).WriteStep(tmp_path / "disc")
    assert "ADVANCED_FACE('top'" in (tmp_path / "disc.step").read_text(encoding="latin-1")


def test_a_part_goes_through_brep_and_iges(tmp_path):
    box().WriteBrep(tmp_path / "box.brep")
    assert px.FromBrep(tmp_path / "box.brep").mass == pytest.approx(1000, rel=1e-12)
    box().WriteIges(tmp_path / "box.igs")
    assert px3.FromIges(tmp_path / "box.igs").mass == pytest.approx(1000, rel=1e-9)
    box().WriteIges(tmp_path / "mm.igs", unit=px.mm)
    assert px3.FromIges(tmp_path / "mm.igs").mass == pytest.approx(1000, rel=1e-9)
    assert px3.FromIges(tmp_path / "mm.igs", scale=1).mass == pytest.approx(1000 * 1e9, rel=1e-9)


def test_a_planex_face_goes_through_iges(tmp_path):
    plate = px.Move((0, 0)).Rectangle(2, 1).Face()
    plate.WriteIges(tmp_path / "plate.igs", unit=px.mm)
    back = px.FromIges(tmp_path / "plate.igs")
    assert isinstance(back, px.Shape) and back.mass == pytest.approx(2, rel=1e-9)


def test_iges_needs_the_occ_integration(tmp_path, monkeypatch):
    import planex._occ
    monkeypatch.setattr(planex._occ, "loaded", False)
    with pytest.raises(ImportError, match=r"^FromIges reads and writes through OCC and needs planex's OCC integration"):
        px.FromIges(tmp_path / "x.igs")


def test_a_parts_names_of_faces_and_edges_and_its_colors_come_back_from_step(tmp_path):
    box = px3.Box((0, 0, 0), 10, 10, 10)
    box.faces.Max(px.z).name = "top"
    box.faces.Max(px.z).col = (0.0, 0.5, 1.0)
    box.edges.Max(px.z)[0].name = "rim"
    box.WriteStep(tmp_path / "box")
    back = px3.FromStep(tmp_path / "box.step")
    assert [f.name for f in back.faces if f.name] == ["top"] and back.faces(name="top")[0].col[:3] == pytest.approx((0.0, 0.5, 1.0))
    assert "rim" in {e.name for e in back.edges}


@pytest.mark.xfail(strict=True, reason="netgen's WriteStep writes no vertex names; its reader reads them")
def test_a_parts_vertex_name_comes_back_from_step(tmp_path):
    box = px3.Box((0, 0, 0), 10, 10, 10)
    box.vertices(near=(0, 0, 0)).name = "origin_corner"
    box.WriteStep(tmp_path / "box")
    assert len(px3.FromStep(tmp_path / "box.step").vertices(name="origin_corner")) == 1


def box_in_two(monkeypatch):
    monkeypatch.setattr(px.config, "occ_fuse_merge_faces", False)
    return px3.Unify([px3.Box((0, 0, 0), 10, 10, 10), px3.Box((10, 0, 0), 10, 10, 10)])


def test_the_readers_merge_the_faces_on_one_surface_on_request_or_by_the_setting(tmp_path, monkeypatch):
    part = box_in_two(monkeypatch)
    assert len(part.faces) == 10 and px.config.merge_faces_on_import is False
    part.WriteStep(tmp_path / "two.step")
    part.WriteBrep(tmp_path / "two.brep")
    part.WriteIges(tmp_path / "two.igs")
    for read, name in ((px3.FromStep, "two.step"), (px3.FromBrep, "two.brep"), (px3.FromIges, "two.igs")):
        assert len(read(tmp_path / name).faces) == 10
        merged = read(tmp_path / name, merge_faces=True)
        assert len(merged.faces) == 6 and merged.mass == pytest.approx(2000, rel=1e-9)
    assert len(px3.FromOCC(part.ToOCCShape()).faces) == 10
    assert len(px3.FromOCC(part.ToOCCShape(), merge_faces=True).faces) == 6
    assert len(px3.FromOCC(part, merge_faces=True).faces) == 6 and len(part.faces) == 10
    monkeypatch.setattr(px.config, "merge_faces_on_import", True)
    assert len(px3.FromStep(tmp_path / "two.step").faces) == 6
    assert len(px.FromStep(tmp_path / "two.step").faces) == 6
    assert len(px3.FromStep(tmp_path / "two.step", merge_faces=False).faces) == 10
    assert len(px3.FromOCC(part).faces) == 6


def test_merging_on_read_needs_the_occ_integration(monkeypatch):
    import planex._occ
    monkeypatch.setattr(planex._occ, "loaded", False)
    with pytest.raises(ImportError, match=r"^FromOCC with merge_faces=True reads and writes through OCC"):
        px.FromOCC(object(), merge_faces=True)
