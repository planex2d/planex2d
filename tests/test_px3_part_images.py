# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3.Part.Mirrored: the image follows its part's rebuild"""
import warnings

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3
from planex._partbody import _OwnPart

KINDS = [px3.Part, _OwnPart]


def half(kind):
    part = kind()
    sk = part.Sketch(px.XY)
    sk.Rectangle(10, 4, id="r")
    sk.Constrain("r.Point.1", px.Fix)
    sk.Constrain("r.Line.1", px.Horizontal)
    sk.Constrain("r.Line.1", px.Distance, 10, id="length")
    sk.AutoConstrain()
    part.Pad(sk, 2)
    return part, sk


def volume(part):
    return part.Measure()["volume"]


@pytest.mark.parametrize("kind", KINDS)
def test_an_image_follows_its_part(kind):
    part, sk = half(kind)
    image = part.Mirrored(px.XY)
    assert volume(image) == pytest.approx(80)
    sk["length"] = 20
    part.Update()
    assert volume(image) == pytest.approx(160) and volume(part) == pytest.approx(160)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        image.Update()
        volume(image)


@pytest.mark.parametrize("kind", KINDS)
def test_a_part_with_its_own_image_added_rebuilds_whole(kind):
    part, sk = half(kind)
    part.Add(part.Mirrored(px.XY))
    assert volume(part) == pytest.approx(160)
    for length in (20, 6, 10):
        sk["length"] = length
        part.Update()
        assert volume(part) == pytest.approx(16 * length)
        part.Update()
        assert volume(part) == pytest.approx(16 * length)


@pytest.mark.parametrize("kind", KINDS)
def test_a_whole_of_a_part_and_its_image(kind):
    part, sk = half(kind)
    whole = kind()
    whole.Add(part)
    whole.Add(part.Mirrored(px.XY))
    sk["length"] = 20
    part.Update()
    whole.Update()
    assert volume(whole) == pytest.approx(320)


@pytest.mark.parametrize("kind", KINDS)
def test_a_failed_rebuild_leaves_part_and_image_as_they_were(kind):
    part, sk = half(kind)
    part.Add(part.Mirrored(px.XY))
    part.Pad(sk, 1, id="top")
    before = volume(part)
    with pytest.raises(Exception):
        part.Update({"top.length": 0})
    assert volume(part) == pytest.approx(before)
    sk["length"] = 20
    part.Update()
    assert volume(part) == pytest.approx(2 * before)
