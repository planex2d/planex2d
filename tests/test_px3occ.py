import pytest

pytest.importorskip("netgen.occ")
from planex import px3, px3occ


def test_the_occ_based_px3_gives_px3_s_calls():
    assert px3occ.__all__ == px3.__all__
    assert all(hasattr(px3occ, name) for name in px3.__all__)


def test_a_box_through_the_occ_based_px3():
    assert px3occ.Box((0, 0, 0), 10, 20, 5).mass == pytest.approx(1000.0, rel=1e-12)
