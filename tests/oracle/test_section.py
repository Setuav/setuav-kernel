"""Cuts by a plane, made from Python."""

import math

import numpy as np
import pytest
import setuav_kernel as kernel
from test_body import HERE, tube


def test_a_plane_cuts_a_circle_out_of_a_tube() -> None:
    hull = kernel.Hull.of([(tube(60.0, 300.0), HERE)], tolerance=0.01, fineness=0.05)
    (outline,) = kernel.cut(hull, [100, 0, 0], [1, 0, 0], tolerance=0.01)
    assert outline.closed
    np.testing.assert_allclose(outline.places[0], outline.places[-1])
    # The tube is within 0.01 mm of a circle, and so are the lines of its outline.
    assert outline.length == pytest.approx(math.pi * 60, abs=2 * math.pi * 0.02)
    assert outline.area == pytest.approx(math.pi * 30**2, abs=math.pi * 60 * 0.02)


def test_a_plane_needs_a_normal() -> None:
    hull = kernel.Hull.of([(tube(60.0, 300.0), HERE)], tolerance=0.01, fineness=0.05)
    with pytest.raises(ValueError, match="normal"):
        kernel.cut(hull, [0, 0, 0], [0, 0, 0], tolerance=0.01)
