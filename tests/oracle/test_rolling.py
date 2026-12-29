"""Roundings where two parts meet, made from Python."""

import numpy as np
import pytest
import setuav_kernel as kernel
from test_body import HERE, tube

ACROSS = [0, -1, 0, 150, 1, 0, 0, -100, 0, 0, 1, 0, 0, 0, 0, 1]


def test_a_tube_is_rounded_into_another() -> None:
    wide = kernel.Hull.of([(tube(60.0, 300.0), HERE)], tolerance=0.01, fineness=0.05)
    thin = kernel.Hull.of([(tube(20.0, 200.0), ACROSS)], tolerance=0.01, fineness=0.05)
    meeting = kernel.Meeting.of(thin, wide, tolerance=0.01)
    assert [seam.closed for seam in meeting.seams] == [True, True]
    for seam in meeting.seams:
        places = np.asarray(seam.places)
        np.testing.assert_allclose(np.hypot(places[:, 1], places[:, 2]), 30.0, atol=0.02)
        np.testing.assert_allclose(np.hypot(places[:, 0] - 150, places[:, 2]), 10.0, atol=0.02)

    radius = 5.0
    for rounding in meeting.rounded("joint", "thin", radius, tolerance=0.01):
        assert rounding.part.kind == "rounding"
        places, *_ = kernel.rows(rounding.part, 0.05)
        first, last = places[:, 0], places[:, -1]
        np.testing.assert_allclose(np.hypot(first[:, 1], first[:, 2]), 30.0, atol=0.03)
        np.testing.assert_allclose(np.hypot(last[:, 0] - 150, last[:, 2]), 10.0, atol=0.03)
        # It reaches as high as the centre of the ball on top of the wide tube, within its fit.
        assert np.hypot(places[..., 1], places[..., 2]).max() <= 30.0 + radius + 0.02


def test_a_radius_that_does_not_fit_is_refused() -> None:
    wide = kernel.Hull.of([(tube(60.0, 300.0), HERE)], tolerance=0.01, fineness=0.05)
    thin = kernel.Hull.of([(tube(20.0, 200.0), ACROSS)], tolerance=0.01, fineness=0.05)
    meeting = kernel.Meeting.of(thin, wide, tolerance=0.01)
    with pytest.raises(ValueError, match="radius"):
        meeting.rounded("joint", "thin", 400.0, tolerance=0.01)
