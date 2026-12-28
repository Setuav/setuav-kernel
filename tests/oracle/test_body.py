"""Bodies built from Python, and the rows of places that draw them."""

import math

import numpy as np
import pytest
import setuav_kernel as kernel

HERE = np.eye(4).ravel().tolist()


def tube(diameter: float, length: float, rounding: float = 0.0) -> kernel.Part:
    round_ = kernel.Profile("circle", {"diameter": diameter})
    sections = [kernel.BodySection((x, 0.0, 0.0), (0.0, 0.0, 0.0), round_) for x in (0.0, length)]
    return kernel.build_body(
        "tube",
        "boom",
        "boom",
        HERE,
        sections,
        straight=True,
        front=kernel.BodyEnd(rounding=rounding),
        rear=kernel.BodyEnd(),
        tolerance=0.01,
    )


@pytest.mark.parametrize("tolerance", [0.5, 0.05])
def test_the_rows_of_a_tube_lie_on_it(tolerance: float) -> None:
    places, around, along, stations = kernel.rows(tube(40.0, 300.0), tolerance)
    assert places.shape == (len(along), len(around), 3)
    assert (around[0], around[-1]) == (0.0, 1.0)
    assert (along[0], along[-1]) == (0.0, 1.0)
    assert stations == (0, len(along) - 1)
    assert np.array_equal(places[:, 0], places[:, -1])
    np.testing.assert_allclose(np.hypot(places[..., 1], places[..., 2]), 20.0, atol=0.01)
    # The chord between two places next to each other is as near to it as asked.
    turn = 2.0 * math.pi * np.diff(around).max()
    assert 20.0 * (1.0 - math.cos(0.5 * turn)) <= tolerance


def test_a_rounded_end_comes_before_the_skin() -> None:
    part = tube(40.0, 300.0, rounding=6.0)
    places, _around, along, stations = kernel.rows(part, 0.05)
    assert along[-1] == 2.0
    assert stations == (0, len(along) - 1)
    np.testing.assert_allclose(np.hypot(places[0, :, 1], places[0, :, 2]), 14.0, atol=0.01)


def test_a_body_that_encloses_nothing_is_refused() -> None:
    with pytest.raises(ValueError, match="one place"):
        tube(40.0, 0.0)
