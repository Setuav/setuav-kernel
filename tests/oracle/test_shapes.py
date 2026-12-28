"""Curves and surfaces of the kernel are those of OpenNURBS."""

import itertools
import math

import numpy as np
import pytest
import setuav_kernel as kernel
import shapes

DEGREES = [(1, 1), (2, 3), (3, 3), (5, 2), (4, 5)]


def xyz(point):
    return np.array([point.X, point.Y, point.Z])


def near(place, other, off):
    """Whether two places may be one, each of them off by `off` at most."""
    return math.dist(place, other) <= 2 * off


@pytest.mark.parametrize("rational", [False, True])
@pytest.mark.parametrize("degree", range(1, 6))
def test_curve(degree, rational):
    random = np.random.default_rng(degree)
    curve = shapes.curve(random, degree, 5, rational)
    rhino = shapes.rhino_curve(curve)
    assert rhino.IsValid
    off = shapes.off(curve.points, curve.weights, curve.basis)
    for t in random.uniform(0.0, 7.0, 50):
        at = curve.at(t)
        place, first, second = (xyz(p) for p in rhino.DerivativeAt(t, 2))
        assert near(at.place, place, off[0,])
        assert near(at.first, first, off[1,])
        assert near(at.second, second, off[2,])


@pytest.mark.parametrize("rational", [False, True])
@pytest.mark.parametrize("degrees", DEGREES)
def test_surface(degrees, rational):
    random = np.random.default_rng(degrees)
    surface = shapes.surface(random, degrees, (4, 3), rational)
    rhino = shapes.rhino_surface(surface)
    assert rhino.IsValid
    off = shapes.surface_off(surface)
    for u, v in random.uniform(0.0, 7.0, (60, 2)):
        at = surface.at(u, v)
        _, place, derivatives = rhino.Evaluate(u, v, 2)
        assert near(at.place, xyz(place), off[0, 0])
        mine = {(1, 0): at.u, (0, 1): at.v, (2, 0): at.uu, (1, 1): at.uv, (0, 2): at.vv}
        for (orders, derivative), theirs in zip(mine.items(), derivatives, strict=True):
            assert near(derivative, xyz(theirs), off[orders])
        normal = xyz(rhino.NormalAt(u, v))
        assert near(surface.normal(u, v), normal, shapes.normal_off(surface, u, v))


def test_normals_where_a_body_runs_into_a_point():
    for seed in range(5):
        body = shapes.pod(np.random.default_rng(seed))
        rhino = shapes.rhino_surface(body)
        for u, (v, inwards) in itertools.product(np.linspace(0, 1, 41), [(0.0, 1), (500.0, -1)]):
            # There S_u is 0, and a step inwards it is the step times S_uv. OpenNURBS gives these
            # derivatives as exactly as we do, its own normal is up to 16 times farther off.
            _, _, (_, along_v, _, mixed, _) = rhino.Evaluate(u, v, 2)
            across = inwards * np.cross(xyz(mixed), xyz(along_v))
            normal = across / np.linalg.norm(across)
            assert near(body.normal(u, v), normal, shapes.normal_off(body, u, v))
            assert np.dot(xyz(rhino.NormalAt(u, v)), normal) > 0


@pytest.mark.parametrize("rational", [False, True])
def test_sampling_is_the_surface(rational):
    random = np.random.default_rng(1)
    surface = shapes.surface(random, (3, 2), (4, 3), rational)
    rhino = shapes.rhino_surface(surface)
    u, v = np.linspace(0, 7, 13), np.linspace(0, 7, 9)
    places, normals = kernel.sample(surface, u, v)
    assert places.shape == normals.shape == (9, 13, 3)
    off = shapes.surface_off(surface)[0, 0]
    for j, i in itertools.product(range(9), range(13)):
        assert near(places[j, i], xyz(rhino.PointAt(u[i], v[j])), off)
        normal = xyz(rhino.NormalAt(u[i], v[j]))
        assert near(normals[j, i], normal, shapes.normal_off(surface, u[i], v[j]))


def test_mesh_stays_within_its_tolerance():
    surface = shapes.surface(np.random.default_rng(2), (3, 3), (4, 3), False)
    rhino = shapes.rhino_surface(surface)
    u, v = kernel.steps_within(surface, 0.05)
    places, normals, triangles = kernel.mesh(surface, u, v)
    assert len(places) == len(normals) == len(u) * len(v)
    assert triangles.dtype == np.int32
    assert len(triangles) == 2 * (len(u) - 1) * (len(v) - 1)
    spots = np.column_stack([np.tile(u, len(v)), np.repeat(v, len(u))])
    middles, at = places[triangles].mean(axis=1), spots[triangles].mean(axis=1)
    off = [math.dist(p, xyz(rhino.PointAt(*spot))) for p, spot in zip(middles, at, strict=True)]
    assert max(off) <= 0.05 + 2 * shapes.surface_off(surface)[0, 0]


def test_loft_runs_through_its_sections():
    random = np.random.default_rng(3)
    first = shapes.curve(random, 3, 4, False)
    at = np.array([0.0, 90.0, 260.0, 300.0, 720.0])
    sections = [
        kernel.Curve(first.basis, first.points * scale + [0, 0, z])
        for scale, z in zip([0.2, 1.0, 1.3, 1.1, 0.4], at, strict=True)
    ]
    mine = kernel.loft(sections, at, kernel.Basis.through(3, at))
    off = shapes.fit_off(mine.v, mine.points) + shapes.surface_off(mine)[0, 0]
    loft = shapes.rhino_surface(mine)
    assert loft.IsValid
    for section, z in zip(sections, at, strict=True):
        for t in np.linspace(0, 7, 20):
            assert near(xyz(loft.PointAt(t, z)), section.at(t).place, off)


def test_arrays_outlive_what_they_come_from():
    surface = shapes.surface(np.random.default_rng(4), (3, 3), (4, 3), True)
    points, knots, before = surface.points, surface.u.knots, surface.points.copy()
    del surface
    np.zeros(100_000)
    assert np.array_equal(points, before)
    assert knots[0] == 0.0
    with pytest.raises(ValueError, match="read-only"):
        points[0, 0, 0] = 1.0


def test_what_fails_says_why():
    with pytest.raises(ValueError):
        kernel.Basis(3, np.array([0.0, 1.0]))
    line = kernel.Basis(1, np.array([0.0, 0.0, 1.0, 1.0]))
    with pytest.raises(ValueError):
        kernel.Curve(line, np.zeros((3, 3)))
    with pytest.raises(ValueError):
        kernel.Surface(line, line, np.zeros((4, 1, 3)))
    with pytest.raises(ValueError):
        kernel.Line([kernel.LinePoint(0, 0)])
    with pytest.raises(ValueError):
        kernel.steps_within(kernel.Surface(line, line, np.zeros((2, 2, 3))), 0.0)
    with pytest.raises(IndexError):
        kernel.Line([kernel.LinePoint(0, 0), kernel.LinePoint(1, 0)]).before(2)


def test_line():
    points = [
        kernel.LinePoint(0, 0),
        kernel.LinePoint(100, 40, after=kernel.Arm(30, 6)),
        kernel.LinePoint(300, 0, smooth=False),
    ]
    line = kernel.Line(points)
    assert line.at(100) == 40
    assert line.before(0) is None
    assert (line.after(1).x, line.after(1).value) == (30, 6)
    curve = line.as_curve()
    rhino = shapes.rhino_curve(curve)
    assert rhino.IsValid
    off = shapes.off(curve.points, None, curve.basis)[0,]
    for t in np.linspace(*curve.basis.knots[[0, -1]], 40):
        place = rhino.PointAt(t)
        # A place that is off along the length has the value beside it.
        beside = abs(line.at(place.X + 2 * off) - line.at(place.X - 2 * off))
        assert abs(line.at(place.X) - place.Y) <= 2 * off + beside
