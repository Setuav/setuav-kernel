"""The same random curves and surfaces for the kernel and for OpenNURBS."""

import math

import numpy as np
import rhino3dm
import setuav_kernel as kernel


def _rounding(count):
    """The share by which `count` roundings may be off, as in src/core/rounding.h."""
    share = count * np.finfo(float).eps / 2
    return share / (1 - share)


def _steepest(basis, order):
    """The most that the derivatives of the functions add up to: differences of functions of one
    degree less, over the knots that one of these spans."""
    size = 1.0
    for degree in range(basis.degree, basis.degree - order, -1):
        lengths = basis.knots[max(degree, 1) :] - basis.knots[: -max(degree, 1)]
        size *= 2 * degree / lengths[lengths > 0].min()
    return size


def off(points, weights, *bases):
    """How far a place and its derivatives may be off, by the number of derivatives along each of
    `bases`: one for a curve, two for a surface. The counts are those of src/core/surface.cpp."""
    plain = 7 * sum(basis.degree for basis in bases) + 2
    farthest = np.linalg.norm(points, axis=-1).max()
    uneven = 1.0 if weights is None else weights.max() / weights.min()
    limits = {}
    for orders in np.ndindex(*(3 for _ in bases)):
        size = math.prod(map(_steepest, bases, orders))
        if weights is None:
            limits[orders] = _rounding(plain) * size * farthest
        elif sum(orders) == 0:
            limits[orders] = _rounding(2 * plain + 3) * farthest
        elif sum(orders) == 1:
            limits[orders] = _rounding(4 * plain + 7) * 2 * uneven * size * farthest
        elif sum(orders) == 2:
            firsts = math.prod(
                _steepest(b, 1) ** order for b, order in zip(bases, orders, strict=True)
            )
            terms = 2 * size + 4 * uneven * firsts
            limits[orders] = _rounding(6 * plain + 13) * uneven * terms * farthest
    return limits


def surface_off(surface):
    return off(surface.points, surface.weights, surface.u, surface.v)


def normal_off(surface, u, v):
    """How far a unit normal may be off: a vector that is off by e turns by 2 e over its length."""
    at, limits = surface.at(u, v), surface_off(surface)
    a, b, off_a, off_b = np.array(at.u), np.array(at.v), limits[1, 0], limits[0, 1]
    if np.linalg.norm(a) <= off_a:
        a, off_a = np.array(at.uv), limits[1, 1]
    long_a, long_b = np.linalg.norm(a), np.linalg.norm(b)
    whole = long_a * off_b + long_b * off_a + off_a * off_b + 2 * _rounding(2) * long_a * long_b
    return 2 * whole / np.linalg.norm(np.cross(a, b)) + _rounding(4)


def fit_off(along, points):
    """How far an interpolated shape may miss its places, as in tests/cpp/shapes.h."""
    count = 3 * (along.degree + 1) + 6 * along.degree
    return _rounding(count) * np.linalg.norm(points, axis=-1).max()


def knots(random, degree, inner):
    """Clamped knots with `inner` uneven ones inside, some of them double."""
    inside = np.sort(random.uniform(0.0, 7.0, inner))
    if degree > 2 and inner > 2:
        inside[1] = inside[2]
    return np.concatenate([np.zeros(degree + 1), inside, np.full(degree + 1, 7.0)])


def curve(random, degree, inner, rational):
    basis = kernel.Basis(degree, knots(random, degree, inner))
    count = len(basis)
    points = np.column_stack([np.linspace(0, 900, count), random.uniform(-80, 80, (count, 2))])
    weights = random.uniform(0.3, 3.0, count) if rational else None
    return kernel.Curve(basis, points, weights)


def surface(random, degrees, inner, rational):
    u, v = (
        kernel.Basis(degree, knots(random, degree, count))
        for degree, count in zip(degrees, inner, strict=True)
    )
    x, y = np.meshgrid(np.linspace(0, 200, len(u)), np.linspace(0, 1500, len(v)))
    points = np.stack([x, y, random.uniform(-30, 30, x.shape)], axis=-1)
    weights = random.uniform(0.3, 3.0, x.shape) if rational else None
    return kernel.Surface(u, v, points, weights)


def pod(random):
    """A closed body from a point to a point, away from the origin."""
    around, at = np.linspace(0, 1, 25), np.array([0.0, 60.0, 200.0, 420.0, 500.0])
    basis = kernel.Basis.through(3, around)
    sections = []
    for x, size in zip(at, [0.0, 35.0, 50.0, 30.0, 0.0], strict=True):
        angle = 2 * np.pi * around
        lengths = size * (1 + 0.2 * random.uniform() * np.cos(2 * angle))
        y, z = lengths * np.cos(angle), lengths * np.sin(angle)
        places = np.column_stack([np.full(25, x + 300), y - 700, z + 40])
        sections.append(kernel.interpolate(basis, around, places))
    return kernel.loft(sections, at, kernel.Basis.through(3, at))


def _point(place, weight):
    # OpenNURBS holds them multiplied by their weights.
    return rhino3dm.ControlPoint(*(float(n) for n in place * weight), float(weight))


def _set_knots(to, basis):
    # OpenNURBS leaves out the first and the last one.
    for i, knot in enumerate(basis.knots[1:-1]):
        to[i] = float(knot)


def rhino_curve(curve):
    basis, count = curve.basis, len(curve.basis)
    made = rhino3dm.NurbsCurve(3, curve.weights is not None, basis.degree + 1, count)
    _set_knots(made.Knots, basis)
    weights = np.ones(count) if curve.weights is None else curve.weights
    for i, (p, w) in enumerate(zip(curve.points, weights, strict=True)):
        made.Points[i] = _point(p, w)
    return made


def rhino_surface(surface):
    u, v = surface.u, surface.v
    rational = surface.weights is not None
    made = rhino3dm.NurbsSurface.Create(3, rational, u.degree + 1, v.degree + 1, len(u), len(v))
    _set_knots(made.KnotsU, u)
    _set_knots(made.KnotsV, v)
    weights = surface.weights if rational else np.ones((len(v), len(u)))
    for j in range(len(v)):
        for i in range(len(u)):
            made.Points.SetControlPoint(i, j, _point(surface.points[j, i], weights[j, i]))
    return made
