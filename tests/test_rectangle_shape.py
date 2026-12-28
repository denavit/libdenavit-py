"""Tests for the moment of inertia of rectangles with rounded corners."""
from math import pi

import pytest

from libdenavit.section import Rectangle, RectangularTube


def rounded_rectangle_I(H, B, r):
    """Moment of inertia about x, from a center strip, two side strips, and four quarter circles."""
    d = H/2 - r  # distance from the x axis to the centers of the quarter circles
    center = (B - 2*r)*H**3/12
    sides = 2*r*(H - 2*r)**3/12
    corners = pi*r**4/4 + 8*d*r**3/3 + pi*r**2*d**2
    return center + sides + corners


def test_hand_calculation():
    # H = B = 10, r = 1: 666.6667 + 85.3333 + (0.7854 + 10.6667 + 50.2655) = 813.7175
    assert rounded_rectangle_I(10, 10, 1) == pytest.approx(813.7175, abs=1e-4)
    assert Rectangle(10, 10, 1).Ix == pytest.approx(813.7175, abs=1e-4)


@pytest.mark.parametrize('H, B, r', [(10, 10, 1), (12, 8, 1.5), (8, 12, 1.5), (20, 6, 0.25), (10, 10, 0)])
def test_rounded_rectangle(H, B, r):
    shape = Rectangle(H, B, r)
    assert shape.Ix == pytest.approx(rounded_rectangle_I(H, B, r))
    assert shape.Iy == pytest.approx(rounded_rectangle_I(B, H, r))


def test_circle_limit():
    # A square with r = H/2 is a circle
    assert Rectangle(10, 10, 5).Ix == pytest.approx(pi*10**4/64)


def test_rectangular_tube():
    # H = 12, B = 8, t = 0.5, ro = 1, so ri = 0.5
    tube = RectangularTube(12, 8, 0.5, 1)
    assert tube.I('x') == pytest.approx(rounded_rectangle_I(12, 8, 1) - rounded_rectangle_I(11, 7, 0.5))
    assert tube.I('y') == pytest.approx(rounded_rectangle_I(8, 12, 1) - rounded_rectangle_I(7, 11, 0.5))
