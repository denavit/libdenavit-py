"""Tests for the SRC cross-section against hand calculations."""
from math import pi
from unittest.mock import patch

import pytest

from libdenavit.section import SRC

SHAPE = dict(H=28, B=24, d=14, bf=14, tf=1.5, tw=0.75, Fy=50, fc=4, units='US')
BARS = dict(nbH=2, nbB=2, Fylr=60, Dp=3, bar_size='#8')     # Ab = 0.79 in^2 each
NO_BARS = dict(nbH=0, nbB=0, Fylr=None, Dp=None)

# Hand calculations for the steel shape, h = 14 - 2*1.5 = 11 in
IS_X = 14*14**3/12 - (14 - 0.75)*11**3/12       # 1731.69, solid rectangle minus the two side openings
IS_Y = 2*(1.5*14**3/12) + 11*0.75**3/12         # 686.387, two flanges plus the web

# Hand calculations for the bars, at x = +/-(12 - 3) = 9 in and y = +/-(14 - 3) = 11 in
ISR_X = 4*0.79*11**2                            # 382.36
ISR_Y = 4*0.79*9**2                             # 255.96


@pytest.mark.parametrize('axis, expected', [('x', IS_X), ('X', IS_X), ('y', IS_Y), ('Y', IS_Y)])
def test_steel_shape_moment_of_inertia(axis, expected):
    assert SRC(**SHAPE, **BARS).Is(axis) == pytest.approx(expected)


@pytest.mark.parametrize('axis, expected', [('x', ISR_X), ('X', ISR_X), ('y', ISR_Y), ('Y', ISR_Y)])
def test_reinforcing_moment_of_inertia(axis, expected):
    assert SRC(**SHAPE, **BARS).Isr(axis) == pytest.approx(expected)


def test_invalid_axis():
    for bars in (BARS, NO_BARS):
        with pytest.raises(ValueError):
            SRC(**SHAPE, **bars).Isr('z')


@pytest.mark.parametrize('axis, gross, steel', [('x', 24*28**3/12, IS_X), ('y', 28*24**3/12, IS_Y)])
def test_section_with_no_bars(axis, gross, steel):
    section = SRC(**SHAPE, **NO_BARS)
    x, y = section.reinforcing_coordinates()
    assert len(x) == 0 and len(y) == 0
    assert section.Asr == 0
    assert section.Isr(axis) == 0
    assert section.Ic(axis) == pytest.approx(gross - steel)


def test_plot_with_no_bars():
    with patch('libdenavit.section.encased_composite.plt') as plt:
        SRC(**SHAPE, **NO_BARS).plot_section()
        assert plt.fill.call_count == 2     # concrete and steel shape only


def test_eps_c():
    section = SRC(**SHAPE, **BARS)
    assert section.eps_c == pytest.approx(4000**0.25/4000)      # 0.00198818
    section.eps_c = 0.002
    assert section.eps_c == 0.002

    si = SRC(**{**SHAPE, 'fc': 27.579, 'units': 'SI'}, **BARS)
    assert si.eps_c == pytest.approx((27.579*145.038)**0.25/4000)


def test_concrete04_uses_eps_c():
    section = SRC(**SHAPE, **BARS)
    with patch('libdenavit.section.encased_composite.ops') as ops:
        section.build_ops_fiber_section(1, 'ElasticPP', 'ElasticPP', 'Concrete04_no_confinement', 20, 20)
        ops.uniaxialMaterial.assert_any_call('Concrete04', 3, -4, -section.eps_c, -1.0, section.Ec)


# Hand calculations for strength: As = 11*0.75 + 2*14*1.5 = 50.25, Asr = 4*0.79 = 3.16, Ag = 28*24 = 672 in^2
# With bars:    Ac = 672 - 50.25 - 3.16 = 618.59, C1 = 0.25 + 3*53.41/672 = 0.488438
# With no bars: Ac = 672 - 50.25 = 621.75,        C1 = 0.25 + 3*50.25/672 = 0.474330
PNO = {'bars': 50*50.25 + 60*3.16 + 0.85*4*618.59,              # 4805.306 kips
       'none': 50*50.25 + 0.85*4*621.75}                        # 4626.45 kips
PNT = {'bars': 50*50.25 + 60*3.16, 'none': 50*50.25}            # 2702.1 and 2512.5 kips
C1 = {'bars': 0.4884375, 'none': 0.4743304}
SECTION = {'bars': BARS, 'none': NO_BARS}

EC = 57*4000**0.5                                               # 3604.997 ksi
IG = {'x': 24*28**3/12, 'y': 28*24**3/12}                       # 43904 and 32256 in^4
IS = {'x': IS_X, 'y': IS_Y}
ISR = {'bars': {'x': ISR_X, 'y': ISR_Y}, 'none': {'x': 0, 'y': 0}}


def hand_EIeff(case, axis):
    steel, bars = IS[axis], ISR[case][axis]
    return 29000*steel + 29000*bars + C1[case]*EC*(IG[axis] - steel - bars)


def hand_Pe(case, axis, Lc):
    return pi**2*hand_EIeff(case, axis)/Lc**2


@pytest.mark.parametrize('case', ['bars', 'none'])
def test_strength_without_length_effects(case):
    section = SRC(**SHAPE, **SECTION[case])
    assert section.Pno() == pytest.approx(PNO[case])
    assert section.p0 == pytest.approx(PNO[case])       # older name for the same strength
    assert section.Pnc() == pytest.approx(PNO[case])
    assert section.Pnt() == pytest.approx(PNT[case])


@pytest.mark.parametrize('case', ['bars', 'none'])
def test_C1(case):
    assert SRC(**SHAPE, **SECTION[case]).C1 == pytest.approx(C1[case], abs=1e-6)


def test_C1_upper_limit():
    # 16 x 16 concrete: 0.25 + 3*50.25/256 = 0.839, so the limit of 0.7 governs
    assert SRC(**{**SHAPE, 'H': 16, 'B': 16}, **NO_BARS).C1 == 0.7


@pytest.mark.parametrize('case', ['bars', 'none'])
@pytest.mark.parametrize('axis', ['x', 'y'])
def test_EIeff(case, axis):
    assert SRC(**SHAPE, **SECTION[case]).EIeff(axis) == pytest.approx(hand_EIeff(case, axis), abs=200)


@pytest.mark.parametrize('case', ['bars', 'none'])
@pytest.mark.parametrize('axis', ['x', 'y'])
@pytest.mark.parametrize('Lc, inelastic', [(240, True), (900, False)])
def test_Pnc_one_axis(case, axis, Lc, inelastic):
    Pe = hand_Pe(case, axis, Lc)
    assert (PNO[case]/Pe <= 2.25) == inelastic          # confirms which equation this length checks
    expected = PNO[case]*0.658**(PNO[case]/Pe) if inelastic else 0.877*Pe
    assert SRC(**SHAPE, **SECTION[case]).Pnc(**{'Lc' + axis: Lc}) == pytest.approx(expected, abs=0.01)


def test_Pnc_governing_axis():
    section = SRC(**SHAPE, **BARS)
    # Equal lengths: the y-axis is less stiff, so it governs
    assert section.Pnc(Lcx=240, Lcy=240) == section.Pnc(Lcy=240) < section.Pnc(Lcx=240)
    # A longer length about x makes the x-axis govern
    assert section.Pnc(Lcx=480, Lcy=240) == section.Pnc(Lcx=480) < section.Pnc(Lcy=240)


def test_Pnc_negative_length():
    with pytest.raises(ValueError):
        SRC(**SHAPE, **BARS).Pnc(Lcx=-1)
