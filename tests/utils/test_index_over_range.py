import pytest
from sympy import Piecewise, Rational, symbols

from qalgebra import IdxSym, IndexOverFockSpace, IndexOverRange, LocalSpace


def test_index_over_range_with_step():
    i = IdxSym('i')
    r = IndexOverRange(i, 1, 10, step=2)
    assert len(r) == 5
    assert list(r.range) == [1, 3, 5, 7, 9]
    for val in r.range:
        assert val in r
    assert 2 not in r
    assert 10 not in r


def test_index_over_range_bw():
    i = IdxSym('i')
    r = IndexOverRange(i, 10, 1, step=-2)
    assert len(r) == 5
    assert list(r.range) == [10, 8, 6, 4, 2]
    for val in r.range:
        assert val in r
    assert 5 not in r
    assert 1 not in r


@pytest.mark.parametrize('dimension', [1, 2, 3, None])
def test_index_over_fock_space_piecewise_one(dimension):
    """Test that `piecewise_one` is 1 exactly for the indices in the range."""
    i, j = IdxSym('i'), IdxSym('j')
    r = IndexOverFockSpace(i, LocalSpace(0, dimension=dimension))
    one = r.piecewise_one(j)
    for val in range(-2, 6):
        expected = 1 if val in r else 0
        assert one.subs({j: val}) == expected
        assert r.piecewise_one(val) == expected


def test_index_over_range_zero_step():
    """Test that a step of zero is not allowed."""
    with pytest.raises(ValueError, match="step must not be zero"):
        IndexOverRange(IdxSym('i'), 1, 10, step=0)


@pytest.mark.parametrize('dimension', [1, 3, None])
def test_index_over_fock_space_non_integer(dimension):
    """Test that only integers are in the range."""
    i, j = IdxSym('i'), IdxSym('j')
    x = symbols('x')
    r = IndexOverFockSpace(i, LocalSpace(0, dimension=dimension))
    for val in (0.5, Rational(1, 2)):
        assert val not in r
        assert r.piecewise_one(val) == 0
        assert r.piecewise_one(x).subs({x: val}) == 0
    assert 0.0 in r
    half = r.piecewise_one(j / 2)
    for val in range(-2, 8):
        expected = 1 if val % 2 == 0 and val // 2 in r else 0
        assert half.subs({j: val}) == expected


def test_index_over_fock_space_piecewise_one_integer():
    """Test that there is no extra condition for an integer expression."""
    i, j = IdxSym('i'), IdxSym('j')
    r = IndexOverFockSpace(i, LocalSpace(0, dimension=3))
    expected = Piecewise((1, (j >= 0) & (j <= 2)), (0, True))
    assert r.piecewise_one(j) == expected


def test_index_over_fock_space_len():
    """Test the length, and the error for an infinite range."""
    i = IdxSym('i')
    assert len(IndexOverFockSpace(i, LocalSpace(0, dimension=3))) == 3
    with pytest.raises(TypeError, match="infinite"):
        len(IndexOverFockSpace(i, LocalSpace(0)))
