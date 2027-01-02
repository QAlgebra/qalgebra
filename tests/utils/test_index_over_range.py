import pytest
from sympy import I, IndexedBase, Piecewise, Rational, oo, sqrt, symbols

from qalgebra import (
    IdxSym,
    IndexOverFockSpace,
    IndexOverList,
    IndexOverRange,
    IndexValueError,
    LocalSpace,
)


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


@pytest.mark.parametrize(
    'val',
    [
        I,
        1j,
        Rational(1, 2),
        2.5,
        sqrt(2),
        oo,
        symbols('n', integer=True) + 0.5,
    ],
)
def test_index_over_list_not_an_integer(val):
    """Test that an integer index can't have a value that is known not to be an
    integer."""
    i = IdxSym('i')
    for idx in (i, i.prime):
        with pytest.raises(ValueError, match=r"IdxSym\('i', integer=None\)"):
            IndexOverList(idx, (1, val))
        with pytest.raises(IndexValueError):
            IndexOverList(idx, (symbols('x'), 1)).substitute(
                {symbols('x'): val}
            )
    i = IdxSym('i', integer=None)
    for idx in (i, i.prime):
        assert IndexOverList(idx, (1, val)).values == (1, val)


def test_index_over_list_allowed_values():
    """Test that an integer index can have any value that may be an integer."""
    x, n = symbols('x'), symbols('n', integer=True)
    values = (2, 2.0, 0.1 * 3 * 10, 2 + 0j, x, x / 2, n, IndexedBase('t')[n])
    values += (IdxSym('j'), IdxSym('j', integer=None))
    values += ('g', '+1/2')  # labels
    for i in (IdxSym('i'), IdxSym('i', integer=None)):
        assert IndexOverList(i, values).values == values


def test_index_over_list_assumptions():
    """Test that the values can't contradict any assumption of the index."""
    i = IdxSym('i', positive=True)
    assert len(IndexOverList(i, (1, 2.0, symbols('x')))) == 3
    with pytest.raises(
        ValueError, match=r"IdxSym\('i', integer=True, positive=None\)"
    ):
        IndexOverList(i, (-1, 1))
    with pytest.raises(
        ValueError, match=r"IdxSym\('i', integer=None, positive=True\)"
    ):
        IndexOverList(i, (Rational(1, 2), 1))
    for val in (2, 2.0):
        with pytest.raises(ValueError, match=r"IdxSym\('i', integer=None\)"):
            IndexOverList(IdxSym('i', integer=False), (I, val))
    i = IdxSym('i', integer=None, real=True)
    assert len(IndexOverList(i, (1, 2.5))) == 2
    with pytest.raises(ValueError, match="real=None"):
        IndexOverList(i, (1j, 1))


def test_index_over_list_substitute_index_symbol():
    """Test that the check applies to a new index symbol."""
    x = symbols('x')
    i, j = IdxSym('i'), IdxSym('j', integer=None)
    assert IndexOverList(j, (1, 2)).substitute({j: i}).index_symbol == i
    with pytest.raises(IndexValueError):
        IndexOverList(j, (I, 2)).substitute({j: i})
    r = IndexOverList(i, (x, 2)).substitute({i: j, x: I})
    assert r == IndexOverList(j, (I, 2))
