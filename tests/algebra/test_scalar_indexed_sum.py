import pytest
from sympy import Float, I, IndexedBase, Rational
from sympy import sqrt as sympy_sqrt

from qalgebra import (
    BasisKet,
    BraKet,
    FockLabel,
    IdxSym,
    IndexOverFockSpace,
    IndexOverList,
    IndexOverRange,
    KetSymbol,
    KroneckerDelta,
    LocalSpace,
    OperatorSymbol,
    Scalar,
    ScalarIndexedSum,
    ScalarTimes,
    ScalarValue,
    SpinIndex,
    SpinSpace,
    StrLabel,
    Sum,
    Zero,
    ZeroKet,
    symbols,
)
from qalgebra.core.algebraic_properties import indexed_sum_over_kronecker


def test_indexed_sum_over_kronecker_scalarvalue():
    """Test indexed_sum_over_kronecker for a ScalarValue.

    This is an auxiliary test to resolve a bug in test_tls_norm
    """
    i = IdxSym('i')
    ip = i.prime
    term = KroneckerDelta(i, ip) / 2
    assert isinstance(term, ScalarValue)
    hs = LocalSpace('tls', dimension=2)
    i_range = IndexOverFockSpace(i, hs)
    ip_range = IndexOverFockSpace(ip, hs)
    sum = indexed_sum_over_kronecker(
        ScalarIndexedSum,
        ops=(term,),
        kwargs=dict(ranges=(i_range, ip_range)),
    )
    assert sum == 1


def test_indexed_sum_over_scalartimes():
    """Test ScalarIndexedSum over a term that is an ScalarTimes instance"""
    i, j = symbols('i, j', cls=IdxSym)
    hs = LocalSpace(1, dimension=2)
    Psi_i = KetSymbol(StrLabel(IndexedBase('Psi')[i]), hs=hs)
    Psi_j = KetSymbol(StrLabel(IndexedBase('Psi')[j]), hs=hs)
    term = KroneckerDelta(i, j) * BraKet(Psi_i, Psi_j)
    assert isinstance(term, ScalarTimes)
    i_range = IndexOverFockSpace(i, hs)
    j_range = IndexOverFockSpace(j, hs)
    sum = ScalarIndexedSum.create(term, ranges=(i_range, j_range))
    assert sum == hs.dimension


@pytest.mark.parametrize('factor', [3, 0.5])
def test_indexed_sum_over_kronecker_native_number(factor):
    """Test sums over Kronecker deltas where a factor is a native number."""
    i, j = symbols('i, j', cls=IdxSym)
    hs = LocalSpace(1, dimension=3)

    def Psi(index):
        return KetSymbol(StrLabel(IndexedBase('Psi')[index]), hs=hs)

    def A(*index):
        return OperatorSymbol(StrLabel(IndexedBase('A')[index]), hs=hs)

    ranges = (IndexOverRange(i, 0, 2), IndexOverRange(j, 0, 2))

    # the term is the native number after eliminating the first index
    term = factor * KroneckerDelta(i, j) * BraKet(Psi(i), Psi(j))
    assert isinstance(term, ScalarTimes)
    assert ScalarIndexedSum.create(term, ranges=ranges) == 3 * factor

    # the native number is the coefficient of a sum that contains the delta
    term = factor * (KroneckerDelta(i, j) * A(i, j) + A(j, i))
    expr = term._indexed_sum_cls.create(term, ranges=ranges)
    expected = sum(
        term.substitute({i: m, j: n}) for m in range(3) for n in range(3)
    )
    assert expr.doit().expand() == expected.expand()


def test_indexed_sum_over_kronecker_expand_scalartimes():
    """Test a product of scalars where one factor is a sum of deltas."""
    i, j, k = symbols('i, j, k', cls=IdxSym)
    hs = LocalSpace(1, dimension=3)

    def braket(m, n):
        return BraKet(
            KetSymbol(StrLabel(IndexedBase('Phi')[m]), hs=hs),
            KetSymbol(StrLabel(IndexedBase('Psi')[n]), hs=hs),
        )

    term = (KroneckerDelta(i, j) + 2 * KroneckerDelta(i, k)) * braket(i, j)
    assert isinstance(term, ScalarTimes)
    expr = Sum(i, 0, 2)(term)
    assert expr == braket(j, j) + 2 * braket(k, j)


@pytest.mark.parametrize(
    'number',
    [-1, 0, 1, 2, 4, 5, Float(2.0), Rational(1, 2), sympy_sqrt(2), I],
)
@pytest.mark.parametrize(
    'range_cls, args',
    [
        (IndexOverRange, (0, 2)),
        (IndexOverRange, (0, 5, 2)),
        (IndexOverRange, (4, 0, -2)),
        (IndexOverList, ((0, 2, 2),)),
        (IndexOverList, ((Rational(1, 2), 2.0),)),
        (IndexOverFockSpace, (LocalSpace(1, dimension=3),)),
        (IndexOverFockSpace, (LocalSpace(1),)),  # infinite
    ],
)
def test_indexed_sum_over_kronecker_number(range_cls, args, number):
    """Test that a sum over the delta of the index and a number takes into
    account the range of the index."""
    # without assumptions, the delta for a non-integer does not vanish
    i = IdxSym('i', integer=None)
    index_range = range_cls(i, *args)
    term = KroneckerDelta(i, number)
    # all numbers are smaller than 10, so this is complete for infinite sums
    mappings = [mapping for (mapping, _) in zip(index_range.iter(), range(10))]
    expected = sum(term.substitute(mapping) for mapping in mappings)
    assert ScalarIndexedSum.create(term, ranges=(index_range,)) == expected


def test_indexed_sum_over_kronecker_number_outside_range():
    """Test sums where the only contribution is from an index outside of the
    range."""
    i, j = symbols('i, j', cls=IdxSym)
    assert Sum(i, 0, 2)(KroneckerDelta(i, 5)) == Zero
    assert Sum(i, 0, 2)(KroneckerDelta(i, 5) + KroneckerDelta(i, 1)) == 1
    assert Sum(i, 0, 2)(KroneckerDelta(i, 5) * KroneckerDelta(i, j)) == Zero

    def A(index):
        return OperatorSymbol(StrLabel(IndexedBase('A')[index]), hs=0)

    term = (KroneckerDelta(i, 5) + KroneckerDelta(i, 1)) * A(i)
    assert Sum(i, 0, 2)(term) == A(i).substitute({i: 1})
    assert Sum(i, (1, 1))(term) == 2 * A(i).substitute({i: 1})

    # sum over multiple indices, one of them infinite
    hs = LocalSpace(1)
    term = KroneckerDelta(j, 5) * BasisKet(FockLabel(i, hs=hs), hs=hs)
    assert Sum(i, hs)(Sum(j, 0, 2)(term)) == ZeroKet

    # the term is undefined outside of the range
    hs = LocalSpace('tls', basis=('g', 'e'))
    term = KroneckerDelta(i, 5) * BasisKet(FockLabel(i, hs=hs), hs=hs)
    assert Sum(i, hs)(term) == ZeroKet
    hs = SpinSpace('s', spin=1)
    term = KroneckerDelta(i, 5) * BasisKet(SpinIndex(i, hs=hs), hs=hs)
    assert Sum(i, -1, 1)(term) == ZeroKet


def test_indexed_sum_over_kronecker_undetermined():
    """Test sums where it is unknown whether the delta is in the range.

    The range of the index is ignored.
    """
    i = IdxSym('i')
    n = symbols('n', integer=True)
    assert Sum(i, 0, 2)(KroneckerDelta(i, n)) == 1
    assert Sum(i, (n, 1))(KroneckerDelta(i, 5)) == 1


def test_indexed_sum_over_kronecker_bare_index():
    """Test sums over the product of a delta and the index itself."""
    i, j = symbols('i, j', cls=IdxSym)
    n = symbols('n', integer=True)

    # symbolic replacement of the index
    assert Sum(i, 0, 2)(KroneckerDelta(i, j) * i) == ScalarValue(j)
    assert Sum(i, 0, 2)(KroneckerDelta(i, n) * i) == ScalarValue(n)

    # numeric replacement of the index
    for index_range in (
        IndexOverRange(i, 0, 2),
        IndexOverRange(i, 4, -1, -1),
        IndexOverList(i, (0, 1, 1)),
        IndexOverFockSpace(i, LocalSpace(1, dimension=3)),
    ):
        for number in (-1, 0, 1, 2, 5):
            for factor in (i, 2 * i, 0.5 * i, i**2, i + 1):
                term = ScalarValue(factor) * KroneckerDelta(i, number)
                expr = ScalarIndexedSum.create(term, ranges=(index_range,))
                expected = sum(
                    term.substitute(mapping) for mapping in index_range.iter()
                )
                assert isinstance(expr, Scalar)
                assert expr == expected

    # nested sums
    assert Sum(i, 0, 2)(Sum(j, 0, 2)(KroneckerDelta(i, j) * i)).doit() == 3
    assert Sum(i, 0, 2)(Sum(j, 0, 2)(KroneckerDelta(i, j) * j)).doit() == 3
    term = KroneckerDelta(i, 1) * KroneckerDelta(j, 2)
    assert Sum(i, 0, 2)(Sum(j, 0, 2)(term * j)) == 2
    assert Sum(i, 0, 2)(Sum(j, 0, 1)(term * j)) == Zero
