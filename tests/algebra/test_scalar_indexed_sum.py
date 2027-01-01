import pytest
from sympy import IndexedBase

from qalgebra import (
    BraKet,
    IdxSym,
    IndexOverFockSpace,
    IndexOverRange,
    KetSymbol,
    KroneckerDelta,
    LocalSpace,
    OperatorSymbol,
    ScalarIndexedSum,
    ScalarTimes,
    ScalarValue,
    StrLabel,
    Sum,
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
