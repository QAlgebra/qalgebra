from itertools import permutations

import pytest

from qalgebra import (
    Commutator,
    Create,
    Destroy,
    FullSpace,
    IdxSym,
    LocalSpace,
    OperatorSymbol,
    StrLabel,
    SuperOperatorSymbol,
    TrivialSpace,
    ZeroOperator,
    symbols,
)


def test_operator_times_order():
    A1 = OperatorSymbol("A", hs=1)
    B1 = OperatorSymbol("B", hs=1)
    A2 = OperatorSymbol("A", hs=2)
    A3 = OperatorSymbol("A", hs=3)
    B4 = OperatorSymbol("B", hs=4)
    B1_m = OperatorSymbol("B", hs=LocalSpace(1, order_index=2))
    B2_m = OperatorSymbol("B", hs=LocalSpace(2, order_index=1))

    assert A1 * A2 == A2 * A1
    assert A1 * B1 != B1 * A1
    assert (A2 * A1).operands == (A1, A2)
    assert (B2_m * B1_m).operands == (B2_m, B1_m)
    assert ((B4 + A3) * (A2 + A1)).operands == (A1 + A2, A3 + B4)


def test_indexed_hs_not_disjoint():
    i, j = symbols('i, j', cls=IdxSym)
    hs_i = LocalSpace(StrLabel(i))
    hs_j = LocalSpace(StrLabel(j))
    assert not hs_i.isdisjoint(hs_i)
    assert not hs_i.isdisjoint(hs_j)
    expr = Create(hs=hs_j) * Destroy(hs=hs_i)
    assert expr.args == (Create(hs=hs_j), Destroy(hs=hs_i))


def test_full_space_not_disjoint():
    """Test that operators on `FullSpace` do not commute with any others"""
    A = OperatorSymbol("A", hs=FullSpace)
    B = OperatorSymbol("B", hs=1)
    assert (A * B).operands == (A, B)
    assert (B * A).operands == (B, A)
    assert Commutator.create(B, A) == -Commutator(A, B)


@pytest.mark.parametrize(
    'hs', [FullSpace, LocalSpace(1), LocalSpace(StrLabel(IdxSym('i')))]
)
def test_trivial_space_commutes(hs):
    """Test that operators in `TrivialSpace` commute with any others, without
    affecting the order of the others, for any grouping of the factors"""
    T = OperatorSymbol("T", hs=TrivialSpace)
    A = OperatorSymbol("A", hs=hs)
    B = OperatorSymbol("B", hs=FullSpace)
    assert (A * T).operands == (T * A).operands == (T, A)
    assert Commutator.create(T, A) == ZeroOperator
    assert Commutator.create(A, T) == ZeroOperator
    for a, b, c in permutations([T, A, B]):
        expected = (T, *[op for op in (a, b, c) if op is not T])
        assert ((a * b) * c).operands == expected
        assert (a * (b * c)).operands == expected


def test_trivial_space_super_operators_commute():
    """Test that superoperators in `TrivialSpace` and `FullSpace` commute"""
    S = SuperOperatorSymbol("S", hs=TrivialSpace)
    R = SuperOperatorSymbol("R", hs=FullSpace)
    assert (R * S).operands == (S * R).operands == (S, R)
