"""Test that equal sums are equal regardless of how they were created"""

from itertools import permutations

import pytest

from qalgebra import (
    KetPlus,
    KetSymbol,
    OperatorPlus,
    OperatorSymbol,
    ScalarPlus,
    SuperOperatorPlus,
    SuperOperatorSymbol,
)


def braket(label):
    """Scalar that is not a number"""
    return KetSymbol(label, hs=0).dag() * KetSymbol('Psi', hs=0)


SUMS = [
    (OperatorPlus, lambda label: OperatorSymbol(label, hs=0)),
    (KetPlus, lambda label: KetSymbol(label, hs=0)),
    (SuperOperatorPlus, lambda label: SuperOperatorSymbol(label, hs=0)),
    (ScalarPlus, braket),
]


@pytest.mark.parametrize('cls, symbol', SUMS)
def test_sum_with_repeated_terms(cls, symbol):
    """Test that the order of the terms in a sum accounts for the total
    coefficients of terms that occur repeatedly"""
    B, C = symbol('B'), symbol('C')
    expected = 3 * B + 2 * C
    assert isinstance(expected, cls)
    assert B + 2 * C + 2 * B == expected
    for terms in permutations([B, 2 * B, 2 * C]):
        expr = cls.create(*terms)
        assert expr == expected
        assert cls.create(*expr.operands) == expr


@pytest.mark.parametrize('cls, symbol', SUMS)
def test_sum_with_float_coefficients(cls, symbol):
    """Test that rounding errors in the total coefficient do not depend on the
    order of the terms"""
    A, B = symbol('A'), symbol('B')
    terms = [0.1 * A, 0.2 * A, 0.3 * A, B]
    expected = cls.create(*terms)
    for permuted_terms in permutations(terms):
        assert cls.create(*permuted_terms) == expected
