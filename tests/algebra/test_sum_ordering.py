"""Test that equal sums are equal regardless of how they were created"""

from itertools import permutations

import pytest
from sympy import I, symbols

from qalgebra import (
    KetPlus,
    KetSymbol,
    OperatorPlus,
    OperatorSymbol,
    ScalarPlus,
    SPost,
    SPre,
    SuperOperatorPlus,
    SuperOperatorSymbol,
)


def braket(*args):
    """Scalar that is not a number"""
    return KetSymbol(*args, hs=0).dag() * KetSymbol('Psi', hs=0)


SUMS = [
    (OperatorPlus, lambda *args: OperatorSymbol(*args, hs=0)),
    (KetPlus, lambda *args: KetSymbol(*args, hs=0)),
    (SuperOperatorPlus, lambda *args: SuperOperatorSymbol(*args, hs=0)),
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


@pytest.mark.parametrize('cls, symbol', SUMS)
def test_sum_with_symbolic_arguments(cls, symbol):
    """Test that the terms have a unique order if their arguments are both
    numbers and symbolic expressions"""
    x = symbols('x')
    terms = [symbol('A', val) for val in (-2, -x, 0, 4, 10, 3 * x)]
    expected = cls(*terms)
    for permuted_terms in permutations(terms):
        assert cls.create(*permuted_terms) == expected


def test_scalar_sum_with_symbolic_coefficients():
    """Test that the order of scalar products with symbolic coefficients does
    not depend on the order in which they are added"""
    x = symbols('x')
    term1 = (-x + I) * braket('A') * braket('B')
    term2 = -x * braket('A', x)
    assert term1 + term2 == term2 + term1


@pytest.mark.parametrize('cls, symbol', SUMS)
def test_sum_with_coefficients_adding_up_to_one(cls, symbol):
    """Test that there is no nested sum if its coefficients add up to 1"""
    x = symbols('x')
    A, B, C = symbol('A'), symbol('B'), symbol('C')
    expr = cls.create(x * (A + B), 2 * B, C, (1 - x) * (A + B))
    assert expr == A + 3 * B + C
    assert cls.create(*expr.operands) == expr


def test_adjoint_of_sum():
    """Test that the terms in the adjoint of a sum are in the correct order"""
    A, B, C = (OperatorSymbol(name, hs=0) for name in ('A', 'B', 'C'))
    expr = (SPost(A * C) + SPost(B * A)).adjoint()
    assert expr == SPost(C.dag() * A.dag()) + SPost(A.dag() * B.dag())
    expr = (A * C + B * A).adjoint()
    assert expr == C.dag() * A.dag() + A.dag() * B.dag()
