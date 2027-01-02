"""Test that the cache of `Expression.create` does not affect the results."""

import numpy as np
import pytest
import sympy
from sympy import Float, Integer, Rational

from qalgebra import (
    BraKet,
    CoherentStateKet,
    Commutator,
    Displace,
    Expression,
    IdxSym,
    IndexOverList,
    KetSymbol,
    OperatorIndexedSum,
    OperatorSymbol,
    OperatorTimes,
    SPre,
    srepr,
    temporary_instance_cache,
)
from qalgebra.core.scalar_algebra import sqrt

A = OperatorSymbol('A', hs=0)
B = OperatorSymbol('B', hs=0)
C = OperatorSymbol('C', hs=1)
Psi = KetSymbol('Psi', hs=0)
Phi = KetSymbol('Phi', hs=0)
x = sympy.symbols('x')
i = IdxSym('i')

# All of these are equal to each other
EQUAL_NUMBERS = [
    3,
    3.0,
    3 + 0j,
    complex(3, -0.0),
    Integer(3),
    np.int64(3),
    np.float64(3),
]

CALCULATIONS = {
    'coefficient': lambda c: (c * A) / 2,
    'product': lambda c: ((c * A) * B) / 2,
    'nested': lambda c: Commutator.create(C + c * A, B) / 2,
    'sum': lambda c: ((c * A + B) * (A + c)).expand() / 2,
    'ket': lambda c: (c * Psi + Phi) / 2,
    'scalar': lambda c: sqrt(-c * BraKet.create(Psi, Phi)) / 2,
    'argument': lambda c: OperatorSymbol.create('A', c, hs=0) * B,
    'coherent state': lambda c: (
        CoherentStateKet.create(c, hs=1).to_fock_representation(max_terms=3)
    ),
    'library': lambda c: Displace.create(c, hs=1) * Displace.create(1, hs=1),
    'super-operator': lambda c: SPre.create(c * A) * (B / 2),
    'index range': lambda c: OperatorIndexedSum.create(
        OperatorSymbol('A', i, hs=0), ranges=IndexOverList(i, (c, 1))
    ),
    'derivative': lambda c: (
        OperatorSymbol('A', x, hs=0).diff(x).evaluate_at({x: c}) * B
    ),
    'substitution': lambda c: (A * B).substitute({A: c * C}) / 2,
}


def _structure(obj):
    """The nested structure of `obj`, with the exact type of every number."""
    if isinstance(obj, Expression):
        return (
            type(obj),
            _structure(obj.args),
            _structure(tuple(obj.kwargs.items())),
        )
    elif isinstance(obj, tuple):
        return tuple(_structure(val) for val in obj)
    elif isinstance(obj, IndexOverList):
        return (type(obj), _structure(obj.values))
    elif isinstance(obj, sympy.Basic):
        return sympy.srepr(obj)
    else:
        return (type(obj), repr(obj))


@pytest.mark.parametrize('name', CALCULATIONS)
def test_result_independent_of_cache(name):
    """Test that a result does not depend on what was calculated before, for
    numbers that are equal, but have a different type"""
    calculate = CALCULATIONS[name]
    expected = []
    for number in EQUAL_NUMBERS:
        with temporary_instance_cache(Expression):
            expected.append(_structure(calculate(number)))
    for numbers in (EQUAL_NUMBERS, EQUAL_NUMBERS[::-1]):
        with temporary_instance_cache(Expression):
            results = {
                id(number): _structure(calculate(number)) for number in numbers
            }
        assert [results[id(number)] for number in EQUAL_NUMBERS] == expected


@pytest.mark.parametrize('first', EQUAL_NUMBERS, ids=repr)
def test_division_of_coefficient(first):
    """Test that the coefficient of a quotient is exact for an integer, and
    floating point for a float"""
    with temporary_instance_cache(Expression):
        first * A
        assert (3 * A) / 2 == Rational(3, 2) * A
        assert (Integer(3) * A) / 2 == Rational(3, 2) * A
        assert ((3.0 * A) / 2).coeff.val == 1.5
        assert srepr((3 * A).coeff) == 'ScalarValue(3)'
        assert srepr((Integer(3) * A).coeff) == 'ScalarValue(Integer(3))'


def test_label_independent_of_cache():
    """Test that `True` and `1` are not mixed up in a label"""
    hs = type(A.space)
    with temporary_instance_cache(Expression):
        assert hs.create(1).label == '1'
        assert hs.create(True).label == 'True'
        assert hs.create(1.0).label == '1.0'


def test_equality_independent_of_number_type():
    """Test that expressions are equal, and have equal hashes, if they only
    differ in the type of a number"""
    exprs = [(number * A) * B for number in EQUAL_NUMBERS]
    for expr in exprs:
        assert expr == exprs[0]
        assert hash(expr) == hash(exprs[0])
    assert len(set(exprs)) == 1
    assert 3 * A != Float(3) * A  # SymPy: `3 != Float(3)`


def test_cached_instance():
    """Test that the cache is used for numbers of the same type"""
    with temporary_instance_cache(Expression):
        for number in EQUAL_NUMBERS:
            expr = Commutator.create(number * A, B + C)
            expr2 = OperatorTimes.create(expr, B)
            n_instances = len(Expression._instances)
            # equal numbers that are not identical objects
            number2 = type(number)(number)
            assert Commutator.create(number2 * A, B + C) is expr
            assert OperatorTimes.create(expr, B) is expr2
            assert len(Expression._instances) == n_instances
