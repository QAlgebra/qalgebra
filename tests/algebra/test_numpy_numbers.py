"""Test that numpy numbers give the same results as Python numbers."""

import operator
import warnings

import numpy as np
import pytest
import sympy

from qalgebra import (
    KetSymbol,
    LocalSigma,
    LocalSpace,
    Matrix,
    OperatorSymbol,
    ascii,
    convert_to_qutip,
    latex,
    sqrt,
    srepr,
    unicode,
)
from qalgebra.core.scalar_algebra import One, ScalarPower, ScalarValue, Zero

NUMBERS = [-4, 0, 1, 3, 2**62, -2.5, 0.0, 0.5, 1.0, 2j, 1 + 2j]
COMPARISONS = [
    operator.eq,
    operator.ne,
    operator.lt,
    operator.le,
    operator.gt,
    operator.ge,
]
ARITHMETIC = [
    operator.add,
    operator.sub,
    operator.mul,
    operator.truediv,
    operator.floordiv,
    operator.mod,
    operator.pow,
]


def _to_numpy(number):
    """The numpy number that is equal to a Python number"""
    cls = {int: np.int64, float: np.float64, complex: np.complex128}
    return cls[type(number)](number)


def _eval(func, *args):
    """Result of `func(*args)` including its type, or the exception type"""
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        try:
            res = func(*args)
        except (ArithmeticError, TypeError, ValueError) as exc_info:
            return type(exc_info)
    val = getattr(res, 'val', res)
    return type(res), type(val), val


def test_wrapped_numpy_number():
    """Test that a ScalarValue contains a Python number"""
    for number in NUMBERS:
        scalar = ScalarValue(_to_numpy(number))
        assert scalar == number
        assert type(scalar.val) is type(number)
        assert scalar.args == (scalar.val,)
        assert hash(scalar) == hash(number)


@pytest.mark.parametrize('func', COMPARISONS + ARITHMETIC)
def test_binary_operations(func):
    """Test that the result of a binary operation does not depend on whether a
    number comes from numpy"""
    create = ScalarValue.create
    for a in NUMBERS:
        for b in NUMBERS:
            if func is operator.pow and 2**62 in (abs(a), abs(b)):
                continue  # too large
            a_np, b_np = _to_numpy(a), _to_numpy(b)
            expected = _eval(func, create(a), b)
            assert _eval(func, create(a_np), b) == expected
            assert _eval(func, create(a), b_np) == expected
            assert _eval(func, create(a_np), b_np) == expected
            # `create` converts 1.0 and 0.0 to One and Zero
            expected = _eval(func, create(a), create(b))
            assert _eval(func, create(a_np), create(b_np)) == expected
            if func in ARITHMETIC:
                # numpy determines the type of a comparison
                expected = _eval(func, a, create(b))
                assert _eval(func, a_np, create(b)) == expected
                assert _eval(func, a_np, create(b_np)) == expected


@pytest.mark.parametrize('func', COMPARISONS)
def test_comparison_type(func):
    """Test that the comparison with any numpy number gives a bool"""
    for scalar in (Zero, One, ScalarValue(3), ScalarValue(2.5)):
        for cls in (np.int32, np.int64, np.float32, np.float64):
            for number in (0, 1, 2, 3):
                res = func(scalar, cls(number))
                assert type(res) is bool
                assert res == func(scalar.val, number)


def test_root_of_negative_number():
    """Test that the root of a negative number is complex"""
    for base in (np.float64(-4), np.int64(-4), -4.0, -4):
        for exp in (np.float64(0.5), 0.5):
            for root in (
                ScalarValue.create(base) ** exp,
                base ** ScalarValue.create(exp),
                ScalarPower.create(base, exp),
            ):
                assert type(root.val) is complex
                assert abs(root.val - 2j) < 1e-14
        assert sqrt(base) == 2j or sqrt(base) == 2 * sympy.I


def test_methods_of_numpy_number():
    """Test the methods of a ScalarValue for a numpy number"""
    for number in NUMBERS:
        scalar = ScalarValue.create(_to_numpy(number))
        assert scalar.doit() == scalar
        assert scalar.expand() == scalar
        assert not scalar != scalar
        for func in (abs, complex, float, int, operator.neg):
            expected = _eval(func, ScalarValue.create(number))
            assert _eval(func, scalar) == expected


def test_expressions_with_numpy_numbers():
    """Test operators, sums of scalar expressions, and powers"""
    hs = LocalSpace(0, dimension=2)
    A = OperatorSymbol('A', hs=hs)
    B = OperatorSymbol('B', hs=hs)
    braket = KetSymbol('Psi', hs=hs).dag() * KetSymbol('Phi', hs=hs)
    for func in (
        lambda c: A * c + 3 * B,
        lambda c: c * A + 3 * B,
        lambda c: ((A + c) * (B * c + A)).expand(),
        lambda c: (A * c).doit() - B / c,
        lambda c: (A * c).dag(),
        lambda c: braket * c + 3 * braket**2 + c,
        lambda c: braket / c,
        lambda c: (braket * c + 1) ** c,
        lambda c: OperatorSymbol('A', c, hs=hs) * c,
    ):
        for number in (2, -3, 0.5, -2.5, 2j, 1 - 2j, 3 + 0j):
            with warnings.catch_warnings():
                warnings.simplefilter('error')
                res = func(_to_numpy(number))
                expected = func(number)
                assert res == expected
                assert ascii(res) == ascii(expected)


def test_invalid_numpy_exponent():
    """Test the power of an operator for a complex number from numpy"""
    A = OperatorSymbol('A', hs=0)
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        for exp in (np.complex128(2 + 1j), np.complex128(2)):
            with pytest.raises(TypeError):
                A**exp
        assert A ** np.int64(2) == A * A


def test_numpy_coefficients_to_qutip():
    """Test converting operators with numpy coefficients to QuTiP"""
    hs = LocalSpace(0, dimension=2)
    for number in (2, 0.5, 2j, 1 - 2j):
        ops = [
            LocalSigma(0, 1, hs=hs) * c + LocalSigma(1, 1, hs=hs)
            for c in (number, _to_numpy(number))
        ]
        expected, res = [convert_to_qutip(op).full() for op in ops]
        assert (res == expected).all()
        assert res[0, 1] == number


@pytest.mark.parametrize('print_func', [ascii, unicode, latex, srepr])
def test_print_numpy_numbers(print_func):
    """Test printing numbers that are not part of a ScalarValue"""
    numbers = [2, 2.5, 2.0, 1 + 2j, -0.5j, 2.5 + 0j]
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        for number in numbers:
            res = print_func(_to_numpy(number))
            assert res == print_func(number)
            matrix = Matrix([[_to_numpy(number)]])
            assert res in print_func(matrix)
        # Integers in a matrix of complex numbers
        matrix = Matrix([[1, 1 + 2j], [1.5, 0]])
        assert print_func(matrix[0, 0]) == '1'
        assert print_func(matrix[0, 1]) == print_func(1 + 2j)
        assert print_func(matrix[1, 0]) == print_func(1.5 + 0j)
        assert ascii(matrix) == '[[1, (1+2j)], [(1.5+0j), 0]]'
