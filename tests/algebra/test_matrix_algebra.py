import operator
from fractions import Fraction

import numpy as np
import pytest
from sympy import Array, I, ImmutableMatrix, im, re, symbols, sympify

from qalgebra import (
    IdentityOperator,
    Matrix,
    NoConjugateMatrix,
    One,
    OperatorSymbol,
    Zero,
    ZeroOperator,
    zerosm,
)


def test_matrixis_zero():
    """Test that zero-matrices can be identified"""
    m = Matrix([[0, 0], [0, 0]])
    assert m.is_zero

    m = Matrix([[Zero, Zero], [Zero, Zero]])
    assert m.is_zero

    m = Matrix([[ZeroOperator, ZeroOperator], [ZeroOperator, ZeroOperator]])
    assert m.is_zero

    m = Matrix([[ZeroOperator, 0], [Zero, ZeroOperator]])
    assert m.is_zero

    m = Matrix([[0, 0], [1, 0]])
    assert not m.is_zero

    m = Matrix([[Zero, Zero], [One, Zero]])
    assert not m.is_zero

    A = OperatorSymbol("A", hs=0)
    m = Matrix([[ZeroOperator, ZeroOperator], [A, ZeroOperator]])
    assert not m.is_zero

    m = Matrix([[ZeroOperator, 0], [symbols('alpha'), ZeroOperator]])
    assert not m.is_zero


def test_matrix_block_structure():
    """Test identification of block structure"""
    m = Matrix(
        [
            [1, 1, 0, 0, 0, 0],
            [1, 1, 0, 0, 0, 0],
            [0, 0, 1, 0, 0, 0],
            [0, 0, 0, 1, 1, 1],
            [0, 0, 0, 1, 1, 1],
            [0, 0, 0, 1, 1, 1],
        ]
    )
    assert m.block_structure == (2, 1, 3)


def test_matrix_get_blocks():
    """Test splitting square matrices and column vectors into blocks"""
    m = Matrix(
        [
            [1, 2, 0, 0, 0, 0],
            [3, 4, 0, 0, 0, 0],
            [0, 0, 5, 0, 0, 0],
            [0, 0, 0, 1, 2, 3],
            [0, 0, 0, 4, 5, 6],
            [0, 0, 0, 7, 8, 9],
        ]
    )
    blocks = m._get_blocks((2, 1, 3))
    assert [b.matrix.tolist() for b in blocks] == [
        [[1, 2], [3, 4]],
        [[5]],
        [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
    ]
    with pytest.raises(ValueError):
        m._get_blocks((1, 2, 3))  # not block-diagonal

    v = Matrix([1, 2, 3, 4, 5, 6])
    blocks = v._get_blocks((2, 1, 3))
    assert [b.matrix.tolist() for b in blocks] == [
        [[1], [2]],
        [[3]],
        [[4], [5], [6]],
    ]

    for matrix in (m, v):
        for block_structure in [(), (2, 1), (2, 1, 4), (2, 1, 3, 1)]:
            with pytest.raises(ValueError):
                matrix._get_blocks(block_structure)

    with pytest.raises(ValueError):
        Matrix([[1, 2, 3], [4, 5, 6]])._get_blocks((1, 1))


def test_matrix_real_imag_conjugate():
    """Test getting a real and imaginary part and conjugate of a matrix"""
    a, b, c, d = symbols('a, b, c, d')

    A = OperatorSymbol('A', hs=0)

    class RealOperatorSymbol(OperatorSymbol):
        def conjugate(self):
            return self

    m = Matrix([[1 + 2j, 1], [-1j, 1j]])
    assert m.real == Matrix([[1, 1], [0, 0]])
    assert m.imag == Matrix([[2, 0], [-1, 1]])
    assert m.conjugate() == Matrix([[1 - 2j, 1], [1j, -1j]])

    m = Matrix([[a, b], [c, d]])
    assert m.real == Matrix([[re(a), re(b)], [re(c), re(d)]])
    assert m.imag == Matrix([[im(a), im(b)], [im(c), im(d)]])
    assert m.conjugate() == Matrix(
        [[a.conjugate(), b.conjugate()], [c.conjugate(), d.conjugate()]]
    )

    m = Matrix([[A, b], [c, d]])
    with pytest.raises(NoConjugateMatrix):
        m.real
    with pytest.raises(NoConjugateMatrix):
        m.imag
    with pytest.raises(NoConjugateMatrix):
        m.conjugate()

    A, B, C, D = (RealOperatorSymbol(s, hs=0) for s in ('A', 'B', 'C', 'D'))
    m = Matrix([[A, B], [C, D]])
    assert m.real == m
    assert m.imag == zerosm(m.shape) * IdentityOperator
    assert m.conjugate() == m


def test_imag_from_conjugate():
    """Test the imaginary part of entries that only define a conjugate"""

    class Entry:
        def __init__(self, val):
            self.val = val

        def conjugate(self):
            return Entry(self.val.conjugate())

        def __sub__(self, other):
            return self.val - other.val

    m = Matrix([[Entry(1 + 2 * I)]])
    assert m.imag.matrix[0, 0].expand() == 2


def test_matrix_equality():
    """Test that matrices are equal only if they have the same shape"""
    row = Matrix([[1, 1]])
    assert (row == Matrix([[1, 1]])) is True
    assert (row != Matrix([[1, 1]])) is False
    assert (row == Matrix([[1, 2]])) is False
    assert (row == Matrix([[One, 1.0]])) is True
    assert hash(row) == hash(Matrix([[One, 1.0]]))
    others = [
        Matrix([[1]]),
        Matrix([[1], [1]]),
        Matrix([[1, 1], [1, 1]]),
        Matrix([[1, 1, 1]]),
        Matrix(np.zeros((0, 2))),
    ]
    for other in others:
        assert (row == other) is False
        assert (other == row) is False
        assert (row != other) is True
        assert (row == other.matrix) is False
    assert (row == np.array([[1, 1]])) is True


@pytest.mark.parametrize(
    'element',
    [
        1,
        1.0,
        True,
        Fraction(1),
        np.int64(1),
        np.float64(1),
        One,
        One.val,
        symbols('alpha'),
        IdentityOperator,
        OperatorSymbol("A", hs=0),
        None,
        'a',
    ],
)
def test_matrix_not_equal_to_element(element):
    """Test that a matrix is never equal to a single element"""
    row = np.empty((1, 2), dtype=object)
    row[:] = element
    for array in (row, row[:, :1], row[:, :0]):
        matrix = Matrix(array)
        assert matrix == Matrix(array.copy())
        assert not (matrix == element)
        assert not (element == matrix)
        assert matrix != element
        assert element != matrix
        assert matrix not in [element]
        zero_dim = np.array(element)
        assert (matrix == zero_dim) is False
        assert not (zero_dim == matrix)


def test_matrix_list_equality():
    """Test the comparison of a matrix with nested lists"""
    row = Matrix([[1, 1]])
    for other in ([[1, 1]], [[One, 1.0]], [(1, 1)]):
        assert (row == other) is True
        assert (other == row) is True
        assert (row != other) is False
    for other in ([], [1], [1, 1], [[1]], [[1], [1]], [[1, 2]], [[1, 2], [3]]):
        assert (row == other) is False
        assert (other == row) is False
        assert (row != other) is True


def test_matrix_not_equal_to_hashable_array():
    """Test that a matrix is unequal to objects with a different hash"""
    row = Matrix([[1, 1]])
    rows = ((1, 1),)
    for other in (rows, Array(rows), ImmutableMatrix(rows)):
        assert hash(row) != hash(other)
        assert (row == other) is False
        assert (other == row) is False


@pytest.mark.parametrize('dtype', [int, float, object])
def test_matrix_array_equality(dtype):
    """Test that comparing a matrix and an array does not depend on the order
    of the operands"""
    matrix = Matrix([[1, 2], [3, 4]])
    array = np.array([[1, 2], [3, 4]], dtype=dtype)
    assert (array == matrix) is True
    assert (matrix == array) is True
    assert (array != matrix) is False
    for other in (array + 1, array[0], array[:1], array[:, :1], array[:0]):
        assert (other == matrix) is False
        assert (matrix == other) is False
        assert (other != matrix) is True


def test_matrix_array_arithmetic():
    """Test that an operation of an array and a matrix is elementwise, and
    results in a matrix, for any order of the operands"""
    A, B, C, D, X, Y = (OperatorSymbol(name, hs=0) for name in 'ABCDXY')
    matrix = Matrix([[A, B], [C, D]])
    for dtype in (int, float, complex, object):
        array = np.array([[1, 2], [3, 5]], dtype=dtype)
        for res, expected in [
            (array + matrix, [[1 + A, 2 + B], [3 + C, 5 + D]]),
            (matrix + array, [[1 + A, 2 + B], [3 + C, 5 + D]]),
            (array - matrix, [[1 - A, 2 - B], [3 - C, 5 - D]]),
            (matrix - array, [[A - 1, B - 2], [C - 3, D - 5]]),
            (array * matrix, [[A, 2 * B], [3 * C, 5 * D]]),
            (matrix * array, [[A, 2 * B], [3 * C, 5 * D]]),
        ]:
            assert isinstance(res, Matrix)
            assert res == Matrix(expected)

    # The factors do not commute
    array = np.array([[X, Y], [Y, X]])
    assert array * matrix == Matrix([[X * A, Y * B], [Y * C, X * D]])
    assert matrix * array == Matrix([[A * X, B * Y], [C * Y, D * X]])

    # Broadcasting
    row = np.array([1, 2])
    for res in (row * matrix, matrix * row):
        assert isinstance(res, Matrix)
        assert res == Matrix([[A, 2 * B], [C, 2 * D]])
    with pytest.raises(ValueError):
        np.array([1, 2, 3]) * matrix

    for func in (operator.truediv, operator.matmul, operator.pow):
        with pytest.raises(TypeError):
            func(array, matrix)


@pytest.mark.parametrize(
    'number', [np.float64(2), np.int64(2), np.complex128(2j), np.array(2)]
)
def test_matrix_numpy_scalar_arithmetic(number):
    """Test the operations of a matrix with a numpy scalar on the left"""
    A = OperatorSymbol('A', hs=0)
    matrix = Matrix([[A, 1]])
    val = number.item()
    for res, expected in [
        (number * matrix, [[val * A, val]]),
        (number + matrix, [[val + A, val + 1]]),
        (number - matrix, [[val - A, val - 1]]),
    ]:
        assert isinstance(res, Matrix)
        assert res == Matrix(expected)


def test_numpy_functions_of_matrix():
    """Test numpy functions that call a method of the matrix"""
    matrix = Matrix([[1, 2j]])
    assert np.conjugate(matrix) == matrix.conjugate()
    assert np.negative(matrix) == -matrix
    assert np.sum([matrix, matrix]) == 2 * matrix


def test_array_times_operator():
    """Test that an operation of an array and an operator results in an
    array"""
    A = OperatorSymbol('A', hs=0)
    array = np.array([1, 2])
    for res in (array * A, A * array):
        assert isinstance(res, np.ndarray)
        assert list(res) == [A, 2 * A]
    assert isinstance(array + A, np.ndarray)
    assert np.float64(2) * A == 2 * A


@pytest.mark.parametrize(
    'zero', [0, 0.0, np.float64(0), sympify(0), sympify(0.0), Zero]
)
def test_matrix_division_by_zero(zero):
    """Test the division of a matrix of operators or numbers by zero"""
    for element in (OperatorSymbol('A', hs=0), 1, symbols('x')):
        with pytest.raises(ZeroDivisionError):
            Matrix([[element, 0]]) / zero
