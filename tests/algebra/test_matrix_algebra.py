import numpy as np
import pytest
from sympy import I, im, re, symbols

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
