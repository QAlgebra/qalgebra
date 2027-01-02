import numpy as np
import pytest
import sympy
from scipy.linalg import expm

import qalgebra.core.operator_algebra
import qalgebra.library.fock_operators
from qalgebra.convert.to_sympy_matrix import convert_to_sympy_matrix
from qalgebra.core.abstract_quantum_algebra import Sum
from qalgebra.core.exceptions import BasisNotSetError, InfiniteSumError
from qalgebra.core.hilbert_space_algebra import LocalSpace
from qalgebra.core.operator_algebra import IdentityOperator, LocalSigma
from qalgebra.core.scalar_algebra import One, ScalarValue, Zero
from qalgebra.core.state_algebra import BasisKet, CoherentStateKet, KetSymbol
from qalgebra.library.fock_operators import Destroy, Displace, Phase, Squeeze
from qalgebra.library.spin_algebra import Jminus, Jplus, Jz, SpinSpace
from qalgebra.utils.indices import FockIndex, IdxSym


def test_convert_to_sympy_matrix():
    N = 4
    Hil = LocalSpace('full', basis=range(N))

    Hil_q1 = LocalSpace('Q1', basis=range(2))
    Hil_q2 = LocalSpace('Q2', basis=range(2))

    expr = qalgebra.core.operator_algebra.IdentityOperator
    assert convert_to_sympy_matrix(expr, Hil) == sympy.eye(N)

    expr = qalgebra.core.operator_algebra.ZeroOperator
    assert convert_to_sympy_matrix(expr, Hil) == 0

    expr = qalgebra.library.fock_operators.Create(hs=Hil)
    assert convert_to_sympy_matrix(expr, Hil) == sympy.Matrix(
        [
            [0, 0, 0, 0],
            [1, 0, 0, 0],
            [0, sympy.sqrt(2), 0, 0],
            [0, 0, sympy.sqrt(3), 0],
        ]
    )

    expr = qalgebra.library.fock_operators.Destroy(hs=Hil)
    assert convert_to_sympy_matrix(expr, Hil) == sympy.Matrix(
        [
            [0, 1, 0, 0],
            [0, 0, sympy.sqrt(2), 0],
            [0, 0, 0, sympy.sqrt(3)],
            [0, 0, 0, 0],
        ]
    )

    phi = sympy.symbols('phi', real=True)
    expr = qalgebra.library.fock_operators.Phase(phi, hs=Hil)
    assert convert_to_sympy_matrix(expr, Hil) == sympy.Matrix(
        [
            [1, 0, 0, 0],
            [0, sympy.exp(sympy.I * phi), 0, 0],
            [0, 0, sympy.exp(2 * sympy.I * phi), 0],
            [0, 0, 0, sympy.exp(3 * sympy.I * phi)],
        ]
    )

    expr = qalgebra.core.operator_algebra.LocalSigma(1, 3, hs=Hil)
    assert convert_to_sympy_matrix(expr, Hil) == sympy.Matrix(
        [[0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 0, 0]]
    )

    expr = qalgebra.library.fock_operators.Create(
        hs=Hil
    ) + qalgebra.library.fock_operators.Destroy(hs=Hil)
    assert convert_to_sympy_matrix(expr, Hil) == sympy.Matrix(
        [
            [0, 1, 0, 0],
            [1, 0, sympy.sqrt(2), 0],
            [0, sympy.sqrt(2), 0, sympy.sqrt(3)],
            [0, 0, sympy.sqrt(3), 0],
        ]
    )

    expr = qalgebra.library.fock_operators.Create(
        hs=Hil
    ) * qalgebra.library.fock_operators.Destroy(hs=Hil)
    assert convert_to_sympy_matrix(expr, Hil) == sympy.Matrix(
        [[0, 0, 0, 0], [0, 1, 0, 0], [0, 0, 2, 0], [0, 0, 0, 3]]
    )

    w1, w2 = sympy.symbols('omega_1, omega_2', real=True)
    expr = w1 * (
        qalgebra.library.fock_operators.Create(hs=Hil_q1)
        * qalgebra.library.fock_operators.Destroy(hs=Hil_q1)
    ) + w2 * (
        qalgebra.library.fock_operators.Create(hs=Hil_q2)
        * qalgebra.library.fock_operators.Destroy(hs=Hil_q2)
    )
    assert convert_to_sympy_matrix(expr, expr.space) == sympy.Matrix(
        [[0, 0, 0, 0], [0, w2, 0, 0], [0, 0, w1, 0], [0, 0, 0, w1 + w2]]
    )

    J = sympy.symbols('J', real=True)
    expr = J * (
        qalgebra.library.fock_operators.Create(hs=Hil_q1)
        * qalgebra.library.fock_operators.Destroy(hs=Hil_q2)
        + qalgebra.library.fock_operators.Destroy(hs=Hil_q1)
        * qalgebra.library.fock_operators.Create(hs=Hil_q2)
    )
    assert convert_to_sympy_matrix(expr, expr.space) == sympy.Matrix(
        [[0, 0, 0, 0], [0, 0, J, 0], [0, J, 0, 0], [0, 0, 0, 0]]
    )

    expr = qalgebra.core.operator_algebra.Adjoint(
        qalgebra.library.fock_operators.Create(hs=Hil)
    )
    expr2 = qalgebra.library.fock_operators.Destroy(hs=Hil)
    assert convert_to_sympy_matrix(
        expr, expr.space
    ) == convert_to_sympy_matrix(expr2, expr2.space)


def test_convert_spin_operators_to_sympy_matrix():
    """Test the explicit matrices of the spin operators for spin 1."""
    hs = SpinSpace('s', spin=1)
    r2 = sympy.sqrt(2)
    assert convert_to_sympy_matrix(Jz(hs=hs)) == sympy.diag(-1, 0, 1)
    assert convert_to_sympy_matrix(Jplus(hs=hs)) == sympy.Matrix(
        [[0, 0, 0], [r2, 0, 0], [0, r2, 0]]
    )
    assert convert_to_sympy_matrix(Jminus(hs=hs)) == sympy.Matrix(
        [[0, r2, 0], [0, 0, r2], [0, 0, 0]]
    )


@pytest.mark.parametrize(
    'hs',
    [
        SpinSpace('s', spin='1/2'),
        SpinSpace('s', spin='1/2', basis=('down', 'up')),
        SpinSpace('s', spin=1),
        SpinSpace('s', spin='3/2'),
        SpinSpace('s', spin=2),
    ],
    ids=['1/2', 'down-up', '1', '3/2', '2'],
)
@pytest.mark.parametrize('op_cls', [Jz, Jplus, Jminus])
def test_spin_sympy_matrix_consistent_with_algebra(op_cls, hs):
    """Test that the matrices of the spin operators agree with the action of
    the operators on basis states, and with the matrices of `LocalSigma`."""
    op = op_cls(hs=hs)
    matrix = convert_to_sympy_matrix(op)
    for j, ket in enumerate(BasisKet(k, hs=hs) for k in hs.basis_labels):
        op_ket = op * ket
        for i, bra in enumerate(
            BasisKet(k, hs=hs).dag() for k in hs.basis_labels
        ):
            assert matrix[i, j] == bra * op_ket
    for label in hs.basis_labels:
        # The product is simplified to a multiple of a `LocalSigma`, or zero
        sigma = LocalSigma(label, label, hs=hs)
        product = convert_to_sympy_matrix(op * sigma, full_space=hs)
        assert matrix * convert_to_sympy_matrix(sigma) == (
            product if product != 0 else sympy.zeros(hs.dimension)
        )


def test_convert_spin_operator_in_product_space_to_sympy_matrix():
    """Test the matrix of a spin operator in a larger Hilbert space."""
    hs1 = SpinSpace(1, spin='1/2')
    hs2 = LocalSpace(2, basis=(0, 1))
    half = sympy.Rational(1, 2)
    assert convert_to_sympy_matrix(
        Jz(hs=hs1), full_space=hs1 * hs2
    ) == sympy.diag(-half, -half, half, half)


@pytest.mark.parametrize("symbolic", [False, True])
@pytest.mark.parametrize("amplitude", [1, 0.3, 0.2 + 0.1j])
def test_displace_squeeze_phase(amplitude, symbolic):
    """Test the conversion of exponentials of Fock operators.

    The result must match the definition of the respective operator, for
    numerical and for symbolic amplitudes.
    """
    N = 3
    H = LocalSpace('f', dimension=N)
    a = np.diag(np.sqrt(np.arange(1, N)), k=1)
    ad = a.T
    c = np.conj(amplitude)
    alpha = sympy.symbols('alpha')
    arg = alpha if symbolic else amplitude

    def convert(expr):
        matrix = convert_to_sympy_matrix(expr).subs({alpha: amplitude})
        return np.array(matrix.evalf(), dtype=complex)

    expected = expm(amplitude * ad - c * a)
    assert np.allclose(convert(Displace(arg, hs=H)), expected)

    expected = expm(amplitude / 2 * ad @ ad - c / 2 * a @ a)
    assert np.allclose(convert(Squeeze(arg, hs=H)), expected)

    expected = expm(1j * amplitude * ad @ a)
    assert np.allclose(convert(Phase(arg, hs=H)), expected)


@pytest.mark.parametrize("op_cls", [Displace, Squeeze])
def test_displace_squeeze_floating_point(op_cls):
    """Test `Displace` and `Squeeze` with a floating point amplitude.

    The matrix exponential is evaluated numerically, for any dimension.
    """
    for n in (3, 6, 12):
        hs = LocalSpace('f', dimension=n)
        a = np.diag(np.sqrt(np.arange(1, n)), k=1)
        for amplitude in (0.3, 0.2 + 0.1j, -2.5j, 0.3 * sympy.sqrt(2)):
            matrix = convert_to_sympy_matrix(op_cls(amplitude, hs=hs))
            assert matrix.has(sympy.Float)
            assert not matrix.has(sympy.Function)
            z = complex(amplitude)
            if op_cls is Displace:
                expected = expm(z * a.T - z.conjugate() * a)
            else:
                expected = expm(z / 2 * a.T @ a.T - z.conjugate() / 2 * a @ a)
            result = np.array(matrix.tolist(), dtype=complex)
            assert np.allclose(result, expected, rtol=0, atol=1e-13)


@pytest.mark.parametrize("op_cls", [Displace, Squeeze])
def test_displace_squeeze_precision(op_cls):
    """Test that the matrix of `Displace` and `Squeeze` is exact for an exact
    amplitude, and otherwise has the precision of the amplitude."""
    hs = LocalSpace('f', dimension=3)
    x = sympy.symbols('x', positive=True)
    exact = convert_to_sympy_matrix(op_cls(sympy.Rational(3, 10), hs=hs))
    assert not exact.has(sympy.Float)
    symbolic = convert_to_sympy_matrix(op_cls(x, hs=hs))
    assert symbolic.subs({x: sympy.Rational(3, 10)}) == exact
    precise = convert_to_sympy_matrix(op_cls(sympy.Float('0.3', 40), hs=hs))
    for entry, expected in zip(precise, exact.evalf(50)):
        assert abs(entry - expected) < sympy.Float('1e-38')
    # A floating point number in a symbolic amplitude
    mixed = convert_to_sympy_matrix(op_cls(0.5 * x, hs=hs))
    assert mixed.free_symbols == {x}


def test_scalar():
    """Test that a scalar is converted to a multiple of the identity"""
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    x = sympy.symbols('x')
    i, j = IdxSym('i'), IdxSym('j')
    indexed_sum = Sum(i, 1, 2)(ScalarValue.create(i) * x)
    nested_sum = Sum(i, 1, 2)(Sum(j, 0, 2)(ScalarValue.create(i * j)))
    for scalar, value in [
        (Zero, 0),
        (One, 1),
        (ScalarValue(0.5 - 2j), sympy.sympify(0.5 - 2j)),
        (ScalarValue(x / 3), x / 3),
        (indexed_sum, 3 * x),
        (indexed_sum + x, 4 * x),
        (nested_sum, 9),
    ]:
        assert convert_to_sympy_matrix(scalar) == sympy.Matrix([[value]])
        for space in (hs1, hs1 * hs2):
            expected = value * sympy.eye(space.dimension)
            assert convert_to_sympy_matrix(scalar, space) == expected
        # As a coefficient, or as the argument of an operator
        a = Destroy(hs=hs1)
        if scalar is not Zero:
            expected = value * convert_to_sympy_matrix(a)
            assert convert_to_sympy_matrix(scalar * a) == expected
        phase = Phase(scalar, hs=hs1)
        assert convert_to_sympy_matrix(phase) == sympy.diag(
            *[sympy.exp(sympy.I * n * value) for n in range(3)]
        )
    with pytest.raises(BasisNotSetError):
        convert_to_sympy_matrix(One, full_space=LocalSpace('3'))


def test_indexed_sum():
    """Test the conversion of an indexed sum of operators"""
    hs = LocalSpace('1', dimension=3)
    i = IdxSym('i')
    sigma = LocalSigma(FockIndex(i), FockIndex(i), hs=hs)
    number_op = Sum(i, hs)(i * sigma)
    assert convert_to_sympy_matrix(number_op) == sympy.diag(0, 1, 2)
    zero = Sum(i, 0, 1)(i * (i - 1) * sigma)
    assert convert_to_sympy_matrix(zero) == sympy.zeros(3)
    assert convert_to_sympy_matrix(zero + number_op) == sympy.diag(0, 1, 2)
    # The sum as a factor, in a product space or the trivial space
    b = Destroy(hs=LocalSpace('2', dimension=2))
    for indexed_sum, expected in [
        (Sum(i, hs)(i * sigma * b), number_op * b),
        (
            Sum(i, 1, 2)(i * (sigma + b)),
            LocalSigma(1, 1, hs=hs) + 2 * LocalSigma(2, 2, hs=hs) + 3 * b,
        ),
        (Sum(i, 1, 2)(i * IdentityOperator), 3 * IdentityOperator),
    ]:
        for op in (Destroy(hs=hs), b.dag(), Destroy(hs=hs) + b):
            product = op * indexed_sum
            assert convert_to_sympy_matrix(product, hs * b.space) == (
                convert_to_sympy_matrix(op, hs * b.space)
                * convert_to_sympy_matrix(expected, hs * b.space)
            )
    infinite = Sum(i, LocalSpace('0'))(1 / (i + 1) * Destroy(hs=hs))
    with pytest.raises(InfiniteSumError):
        convert_to_sympy_matrix(infinite)


def test_scalar_with_states():
    """Test the exception for a scalar that contains states"""
    hs = LocalSpace('1', dimension=3)
    x = sympy.symbols('x')
    braket = KetSymbol('Psi', hs=hs).dag() * KetSymbol('Phi', hs=hs)
    overlap = CoherentStateKet(1, hs=hs).dag() * CoherentStateKet(2, hs=hs)
    for scalar in (braket, overlap, x * braket, braket + x, braket**2):
        for expr in (
            scalar,
            scalar * IdentityOperator,
            scalar * Destroy(hs=hs),
            Displace(scalar, hs=hs),
            Squeeze(scalar, hs=hs),
            Phase(scalar, hs=hs),
        ):
            with pytest.raises(ValueError) as exc_info:
                convert_to_sympy_matrix(expr, full_space=hs)
            assert "Cannot convert scalar" in str(exc_info.value)
            assert "contains a state" in str(exc_info.value)
