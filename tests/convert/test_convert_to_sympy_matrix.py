import numpy as np
import pytest
import sympy
from scipy.linalg import expm

import qalgebra.core.operator_algebra
import qalgebra.library.fock_operators
from qalgebra.convert.to_sympy_matrix import convert_to_sympy_matrix
from qalgebra.core.hilbert_space_algebra import LocalSpace
from qalgebra.core.operator_algebra import LocalSigma
from qalgebra.core.state_algebra import BasisKet
from qalgebra.library.fock_operators import Displace, Phase, Squeeze
from qalgebra.library.spin_algebra import Jminus, Jplus, Jz, SpinSpace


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
