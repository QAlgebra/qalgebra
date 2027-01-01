import numpy as np
import pytest
from sympy import ImmutableMatrix
from sympy import Matrix as SympyMatrix
from sympy import SparseMatrix, symbols

from qalgebra.core.abstract_algebra import substitute
from qalgebra.core.exceptions import BasisNotSetError
from qalgebra.core.hilbert_space_algebra import LocalSpace
from qalgebra.core.matrix_algebra import Matrix
from qalgebra.core.operator_algebra import II, IdentityOperator, OperatorSymbol
from qalgebra.library.fock_operators import Destroy


@pytest.fixture
def H_JC():
    hil_a = LocalSpace('A')
    hil_b = LocalSpace('B')
    a = Destroy(hs=hil_a)
    a_dag = a.dag()
    b = Destroy(hs=hil_b)
    b_dag = b.dag()
    omega_a, omega_b, g = symbols('omega_a, omega_b, g')
    H = (
        omega_a * a_dag * a
        + omega_b * b_dag * b
        + 2 * g * (a_dag * b + b_dag * a)
    )
    return H


def test_substitute_basis(H_JC):
    """ "Test that we can assign an expression's Hilbert space a basis"""
    H = H_JC
    with pytest.raises(BasisNotSetError):
        H.space.dimension

    hs_mapping = {
        LocalSpace('A'): LocalSpace('A', basis=('g', 'e')),
        LocalSpace('B'): LocalSpace('B', dimension=10),
    }

    H2 = H.substitute(hs_mapping)
    assert H2.space.dimension == 20

    H2 = substitute(H, hs_mapping)
    assert H2.space.dimension == 20


def test_substitute_numvals(H_JC):
    """Test that we can substitute in numbers for scalar coefficients"""
    omega_a, omega_b, g = symbols('omega_a, omega_b, g')

    num_vals = {
        omega_a: 0.2,
        omega_b: 0,
        g: 1,
    }

    hil_a = LocalSpace('A')
    hil_b = LocalSpace('B')
    a = Destroy(hs=hil_a)
    a_dag = a.dag()
    b = Destroy(hs=hil_b)
    b_dag = b.dag()
    H2_expected = 0.2 * a_dag * a + 2 * (a_dag * b + b_dag * a)

    H2 = H_JC.substitute(num_vals)
    assert H2 == H2_expected

    H2 = substitute(H_JC, num_vals)
    assert H2 == H2_expected


def test_substitute_str(H_JC):
    """Test that we can substitute e.g. label strings"""
    H2 = H_JC.substitute({'A': '1', 'B': '2'})
    hs_mapping = {
        LocalSpace('A'): LocalSpace('1'),
        LocalSpace('B'): LocalSpace('2'),
    }
    assert H2 == H_JC.substitute(hs_mapping)


def test_substitute_sympy_formula(H_JC):
    """Test that we can replace sympy symbols with other sympy formulas"""
    omega_a, omega_b, g = symbols('omega_a, omega_b, g')
    Delta_a, Delta_b, delta, kappa = symbols('Delta_a, Delta_b, delta, kappa')
    hil_a = LocalSpace('A')
    hil_b = LocalSpace('B')
    a = Destroy(hs=hil_a)
    a_dag = a.dag()
    b = Destroy(hs=hil_b)
    b_dag = b.dag()
    mapping = {omega_a: Delta_a, omega_b: Delta_b, g: kappa / (2 * delta)}
    H2_expected = (
        Delta_a * a_dag * a
        + Delta_b * b_dag * b
        + (kappa / delta) * (a_dag * b + b_dag * a)
    )

    H2 = H_JC.substitute(mapping)
    assert H2 == H2_expected

    H2 = substitute(H_JC, mapping)
    assert H2 == H2_expected


def test_substitute_total_expression(H_JC):
    """Test that we can replace the entire expr with another expression"""
    C = OperatorSymbol('C', hs=H_JC.space)
    assert H_JC.substitute({H_JC: C}) == C
    assert substitute(H_JC, {H_JC: C}) == C


def test_substitute_symbol_not_in_expr(H_JC):
    """Test that we if a symbol in the mapping dict does not occur in the expr,
    we don't get an error, but leaves the expr unchanged"""
    x = symbols('x')
    assert H_JC.substitute({x: 0}) == H_JC
    assert substitute(H_JC, {x: 0}) == H_JC


def test_substitute_sub_expr(H_JC):
    """Test that we can replace non-atomic sub-expressions"""
    hil_a = LocalSpace('A')
    hil_b = LocalSpace('B')
    omega_a, omega_b, g = symbols('omega_a, omega_b, g')
    a = Destroy(hs=hil_a)
    a_dag = a.dag()
    b = Destroy(hs=hil_b)
    b_dag = b.dag()
    n_op_a = OperatorSymbol('n', hs=hil_a)
    n_op_b = OperatorSymbol('n', hs=hil_b)
    x_op = OperatorSymbol('x', hs=H_JC.space)
    mapping = {
        a_dag * a: n_op_a,
        b_dag * b: n_op_b,
        (a_dag * b + b_dag * a): x_op + x_op.dag(),
    }
    H2_expected = (
        omega_a * n_op_a + omega_b * n_op_b + 2 * g * (x_op + x_op.dag())
    )

    H2 = H_JC.substitute(mapping)
    assert H2 == H2_expected

    H2 = substitute(H_JC, mapping)
    assert H2 == H2_expected


def test_substitute_matrix(H_JC):
    """Test that we can substitute in a Matrix (element-wise)"""
    M = Matrix([[H_JC, IdentityOperator], [IdentityOperator, H_JC]])
    IM = Matrix(
        [
            [IdentityOperator, IdentityOperator],
            [IdentityOperator, IdentityOperator],
        ]
    )
    var_map = {H_JC: IdentityOperator}
    assert M.element_wise(substitute, var_map) == IM
    assert M.element_wise(substitute, var_map) == M.substitute(var_map)
    assert M.substitute(var_map) == M.substitute({M: IM})
    assert substitute(M, var_map) == substitute(M, {M: IM})


def test_substitute_sympy():
    """Test that the substitute function can directly modify sympy
    expressions"""
    g, kappa = symbols('g, kappa')
    assert substitute(g**2 / 2, {g**2: kappa}) == kappa / 2


def test_substitute_containers():
    """Test that the substitute function recurses into native containers"""
    A, B, C = (OperatorSymbol(name, hs=0) for name in ('A', 'B', 'C'))
    x, y = symbols('x, y')
    var_map = {A: B, x: y}
    assert substitute((A, x, C), var_map) == (B, y, C)
    assert substitute([A, x, C], var_map) == [B, y, C]
    assert substitute([], var_map) == []
    assert substitute({'a': A, 'x': x, 'n': 1}, var_map) == {
        'a': B,
        'x': y,
        'n': 1,
    }
    # only the values of a dict are substituted, not the keys
    assert substitute({A: A, x: 1}, var_map) == {A: B, x: 1}
    # nested containers, including a tuple with unhashable elements
    assert substitute((A, [x, {'a': (A, C)}]), var_map) == (
        B,
        [y, {'a': (B, C)}],
    )
    # a hashable container may itself be a key
    assert substitute([(A, C), A], {(A, C): x, A: B}) == [x, B]
    # the original container is not modified
    orig = [A, {'a': A}]
    assert substitute(orig, var_map) == [B, {'a': B}]
    assert orig == [A, {'a': A}]


@pytest.mark.parametrize('cls', [SympyMatrix, SparseMatrix, ImmutableMatrix])
def test_substitute_sympy_matrix(cls):
    """Test that the substitute function works for all SymPy matrices"""
    A, B = (OperatorSymbol(name, hs=0) for name in ('A', 'B'))
    x, y = symbols('x, y')
    M = cls([[x, 1], [0, x * y]])
    res = substitute(M, {x: 2, A: B})
    assert isinstance(res, cls)
    assert res == cls([[2, 1], [0, 2 * y]])
    assert M == cls([[x, 1], [0, x * y]])
    assert substitute(M, {A: B}) == M
    assert substitute([M, x], {x: y}) == [cls([[y, 1], [0, y**2]]), y]


def test_substitute_numpy_array():
    """Test that the substitute function recurses into numpy arrays"""
    A, B = (OperatorSymbol(name, hs=0) for name in ('A', 'B'))
    x, y = symbols('x, y')
    arr = np.array([[x, 1], [A, x * A]])
    res = substitute(arr, {x: y, A: B})
    assert isinstance(res, np.ndarray)
    assert res.dtype == object
    assert res.tolist() == [[y, 1], [B, y * B]]
    assert arr.tolist() == [[x, 1], [A, x * A]]
    res = substitute(np.array([x, 1]), {x: 2})
    assert res.dtype == object
    assert res.tolist() == [2, 1]
    for arr in (np.array([1.5, 2.0]), np.array([1, 2]), np.zeros((0, 2))):
        res = substitute(arr, {x: y})
        assert res.dtype == arr.dtype
        assert res.shape == arr.shape
        assert (res == arr).all()
    assert substitute(np.array([1, 2]), {1: x}).tolist() == [x, 2]


def test_singleton_substitute():
    """Test that calling the substitute method on a Singleton returns the
    Singleton"""
    assert II.substitute({}) is II
