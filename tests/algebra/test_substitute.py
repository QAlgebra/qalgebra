import numpy as np
import pytest
from sympy import (
    Derivative,
    Function,
    I,
    ImmutableMatrix,
    IndexedBase,
    Integer,
)
from sympy import Matrix as SympyMatrix
from sympy import MatrixSymbol, SparseMatrix, Subs, conjugate, sqrt, symbols

from qalgebra.core.abstract_algebra import substitute
from qalgebra.core.abstract_quantum_algebra import Sum
from qalgebra.core.exceptions import BasisNotSetError
from qalgebra.core.hilbert_space_algebra import LocalSpace
from qalgebra.core.indexed_operations import IndexedSum
from qalgebra.core.matrix_algebra import Matrix
from qalgebra.core.operator_algebra import (
    II,
    Commutator,
    IdentityOperator,
    OperatorSymbol,
)
from qalgebra.core.scalar_algebra import KroneckerDelta, ScalarValue
from qalgebra.core.state_algebra import BasisKet
from qalgebra.library.fock_operators import Destroy
from qalgebra.library.spin_algebra import SpinSpace
from qalgebra.utils.indices import (
    FockIndex,
    FockLabel,
    IdxSym,
    SpinIndex,
    StrLabel,
)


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


def test_substitute_bound_index():
    """Test that substituting a symbol does not affect the index of an indexed
    sum over the same symbol"""
    i, j, k = symbols('i, j, k', cls=IdxSym)

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    def sum_i(term):
        return Sum(i, 0, 2)(term)

    for value in (1, 2 * j, symbols('x')):
        assert sum_i(A(i)).substitute({i: value}) == sum_i(A(i))
        assert (i * sum_i(A(i))).substitute({i: value}) == value * sum_i(A(i))
    ket = BasisKet(FockIndex(i), hs=1)
    assert sum_i(ket).dag().substitute({i: 1}) == sum_i(ket).dag()
    assert sum_i(i).substitute({i: 1}) == sum_i(i)
    assert sum_i(A(i, j)).substitute({i: 1, j: 2}) == sum_i(A(i, 2))

    # the index can be renamed, unless that would change the sum
    sum_k = Sum(k, 0, 2)
    assert sum_i(A(i, j)).substitute({i: k}) == sum_k(A(k, j))
    assert (i * sum_i(A(i))).substitute({i: k}) == k * sum_k(A(k))
    assert sum_i(A(i, j)).substitute({i: j}) == sum_i(A(i, j))
    expr = sum_k(sum_i(A(i, k)))
    assert expr.substitute({i: k}) == expr

    # a sum inside the term of another sum over the same symbol
    inner = sum_i(OperatorSymbol('C', i, hs=0))
    B = OperatorSymbol('B', hs=0)
    expr = sum_i(A(i) * Commutator.create(B, inner))
    assert expr.doit([IndexedSum]) == (
        A(0) * Commutator.create(B, inner.doit())
        + A(1) * Commutator.create(B, inner.doit())
        + A(2) * Commutator.create(B, inner.doit())
    )


def test_substitute_indexed_sum_capture():
    """Test that an indexed sum does not capture the index symbols in the
    result of a substitution"""
    i, j, x = IdxSym('i'), IdxSym('j'), symbols('x')
    i_prime = i.prime

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    def sum_i(term):
        return Sum(i, 0, 2)(term)

    sum_i_prime = Sum(i_prime, 0, 2)

    expr = sum_i(A(i, j))
    assert expr.substitute({j: i}) == sum_i_prime(A(i_prime, i))
    assert expr.substitute({j: 2 * i}) == sum_i_prime(A(i_prime, 2 * i))
    assert expr.substitute({i: j, j: i}) == sum_i_prime(A(i_prime, i))
    assert expr.substitute({x: i}) == expr
    assert expr.substitute({j: i}).doit() == A(0, i) + A(1, i) + A(2, i)
    assert sum_i(A(i, j, i_prime)).substitute({j: i}) == Sum(
        i_prime.prime, 0, 2
    )(A(i_prime.prime, i, i_prime))

    B = OperatorSymbol('B', hs=0)
    C_i = OperatorSymbol('C', i, hs=0)
    C_i_prime = OperatorSymbol('C', i_prime, hs=0)
    D_i = OperatorSymbol('D', i, hs=0)
    D_i_prime = OperatorSymbol('D', i_prime, hs=0)
    expr = sum_i(A(i) * B)
    assert expr.substitute({B: C_i}) == sum_i_prime(A(i_prime) * C_i)

    # a compound expression that contains the index
    expr = sum_i(A(i, j) * C_i)
    assert expr.substitute({C_i: D_i}) == sum_i(A(i, j) * D_i)
    assert expr.substitute({C_i: D_i, j: i}) == sum_i_prime(
        A(i_prime, i) * D_i_prime
    )
    assert expr.substitute({C_i_prime: D_i}) == expr


def test_substitute_simultaneous():
    """Test that an entry does not apply to the replacement in another entry"""
    i, j, k = symbols('i, j, k', cls=IdxSym)
    x, y, z = symbols('x, y, z')
    swap = {i: j, j: i}
    swap_xy = {x: y, y: x}

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    assert A(i, j).substitute(swap) == A(j, i)
    assert A(i + 2 * j).substitute(swap) == A(j + 2 * i)
    assert ScalarValue(x + 2 * y).substitute(swap_xy) == y + 2 * x
    assert ((x + 2 * y) * A()).substitute(swap_xy) == (y + 2 * x) * A()
    expr = Matrix([[x + 2 * y, x * A(y)]])
    assert expr.substitute(swap_xy) == Matrix([[y + 2 * x, y * A(x)]])
    expr = KroneckerDelta(i, k) * A(j)
    assert expr.substitute(swap) == KroneckerDelta(j, k) * A(i)
    expr = Sum(k, [i + 2 * j, j])(A(k))
    assert expr.substitute(swap) == Sum(k, [j + 2 * i, i])(A(k))
    deriv = A(x).diff(x)
    expr = deriv.evaluate_at({x: y + 2 * z})
    assert expr.substitute({y: z, z: y}) == deriv.evaluate_at({x: z + 2 * y})

    # The order of the symbols does not matter for a chain of substitutions
    assert ScalarValue(x + 2 * y).substitute({x: y, y: 3}) == y + 6
    assert ScalarValue(x + 2 * y).substitute({y: x, x: 3}) == 3 + 2 * x
    # The replacements may be scalars
    swap_scalars = {x: ScalarValue(y), y: ScalarValue(x)}
    assert ScalarValue(x + 2 * y).substitute(swap_scalars) == y + 2 * x


def test_substitute_simultaneous_labels():
    """Test simultaneous substitutions in symbolic labels"""
    i, j = symbols('i, j', cls=IdxSym)
    swap = {i: j, j: i}
    a = IndexedBase('a')
    label = StrLabel(a[i, j])
    assert label.substitute(swap) == StrLabel(a[j, i])
    assert label.substitute({i: j, j: 1}) == StrLabel(a[j, 1])
    hs = LocalSpace(0, basis=('a', 'b', 'c'))
    spin_space = SpinSpace('s', spin=3)
    for cls, kwargs in [
        (FockIndex, {}),
        (FockLabel, {'hs': hs}),
        (SpinIndex, {'hs': spin_space}),
    ]:
        label = cls(i + 2 * j, **kwargs)
        assert label.substitute(swap) == cls(j + 2 * i, **kwargs)
    assert FockIndex(i + 2 * j).substitute({i: 1, j: 2}) == 5


def test_substitute_simultaneous_sympy():
    """Test simultaneous substitutions in SymPy objects"""
    x, y, z = symbols('x, y, z')
    swap = {x: y, y: x}
    p, q = symbols('p, q', positive=True)
    f = Function('f')
    a, b = IndexedBase('a'), IndexedBase('b')
    M, N = MatrixSymbol('M', 2, 2), MatrixSymbol('N', 2, 2)
    for expr, var_map, expected in [
        # keys that are not symbols
        (x + y + x * z, {x + y: z, x: 1}, 2 * z),
        (x + y + x * z, {x + y: x, x: 1}, x + z),
        (x**4 + x, {x**2: x, x: y}, x**2 + y),
        (f(x) + x, {f(x): x, x: 2}, x + 2),
        (x + 1, {Integer(1): x, x: y}, x + y),
        # assumptions
        (conjugate(x) * y, {x: I * y, y: x}, -I * conjugate(y) * x),
        (sqrt(p**2 * q), {p: q, q: p}, q * sqrt(p)),
        # derivatives
        (Derivative(f(x), x), swap, Derivative(f(y), y)),
        (Derivative(f(x, y), x), swap, Derivative(f(y, x), y)),
        (
            Derivative(f(x, y), x),
            {x: 3, y: x},
            Subs(Derivative(f(z, x), z), z, 3),
        ),
        # other types
        (a[x] + 2 * b[y], {a: b, b: a}, b[x] + 2 * a[y]),
        (a[x], {a: b, x: y}, b[y]),
        (M * N, {M: N, N: M}, N * M),
        (SympyMatrix([[x, y]]), swap, SympyMatrix([[y, x]])),
    ]:
        assert substitute(expr, var_map) == expected
