import itertools

import numpy as np
import pytest
from sympy import (
    Derivative,
    E,
    Function,
    I,
    ImmutableMatrix,
    IndexedBase,
    Integer,
)
from sympy import Matrix as SympyMatrix
from sympy import (
    MatrixSymbol,
    Rational,
    SparseMatrix,
    Subs,
    conjugate,
    exp,
    im,
    re,
    sin,
    sqrt,
    symbols,
)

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
    OperatorDerivative,
    OperatorSymbol,
    ZeroOperator,
)
from qalgebra.core.scalar_algebra import (
    KroneckerDelta,
    ScalarDerivative,
    ScalarPower,
    ScalarValue,
)
from qalgebra.core.state_algebra import BasisKet, CoherentStateKet, KetSymbol
from qalgebra.library.fock_operators import Destroy
from qalgebra.library.spin_algebra import SpinSpace
from qalgebra.pattern_matching import pattern, wc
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


def test_substitute_derivative():
    """Test the form of a derivative after a substitution"""
    x, y, z, w = symbols('x, y, z, w')
    D = OperatorDerivative

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    def B(*args):
        return OperatorSymbol('B', *args, hs=0)

    def at(vals, *args, sym=x):
        return D(A(*args), derivs={sym: 1}, vals=vals)

    dA = A(x, y).diff(x)
    dA_sq = at({x: y**2}, x, y)
    for expr, var_map, expected in [
        # values for the symbol of the derivative
        (dA, {x: 3}, at({x: 3}, x, y)),
        (dA, {x: y}, at({x: y}, x, y)),
        (dA, {x: 2 * x}, at({x: 2 * x}, x, y)),
        (dA, {x: 3, y: 2}, at({x: 3}, x, 2)),
        # values for the other symbol
        (dA, {y: 2}, A(x, 2).diff(x)),
        (dA, {y: x}, at({y: x}, x, y)),
        (dA, {y: x + z}, at({y: x + z}, x, y)),
        (dA, {x: 3, y: x}, at({x: 3, y: x}, x, y)),
        (A(x * y).diff(x), {y: 1 / x}, at({y: 1 / x}, x * y)),
        (A(x * y).diff(x), {y: 0}, ZeroOperator),
        # new symbols
        (dA, {x: z}, A(z, y).diff(z)),
        (dA, {x: ScalarValue(z)}, A(z, y).diff(z)),
        (dA, {x: y, y: x}, A(y, x).diff(y)),
        (dA, {x: y, y: 2}, A(y, 2).diff(y)),
        (dA, {x: z, y: x}, A(z, x).diff(z)),
        (dA, {x: z, y: z}, at({x: z}, x, z)),
        # a value in `vals` conflicts with yet another value
        (
            A(x, y, z).diff(x),
            {y: x, z: y},
            at({y: x, z: y}, x, y, z),
        ),
        # derivatives that are already evaluated
        (dA_sq, {x: 5}, dA_sq),
        (dA_sq, {y: 3}, at({x: 9}, x, 3)),
        (dA_sq, {y: x}, at({x: x**2, y: x}, x, y)),
        (at({y: x}, x, y), {y: 5}, at({y: x}, x, y)),
        (at({y: x}, x, y), {x: 3}, at({x: 3}, x, 3)),
        (at({y: x}, x, y), {x: z}, at({y: z}, z, y, sym=z)),
        # nested derivatives
        (dA_sq.diff(y), {y: 3}, D(dA_sq, derivs={y: 1}, vals={y: 3})),
        # compound expressions
        (dA, {A(x, y): B(x, y)}, B(x, y).diff(x)),
        (dA, {A(x, y): B(x, y), x: z}, D(B(x, y), derivs={x: 1}, vals={x: z})),
        (dA, {A(x, y): x * B(y)}, B(y)),
        (dA, {A(x, y): B(y), x: 3}, ZeroOperator),
        (dA, {dA: B(y), x: 3}, B(y)),
    ]:
        assert expr.substitute(var_map) == expected
        if isinstance(expected, D) and dA not in var_map:
            assert expr._substitute(var_map, safe=True) == expected


def test_substitute_derivative_indexed():
    """Test substitutions for the index in the symbol of a derivative"""
    t = IndexedBase('t')
    i, j, k = symbols('i, j, k', cls=IdxSym)
    D = OperatorDerivative

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    derivs = {t[i]: 1}
    dA = D(A(t[i], t[j]), derivs=derivs)
    assert dA.substitute({i: k}) == D(A(t[k], t[j]), derivs={t[k]: 1})
    assert dA.substitute({i: 1, j: 2}) == A(t[1], t[2]).diff(t[1])
    assert dA.substitute({i: j, j: i}) == D(A(t[j], t[i]), derivs={t[j]: 1})
    # the symbols must remain distinct
    expected = D(A(t[i], t[j]), derivs=derivs, vals={t[i]: t[j]})
    assert dA.substitute({i: j}) == expected
    expected = D(A(t[i], t[j]), derivs=derivs, vals={t[j]: t[i]})
    assert dA.substitute({j: i}) == expected
    expected = D(A(t[i], t[1]), derivs=derivs, vals={t[i]: t[1]})
    assert dA.substitute({i: 1, j: 1}) == expected
    # renaming a symbol can be undone
    dA_i = dA.substitute({j: i})
    dA_k = D(A(t[k], t[j]), derivs={t[k]: 1}, vals={t[j]: t[k]})
    assert dA_i.substitute({i: k}) == dA_k
    assert dA_k.substitute({k: i}) == dA_i
    dA = A(t[i], i).diff(t[i])
    assert dA.substitute({i: 1}) == A(t[1], 1).diff(t[1])


def test_substitute_derivative_explicit():
    """Test that a substitution gives the same result before and after
    replacing a symbolic function with an explicit one"""
    x, y, z, w = symbols('x, y, z, w')
    A = OperatorSymbol('A', x, y, z, hs=0)
    D = OperatorDerivative

    def make_explicit(expr):
        P = OperatorSymbol('P', hs=0)
        args = [wc(name) for name in 'abc']
        expr = expr.apply_rule(
            pattern(OperatorSymbol, 'A', *args, hs=LocalSpace(0)),
            lambda a, b, c: (a**3 * b**2 + a * b * c + b**3 * c**2 + a) * P,
        )
        return expr.expand().simplify_scalar(
            lambda c: c.val.expand() if hasattr(c, 'val') else c
        )

    evaluated = D(A, derivs={x: 1, y: 1}, vals={x: y * z, z: x})
    values = (x, y, w, 2, x + y)
    for expr in (
        A.diff(x),
        A.diff(x).diff(y),
        A.diff(x).evaluate_at({x: y + z}),
        evaluated,
        evaluated.diff(y),
        evaluated.diff(x).evaluate_at({y: x}),
        x * A.diff(x).diff(y) + evaluated,
    ):
        assert len(expr.free_symbols) > 1
        explicit = make_explicit(expr)
        for vals in itertools.product(values, repeat=3):
            var_map = dict(zip((x, y, z), vals))
            result = make_explicit(expr.substitute(var_map))
            expected = make_explicit(explicit.substitute(var_map))
            assert result == expected, (expr, var_map)


def test_substitute_derivative_compound_sympy():
    """Test substituting a compound SymPy expression in a derivative"""
    x, y, z, w, xi = symbols('x, y, z, w, xi')
    f, g = symbols('f, g', cls=Function)
    D = OperatorDerivative

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    dA = A(x, f(y)).diff(x)
    result = dA.substitute({f(y): x})
    assert result == D(A(x, xi), derivs={x: 1}, vals={xi: x})
    assert result.free_symbols == {x}
    assert result.substitute({x: 3}) == D(A(x, 3), derivs={x: 1}, vals={x: 3})
    # a new symbol is only used if necessary, and must be unique
    assert dA.substitute({f(y): z}) == A(x, z).diff(x)
    assert dA.substitute({f(z): x}) == dA
    result = A(x, xi, 2).diff(x).substitute({Integer(2): x})
    xi0 = symbols('xi0')
    assert result == D(A(x, xi, xi0), derivs={x: 1}, vals={xi0: x})
    # the documented exceptions
    assert A(x, x**2).diff(x).substitute({x**2: x}) == A(x, x).diff(x)
    assert dA.substitute({A(x, f(y)): A(x, x)}) == A(x, x).diff(x)

    # the result must be the same before and after writing out the derivative
    def make_explicit(expr):
        P = OperatorSymbol('P', hs=0)
        args = [wc(name) for name in 'abcd']
        return expr.apply_rule(
            pattern(OperatorSymbol, 'A', *args, hs=LocalSpace(0)),
            lambda a, b, c, d: (a**3 * b**2 * d + a * b * c**2 + d * b) * P,
        ).expand()

    values = (x, y, 2, x + w)
    expr = A(x, f(y), y, g(y, w)).diff(x)
    explicit = make_explicit(expr)
    assert not isinstance(explicit, D)
    for vals in itertools.product(values, repeat=4):
        var_map = dict(zip((x, y, f(y), g(y, w)), vals))
        result = make_explicit(expr.substitute(var_map))
        expected = explicit.substitute(var_map)
        diff = (result - expected).expand().simplify_scalar()
        assert diff == ZeroOperator, var_map


def test_substitute_scalar_expression():
    """Test substituting a scalar expression for a symbol in a SymPy scalar"""
    x, y, z = symbols('x, y, z')
    i = IdxSym('i')
    A = OperatorSymbol('A', hs=0)
    bra = KetSymbol('a', hs=0).dag()
    p = bra * KetSymbol('b', hs=0)
    q = bra * KetSymbol('c', hs=0)

    # no occurrence of the symbol
    for expr in (
        x * A,
        ScalarValue(exp(x)),
        CoherentStateKet(x, hs=0),
        Sum(i, 0, 2)(IndexedBase('alpha')[i] * A),
        Matrix([[x, A]]),
        exp(x),
        SympyMatrix([[x]]),
    ):
        assert substitute(expr, {y: p}) == expr

    assert (x * A).substitute({x: p}) == p * A
    assert (x * A).substitute({x: p, y: q}) == p * A
    assert (x * y * A).substitute({x: p, y: 3}) == 3 * p * A
    assert (x * y * A).substitute({x: p, y: x}) == x * p * A
    assert (x * y * A).substitute({x: y, y: p}) == y * p * A
    for expr, expected in (
        (2 * x**2 + 1, 2 * p**2 + 1),
        (x - y, p - q),
        (x / (1 + y), p / (1 + q)),
        (sqrt(x * y), (p * q) ** Rational(1, 2)),
        (x**z, p**z),
        (x**y, p**q),
        (2**x, ScalarPower.create(2, p)),
        (exp(x), ScalarPower.create(E, p)),
        (x * exp(2 * x + y), p * ScalarPower.create(E, 2 * p + q)),
        (sin(z) * x, sin(z) * p),
        (x * conjugate(x), p * p.dag()),
        (re(x), p.real),
        (im(x), p.imag),
    ):
        vals = {x: p, y: q}
        assert substitute(expr, vals) == expected
        assert ScalarValue(expr).substitute(vals) == expected
        assert (expr * A).substitute(vals) == expected * A
    assert ScalarValue(x * y * z).substitute({x * y: p}) == z * p
    assert ScalarValue(x + exp(x * y)).substitute({x: p, y: 0}) == p + 1
    assert CoherentStateKet(2 * x, hs=0).substitute(
        {x: p}
    ) == CoherentStateKet(2 * p, hs=0)
    hs = LocalSpace(1)
    for kwargs in ({}, {'max_terms': 2}):
        ket = CoherentStateKet(x, hs=hs).to_fock_representation(**kwargs)
        for val in (p, 2 * p, p + y):
            assert ket.substitute({x: val}) == (
                CoherentStateKet(val, hs=hs).to_fock_representation(**kwargs)
            )
    assert Sum(i, 0, 2)(x * i * A).substitute({x: p}) == (
        Sum(i, 0, 2)(i * p * A)
    )

    for expr in (sin(x), Function('f')(x), 1 + sin(x * y)):
        with pytest.raises(ValueError, match='Cannot substitute'):
            substitute(expr, {x: p})
        with pytest.raises(ValueError, match='Cannot substitute'):
            (expr * A).substitute({x: p})
    with pytest.raises(ValueError, match='Cannot substitute'):
        substitute(SympyMatrix([[x]]), {x: p})
    with pytest.raises(ValueError, match='Cannot substitute'):
        ScalarValue(1 + x).substitute({x: A})


def test_series_expand_about_scalar_expression():
    """Test the series expansion about a scalar expression"""
    x, y = symbols('x, y')
    A = OperatorSymbol('A', hs=0)
    p = KetSymbol('a', hs=0).dag() * KetSymbol('b', hs=0)
    i = IdxSym('i')
    for x0 in (
        p,
        2 * p,
        1 + p,
        p**2,
        p * p.dag(),
        p ** Rational(1, 2),
        ScalarDerivative(p, derivs={y: 1}),
    ):
        assert ScalarValue(x**2).series_expand(x, x0, 2) == (x0**2, 2 * x0, 1)
        assert ScalarValue(y).series_expand(x, x0, 1) == (y, 0)
        assert (x**2 * A).series_expand(x, x0, 2) == (x0**2 * A, 2 * x0 * A, A)
    s = Sum(i, 0, 2)(i * p)
    assert ScalarValue(x**2 + y).series_expand(x, s, 0) == (s**2 + y,)
    assert ScalarValue(x + y).series_expand(x, s, 1) == (s + y, 1)
    assert ScalarValue(exp(y)).series_expand(x, p, 1) == (exp(y), 0)
    exp_p = ScalarPower.create(E, p)
    assert ScalarValue(exp(x)).series_expand(x, p, 1) == (exp_p, exp_p)
    with pytest.raises(ValueError, match='Cannot substitute'):
        ScalarValue(sin(x)).series_expand(x, p, 1)
