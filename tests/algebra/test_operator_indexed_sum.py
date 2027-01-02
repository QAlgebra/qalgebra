"""Test indexed sums over operators"""

import pytest
from sympy import I, IndexedBase, Rational, exp, pi, symbols

from qalgebra import (
    BasisKet,
    FockIndex,
    IdentityOperator,
    IdxSym,
    IndexOverFockSpace,
    IndexOverList,
    IndexOverRange,
    IndexValueError,
    KetSymbol,
    KroneckerDelta,
    LocalSigma,
    LocalSpace,
    OperatorDerivative,
    OperatorIndexedSum,
    OperatorPlus,
    OperatorSymbol,
    ScalarTimesOperator,
    StrLabel,
    Sum,
    ZeroOperator,
    ascii,
    latex,
    unicode,
)


def test_pull_constfactor_from_operator_sum():
    """Test that a constant in pulled from a sum of operators."""
    i = IdxSym('i')
    alpha = symbols('alpha')

    def A(i, j):
        return OperatorSymbol(StrLabel(IndexedBase('A')[i, j]), hs=0)

    term = alpha * A(i, i)
    range_i = IndexOverList(i, (1, 2))
    expr = OperatorIndexedSum.create(term, ranges=(range_i,))
    assert isinstance(expr, ScalarTimesOperator)
    assert expr.coeff == alpha
    assert isinstance(expr.term, OperatorIndexedSum)


def test_operator_kronecker_sum():
    """Test that Kronecker delta are eliminiated from indexed sums over
    operators"""
    i = IdxSym('i')
    j = IdxSym('j')
    alpha = symbols('alpha')
    delta_ij = KroneckerDelta(i, j)
    delta_0i = KroneckerDelta(0, i)
    delta_1j = KroneckerDelta(1, j)
    delta_0j = KroneckerDelta(0, j)
    delta_1i = KroneckerDelta(1, i)

    def A(i, j):
        return OperatorSymbol(StrLabel(IndexedBase('A')[i, j]), hs=0)

    term = delta_ij * A(i, j)
    sum = OperatorIndexedSum.create(
        term, ranges=(IndexOverList(i, (1, 2)), IndexOverList(j, (1, 2)))
    )
    assert sum == OperatorIndexedSum.create(
        A(i, i), ranges=(IndexOverList(i, (1, 2)),)
    )
    assert sum.doit() == (
        OperatorSymbol("A_11", hs=0) + OperatorSymbol("A_22", hs=0)
    )

    term = alpha * delta_ij * A(i, j)
    range_i = IndexOverList(i, (1, 2))
    range_j = IndexOverList(j, (1, 2))
    sum = OperatorIndexedSum.create(term, ranges=(range_i, range_j))
    assert isinstance(sum, ScalarTimesOperator)
    expected = alpha * OperatorIndexedSum.create(
        A(i, i), ranges=(IndexOverList(i, (1, 2)),)
    )
    assert sum == expected

    hs = LocalSpace('0', basis=('g', 'e'))
    i_range = IndexOverFockSpace(i, hs)
    j_range = IndexOverFockSpace(j, hs)
    sig_ij = LocalSigma(FockIndex(i), FockIndex(j), hs=hs)
    sig_0j = LocalSigma('g', FockIndex(j), hs=hs)
    sig_i1 = LocalSigma(FockIndex(i), 'e', hs=hs)

    term = delta_0i * delta_1j * sig_ij

    sum = OperatorIndexedSum.create(term, ranges=(i_range,))
    expected = delta_1j * sig_0j
    assert sum == expected

    sum = OperatorIndexedSum.create(term, ranges=(j_range,))
    expected = delta_0i * sig_i1
    assert sum == expected

    term = (delta_0i * delta_1j + delta_0j * delta_1i) * sig_ij
    sum = OperatorIndexedSum.create(term, ranges=(i_range, j_range))
    expected = LocalSigma('g', 'e', hs=hs) + LocalSigma('e', 'g', hs=hs)
    assert sum == expected


def test_rmul_scalar_times_operator():
    """Test that a scaled operator multiplies a sum via `__rmul__`"""
    i = IdxSym('i')
    hs = LocalSpace('x', dimension=3)
    ket = BasisKet(FockIndex(i), hs=hs)
    op_sum = Sum(i, 0, 2)(ket * ket.dag())
    A = OperatorSymbol('A', hs=hs)
    assert op_sum.__rmul__(2 * A) == 2 * (A * op_sum)


def _indexed_op(name, index):
    """Operator symbol with a symbolic index"""
    return OperatorSymbol(StrLabel(IndexedBase(name)[index]), hs=0)


def test_add_operator_indexed_sum():
    """Test the sum and difference of an indexed sum and another operator"""
    i, j = symbols('i, j', cls=IdxSym)
    A = OperatorSymbol('A', hs=0)
    sum_i = Sum(i, 0, 2)(_indexed_op('B', i))
    sum_j = Sum(j, 0, 2)(_indexed_op('C', j))

    for other in (A, 2 * A, sum_j, _indexed_op('B', i)):
        assert sum_i + other == OperatorPlus.create(sum_i, other)
        assert other + sum_i == sum_i + other
        assert sum_i - other == OperatorPlus.create(sum_i, -other)
        assert other - sum_i == -(sum_i - other)
        assert (sum_i + other) - other == sum_i

    assert sum_i + sum_i == 2 * sum_i
    assert sum_i - sum_i == ZeroOperator
    assert sum([sum_i, sum_j, A]) == OperatorPlus.create(sum_i, sum_j, A)


@pytest.mark.parametrize('val', [1, 1.5, 2j, symbols('x')])
def test_add_scalar_to_operator_indexed_sum(val):
    """Test that a scalar is added as a multiple of the identity"""
    i = IdxSym('i')
    op_sum = Sum(i, 0, 2)(_indexed_op('B', i))
    expected = OperatorPlus.create(op_sum, val * IdentityOperator)
    assert op_sum + val == val + op_sum == expected
    expected = OperatorPlus.create(op_sum, -val * IdentityOperator)
    assert op_sum - val == -(val - op_sum) == expected


def test_add_zero_to_operator_indexed_sum():
    """Test that adding or subtracting zero does not change the sum"""
    i = IdxSym('i')
    op_sum = Sum(i, 0, 2)(_indexed_op('B', i))
    for zero in (0, ZeroOperator):
        assert op_sum + zero == zero + op_sum == op_sum - zero == op_sum
        assert zero - op_sum == -op_sum


def test_operator_indexed_sum_in_plus():
    """Test the methods and printing of a sum that contains indexed sums"""
    i = IdxSym('i')
    j = IdxSym('j')
    x = symbols('x', real=True)
    A = OperatorSymbol('A', hs=0)
    B_i = _indexed_op('B', i)
    C_j = _indexed_op('C', j)
    expr = Sum(i, 0, 1)(exp(i * x) * B_i) - Sum(j, 0, 1)(C_j) + x * A

    assert ascii(expr) == (
        'x * A^(0) - (Sum_{j=0}^{1} C_j^(0)) '
        '+ Sum_{i=0}^{1} exp(i*x) * B_i^(0)'
    )
    assert unicode(expr) == (
        'x Â⁽⁰⁾ - (∑_{j=0}^{1} Ĉ_j^(0)) ' '+ ∑_{i=0}^{1} exp(i x) B̂_i^(0)'
    )
    assert latex(expr) == (
        r'x \hat{A}^{(0)} - \left(\sum_{j=0}^{1} \hat{C}_{j}^{(0)}\right) '
        r'+ \sum_{i=0}^{1} e^{i x} \hat{B}_{i}^{(0)}'
    )

    assert expr.expand() == expr
    assert expr.diff(x) == Sum(i, 0, 1)(i * exp(i * x) * B_i) + A
    assert expr.series_expand(x, 0, 1) == (
        Sum(i, 0, 1)(B_i) - Sum(j, 0, 1)(C_j),
        Sum(i, 0, 1)(i * B_i) + A,
    )
    assert expr.adjoint() == (
        Sum(i, 0, 1)(exp(i * x) * B_i.dag())
        - Sum(j, 0, 1)(C_j.dag())
        + x * A.dag()
    )
    B0, B1, C0, C1 = (
        OperatorSymbol(label, hs=0) for label in ('B_0', 'B_1', 'C_0', 'C_1')
    )
    assert expr.doit().expand() == B0 + exp(x) * B1 - C0 - C1 + x * A


def test_nested_operator_kronecker_sum():
    """Test the sum over multiple Kronecker deltas times an indexed sum"""
    i, j = symbols('i, j', cls=IdxSym)
    sum_j = Sum(j, 0, 2)(_indexed_op('C', j))
    delta = KroneckerDelta(i, 1) + KroneckerDelta(i, 2)
    expr = Sum(i, 0, 2)(delta * sum_j * _indexed_op('B', i))
    B1 = OperatorSymbol('B_1', hs=0)
    B2 = OperatorSymbol('B_2', hs=0)
    assert expr == sum_j * B1 + sum_j * B2


def test_indexed_sum_over_symbolic_values():
    """Test that the symbols in the list of values for an index are free
    symbols of the sum"""
    i, j, k = symbols('i, j, k', cls=IdxSym)
    x = symbols('x')

    def A(i):
        return OperatorSymbol('A', i, hs=0)

    def B(i):
        return OperatorSymbol('B', i, hs=0)

    expr = Sum(i, (j, 2 * k + x, 3))(A(i))
    assert expr.free_symbols == {j, k, x}
    assert expr.substitute({j: 1, k: 2}) == Sum(i, (1, x + 4, 3))(A(i))
    assert expr.substitute({j: i}) == Sum(i.prime, (i, 2 * k + x, 3))(
        A(i.prime)
    )

    # the values are not in the scope of the index
    expr = Sum(i, (i, 2))(A(i))
    assert expr.free_symbols == {i}
    assert expr.substitute({i: 1}) == Sum(i, (1, 2))(A(i))
    assert expr.substitute({i: k}) == Sum(i, (k, 2))(A(i))
    assert expr * B(i) == Sum(i.prime, (i, 2))(A(i.prime) * B(i))

    # products with a sum over a symbol in the values
    expr = Sum(i, (j, 3))(A(i)) * Sum(j, 0, 1)(B(j))
    assert expr.free_symbols == {j}
    assert expr.doit().expand() == ((A(j) + A(3)) * (B(0) + B(1))).expand()
    expr = Sum(j, (i, 3))(x * Sum(i, 0, 1)(A(i) * B(j)))
    assert expr.free_symbols == {i, x}
    assert expr.doit().expand() == (x * (A(0) + A(1)) * (B(i) + B(3))).expand()

    # nested sums with values that depend on the outer index
    expr = Sum(j, 1, 2)(Sum(i, (j, 2 * j))(A(i)))
    assert expr.free_symbols == set()
    assert expr.doit() == A(1) + 2 * A(2) + A(4)
    expr = Sum(j, 1, 2)(j * Sum(i, (j, 2 * j))(A(i)))
    assert expr.free_symbols == set()
    assert expr.doit() == (A(1) + A(2)) + 2 * (A(2) + A(4))


def test_doit_symbolic_values_in_label():
    """Test that a sum cannot be written out if this would put a symbol into a
    label"""
    i, j = symbols('i, j', cls=IdxSym)
    n = symbols('n')
    A_j = _indexed_op('A', j)
    A0, A1, A2 = (OperatorSymbol(f'A_{i}', hs=0) for i in range(3))
    hs = LocalSpace(1, dimension=3)

    expr = Sum(j, (n, 2))(A_j)
    for kwargs in ({}, {'indices': [j]}, {'max_terms': 2}):
        with pytest.raises(ValueError, match="the value n of the index j"):
            expr.doit(**kwargs)
    assert expr.substitute({n: 1}).doit() == A1 + A2
    with pytest.raises(ValueError, match="the value n of the index j"):
        Sum(j, (n, 2))(BasisKet(FockIndex(j), hs=hs)).doit()

    # An index symbol may be part of a label
    assert expr.substitute({n: i}).doit() == _indexed_op('A', i) + A2
    # A symbol may be part of anything but a label
    B = OperatorSymbol('B', j, hs=0)
    expr = Sum(j, (n, 2))(B * Sum(i, 0, 1)(_indexed_op('A', i)))
    expected = (B.substitute({j: n}) + B.substitute({j: 2})) * (A0 + A1)
    assert expr.doit().expand() == expected.expand()


def test_indexed_sum_diff_symbolic_values():
    """Test the derivative and the series expansion of a sum with respect to a
    symbol in the list of values for an index"""
    i, j = symbols('i, j', cls=IdxSym)
    x, y = symbols('x, y')

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    def expand(expr):
        return expr.expand().simplify_scalar()

    assert Sum(i, (x, 2))(i).diff(x) == 1
    assert Sum(i, (x, 2))(i * A()).diff(x) == A()
    ranges = (IndexOverRange(i, 1, 2), IndexOverList(j, (x**2, y, 2)))
    nested = Sum(i, 1, 2)(Sum(j, (i * x, 2))(j**2 * A(i)))
    for expr in (
        Sum(i, (x, x**2, 2))(x * i**2 * A(y)),
        OperatorIndexedSum(j * A(x * j, i), ranges=ranges),
        nested,
        x * nested,
    ):
        explicit = expand(expr.doit())
        for sym in (x, y):
            assert expand(expr.diff(sym).doit()) == explicit.diff(sym)
            adj = expr.dag()
            diff = adj.diff(sym).doit() - adj.doit().diff(sym)
            assert expand(diff) == ZeroOperator
        series = expr.series_expand(x, 1, 2)
        assert [expand(c.doit()) for c in series] == [
            expand(c) for c in explicit.series_expand(x, 1, 2)
        ]

    # Only the sum over the index with symbolic values is written out
    expr = nested.diff(x)
    assert expr == Sum(i, 1, 2)(2 * i**2 * x * A(i))

    # The values are not in the scope of any index
    ranges = (IndexOverRange(i, 1, 2), IndexOverList(j, (i * x, 2)))
    expr = OperatorIndexedSum(i * j * A(), ranges=ranges)
    assert expr.diff(x).doit() == 3 * i * A()


def test_indexed_sum_diff_symbolic_values_in_label():
    """Test that the derivative of a sum that cannot be written out is
    unevaluated"""
    j = symbols('j', cls=IdxSym)
    n = symbols('n')
    expr = Sum(j, (n, 2))(_indexed_op('A', j))
    deriv = OperatorDerivative(expr, derivs={n: 1})
    assert expr.diff(n) == deriv
    assert expr.dag().diff(n) == deriv.dag()
    assert (n * expr).diff(n) == expr + n * deriv
    assert expr.series_expand(n, 1, 1) == (
        Sum(j, (1, 2))(_indexed_op('A', j)),
        deriv.evaluate_at({n: 1}),
    )


def test_indexed_sum_index_value_error():
    """Test that the index of a sum can't take a value that contradicts its
    assumptions"""
    i, j = IdxSym('i'), IdxSym('j', integer=None)
    x = symbols('x')
    half = Rational(1, 2)
    A = OperatorSymbol('A', hs=0)
    B = OperatorSymbol('B', i, hs=0)
    with pytest.raises(IndexValueError):
        Sum(i, (I, 2))(i * A)
    with pytest.raises(IndexValueError):
        Sum(i, (x, 2))(i * A).substitute({x: I})

    expr = Sum(j, (I, 2))(j * A * B)
    with pytest.raises(IndexValueError):
        Sum(j, (I, 2))(j * A).substitute({j: i})
    # The index isn't renamed if the new symbol is already in the sum
    assert expr.substitute({j: i}) == expr
    assert Sum(i, (1, 2))(i * A).substitute({i: j}) == Sum(j, (1, 2))(j * A)

    # The index is primed, without losing its assumptions
    prod = expr * expr
    assert [r.index_symbol.is_integer for r in prod.ranges] == [None, None]
    assert prod.doit() == (3 + 4 * I) * A * B * A * B

    # The exception also applies when writing out the sum over `j`
    expr = Sum(j, (x, half))(j * Sum(i, (j, 2))(i * A))
    for func in (
        lambda: expr.doit(),
        lambda: expr.diff(x),
        lambda: expr.series_expand(x, 0, 1),
    ):
        with pytest.raises(IndexValueError, match="value 1/2 of the index i"):
            func()


@pytest.mark.parametrize('values', [(I, 2), (1j, 2), (Rational(1, 2), 1)])
def test_indexed_sum_not_an_integer(values):
    """Test that operations on a sum over values that aren't integers match
    those on the explicit sum"""
    i = IdxSym('i', integer=None)
    A = OperatorSymbol('A', hs=0)
    ket1, ket2 = (KetSymbol(s, hs=0) for s in ('k1', 'k2'))
    expr = Sum(i, values)(i * A)
    diff = expr.dag().doit() - expr.doit().dag()
    assert diff.expand().simplify_scalar() == ZeroOperator
    for term in (abs(i) ** 2, exp(2 * pi * I * i), (-1) ** (2 * i)):
        expected = sum(term.subs({i: val}) for val in values) * A
        diff = Sum(i, values)(term * A).doit() - expected
        assert diff.expand().simplify_scalar() == ZeroOperator
    kets = Sum(i, values)(i * ket1)
    diff = (kets.dag() * ket2).doit() - kets.doit().dag() * ket2
    assert diff.expand().simplify_scalar() == 0


def test_indexed_sum_over_fock_space_symbolic_label():
    """Test that a symbol in the label of a Hilbert space is also replaced in
    the index range of a sum"""
    i, j, k = symbols('i, j, k', cls=IdxSym)
    q = IndexedBase('q')

    def proj_sum(j, label):
        hs = LocalSpace(label, dimension=2)
        return Sum(j, hs)(LocalSigma(FockIndex(j), FockIndex(j), hs=hs))

    hs = LocalSpace(StrLabel(q[i]), dimension=2)
    index_range = IndexOverFockSpace(j, hs=hs)
    assert index_range.free_symbols == {q.args[0], q[i], i}
    assert index_range.substitute({i: 1}) == IndexOverFockSpace(
        j, hs=LocalSpace('q_1', dimension=2)
    )
    assert index_range.substitute({hs: LocalSpace(0)}) == IndexOverFockSpace(
        j, hs=LocalSpace(0)
    )

    expr = proj_sum(j, StrLabel(q[i]))
    assert expr.substitute({i: 1}) == proj_sum(j, 'q_1')
    assert expr.substitute({i: k}) == proj_sum(j, StrLabel(q[k]))
    assert expr.substitute({i: j}) == proj_sum(j.prime, StrLabel(q[j]))

    # the range depends on the index of another sum
    expr = Sum(i, 1, 2)(expr)
    assert expr.free_symbols == {q.args[0], q[i]}
    assert expr.doit(indices=[i]) == proj_sum(j, 'q_1') + proj_sum(j, 'q_2')
