import pytest
from sympy import Float, Function, I, IndexedBase, Rational
from sympy import sqrt as sympy_sqrt

from qalgebra import (
    BasisKet,
    Bra,
    BraKet,
    FockIndex,
    FockLabel,
    IdxSym,
    IndexedSum,
    IndexOverFockSpace,
    IndexOverList,
    IndexOverRange,
    KetSymbol,
    KroneckerDelta,
    LocalSigma,
    LocalSpace,
    One,
    OperatorSymbol,
    Scalar,
    ScalarIndexedSum,
    ScalarPlus,
    ScalarPower,
    ScalarTimes,
    ScalarValue,
    SpinIndex,
    SpinSpace,
    SPost,
    SPre,
    StrLabel,
    Sum,
    Zero,
    ZeroKet,
    ZeroOperator,
    ZeroSuperOperator,
    srepr,
    symbols,
)
from qalgebra.core.algebraic_properties import indexed_sum_over_kronecker


def test_symbolic_power_of_indexed_sum():
    """Test products that contain the power of an indexed sum, where the
    exponent is a symbol for an integer"""
    i, n = IdxSym('i'), IdxSym('n')
    m = symbols('m', integer=True)
    braket = BraKet(KetSymbol('Psi', hs=0), KetSymbol('Phi', hs=0))
    s = Sum(i, 1, 2)(i * braket)
    for exponent in (n, m, 2 * m):
        power = s**exponent
        assert power == ScalarPower(s, ScalarValue(exponent))
        assert 2 * power == ScalarTimes(ScalarValue(2), power)
        assert (braket * power).operands == (power * braket).operands
        assert power * s == s * power == s ** (exponent + 1)
        assert power / power == One
        for val in (0, 1, 2):
            expr = (2 * power).substitute({exponent: val}).doit()
            assert expr.expand() == (2 * s**val).doit().expand()


def test_indexed_sum_over_kronecker_scalarvalue():
    """Test indexed_sum_over_kronecker for a ScalarValue.

    This is an auxiliary test to resolve a bug in test_tls_norm
    """
    i = IdxSym('i')
    ip = i.prime
    term = KroneckerDelta(i, ip) / 2
    assert isinstance(term, ScalarValue)
    hs = LocalSpace('tls', dimension=2)
    i_range = IndexOverFockSpace(i, hs)
    ip_range = IndexOverFockSpace(ip, hs)
    sum = indexed_sum_over_kronecker(
        ScalarIndexedSum,
        ops=(term,),
        kwargs=dict(ranges=(i_range, ip_range)),
    )
    assert sum == 1


def test_indexed_sum_over_scalartimes():
    """Test ScalarIndexedSum over a term that is an ScalarTimes instance"""
    i, j = symbols('i, j', cls=IdxSym)
    hs = LocalSpace(1, dimension=2)
    Psi_i = KetSymbol(StrLabel(IndexedBase('Psi')[i]), hs=hs)
    Psi_j = KetSymbol(StrLabel(IndexedBase('Psi')[j]), hs=hs)
    term = KroneckerDelta(i, j) * BraKet(Psi_i, Psi_j)
    assert isinstance(term, ScalarTimes)
    i_range = IndexOverFockSpace(i, hs)
    j_range = IndexOverFockSpace(j, hs)
    sum = ScalarIndexedSum.create(term, ranges=(i_range, j_range))
    assert sum == hs.dimension


@pytest.mark.parametrize('factor', [3, 0.5])
def test_indexed_sum_over_kronecker_native_number(factor):
    """Test sums over Kronecker deltas where a factor is a native number."""
    i, j = symbols('i, j', cls=IdxSym)
    hs = LocalSpace(1, dimension=3)

    def Psi(index):
        return KetSymbol(StrLabel(IndexedBase('Psi')[index]), hs=hs)

    def A(*index):
        return OperatorSymbol(StrLabel(IndexedBase('A')[index]), hs=hs)

    ranges = (IndexOverRange(i, 0, 2), IndexOverRange(j, 0, 2))

    # the term is the native number after eliminating the first index
    term = factor * KroneckerDelta(i, j) * BraKet(Psi(i), Psi(j))
    assert isinstance(term, ScalarTimes)
    assert ScalarIndexedSum.create(term, ranges=ranges) == 3 * factor

    # the native number is the coefficient of a sum that contains the delta
    term = factor * (KroneckerDelta(i, j) * A(i, j) + A(j, i))
    expr = term._indexed_sum_cls.create(term, ranges=ranges)
    expected = sum(
        term.substitute({i: m, j: n}) for m in range(3) for n in range(3)
    )
    assert expr.doit().expand() == expected.expand()


def test_indexed_sum_over_kronecker_expand_scalartimes():
    """Test a product of scalars where one factor is a sum of deltas."""
    i, j, k = symbols('i, j, k', cls=IdxSym)
    hs = LocalSpace(1, dimension=3)

    def braket(m, n):
        return BraKet(
            KetSymbol(StrLabel(IndexedBase('Phi')[m]), hs=hs),
            KetSymbol(StrLabel(IndexedBase('Psi')[n]), hs=hs),
        )

    term = (KroneckerDelta(i, j) + 2 * KroneckerDelta(i, k)) * braket(i, j)
    assert isinstance(term, ScalarTimes)
    expr = Sum(i, 0, 2)(term)
    assert expr == braket(j, j) + 2 * braket(k, j)


@pytest.mark.parametrize(
    'number',
    [-1, 0, 1, 2, 4, 5, Float(2.0), Rational(1, 2), sympy_sqrt(2), I],
)
@pytest.mark.parametrize(
    'range_cls, args',
    [
        (IndexOverRange, (0, 2)),
        (IndexOverRange, (0, 5, 2)),
        (IndexOverRange, (4, 0, -2)),
        (IndexOverList, ((0, 2, 2),)),
        (IndexOverList, ((Rational(1, 2), 2.0),)),
        (IndexOverFockSpace, (LocalSpace(1, dimension=3),)),
        (IndexOverFockSpace, (LocalSpace(1),)),  # infinite
    ],
)
def test_indexed_sum_over_kronecker_number(range_cls, args, number):
    """Test that a sum over the delta of the index and a number takes into
    account the range of the index."""
    # without assumptions, the delta for a non-integer does not vanish
    i = IdxSym('i', integer=None)
    index_range = range_cls(i, *args)
    term = KroneckerDelta(i, number)
    # all numbers are smaller than 10, so this is complete for infinite sums
    mappings = [mapping for (mapping, _) in zip(index_range.iter(), range(10))]
    expected = sum(term.substitute(mapping) for mapping in mappings)
    assert ScalarIndexedSum.create(term, ranges=(index_range,)) == expected


def test_indexed_sum_over_kronecker_number_outside_range():
    """Test sums where the only contribution is from an index outside of the
    range."""
    i, j = symbols('i, j', cls=IdxSym)
    assert Sum(i, 0, 2)(KroneckerDelta(i, 5)) == Zero
    assert Sum(i, 0, 2)(KroneckerDelta(i, 5) + KroneckerDelta(i, 1)) == 1
    assert Sum(i, 0, 2)(KroneckerDelta(i, 5) * KroneckerDelta(i, j)) == Zero

    def A(index):
        return OperatorSymbol(StrLabel(IndexedBase('A')[index]), hs=0)

    term = (KroneckerDelta(i, 5) + KroneckerDelta(i, 1)) * A(i)
    assert Sum(i, 0, 2)(term) == A(i).substitute({i: 1})
    assert Sum(i, (1, 1))(term) == 2 * A(i).substitute({i: 1})

    # sum over multiple indices, one of them infinite
    hs = LocalSpace(1)
    term = KroneckerDelta(j, 5) * BasisKet(FockLabel(i, hs=hs), hs=hs)
    assert Sum(i, hs)(Sum(j, 0, 2)(term)) == ZeroKet

    # the term is undefined outside of the range
    hs = LocalSpace('tls', basis=('g', 'e'))
    term = KroneckerDelta(i, 5) * BasisKet(FockLabel(i, hs=hs), hs=hs)
    assert Sum(i, hs)(term) == ZeroKet
    hs = SpinSpace('s', spin=1)
    term = KroneckerDelta(i, 5) * BasisKet(SpinIndex(i, hs=hs), hs=hs)
    assert Sum(i, -1, 1)(term) == ZeroKet


def test_indexed_sum_over_kronecker_undetermined():
    """Test sums where it is unknown whether the delta is in the range.

    The range of the index is ignored.
    """
    i = IdxSym('i')
    n = symbols('n', integer=True)
    assert Sum(i, 0, 2)(KroneckerDelta(i, n)) == 1
    assert Sum(i, (n, 1))(KroneckerDelta(i, 5)) == 1


@pytest.mark.parametrize('with_piecewise', [True, False])
def test_indexed_sum_over_kronecker_no_solution(monkeypatch, with_piecewise):
    """Test a delta that is zero for every value of the index"""
    monkeypatch.setattr(
        'qalgebra.core.algebraic_properties._RESOLVE_KRONECKER_WITH_PIECEWISE',
        with_piecewise,
    )
    i, j, k = symbols('i, j, k', cls=IdxSym)
    n = symbols('n', integer=True)
    A_i = OperatorSymbol('A', i, hs=0)
    ket_i = BasisKet(FockIndex(i), hs=0)
    assert Sum(i, 0, 2)(KroneckerDelta(3 * i, 1)) == 0
    assert Sum(i, 0, 2)(KroneckerDelta(3 * i, 1) * A_i) is ZeroOperator
    assert Sum(i, (1, n))(KroneckerDelta(3 * i, 1) * A_i) is ZeroOperator
    assert Sum(i)(KroneckerDelta(3 * i, 1) * ket_i) is ZeroKet
    assert Sum(j, 0, 2)(KroneckerDelta(3 * j, 3 * k + 1)) == 0
    expr = Sum(k, 0, 2)(Sum(j, 0, 2)(KroneckerDelta(3 * j, 3 * k + 1)))
    assert expr == 0
    assert Sum(i, 0, 2)(KroneckerDelta(2 * n * i, 1) * A_i) is ZeroOperator
    term = (KroneckerDelta(3 * i, 1) + 1) * A_i
    assert Sum(i, 0, 2)(term) == Sum(i, 0, 2)(A_i)

    # An index that is not an integer
    i = IdxSym('i', integer=None)
    values = (Rational(1, 3), 2)
    assert Sum(i, values)(KroneckerDelta(3 * i, 1)) == 1


def test_indexed_sum_over_kronecker_uncertain_solution():
    """Test that the sum remains if the delta may be one for some index"""
    i = IdxSym('i')
    m, n = symbols('m, n', integer=True)
    A_i = OperatorSymbol('A', i, hs=0)
    # The delta is one for every `i` if `m * n` is zero
    delta = KroneckerDelta(2 * i * m * n, m * n)
    expr = Sum(i, 0, 2)(delta * A_i)
    assert isinstance(expr, IndexedSum)
    assert expr.term == delta * A_i
    assert expr.substitute({n: 0}) == Sum(i, 0, 2)(A_i)
    assert expr.substitute({m: 1, n: 1}) is ZeroOperator
    # There may be a rounding error
    expr = Sum(i, 0, 2)(KroneckerDelta(3.0 * i, 1) * A_i)
    assert isinstance(expr, IndexedSum)
    assert expr.doit() is ZeroOperator


def _indexed_symbol(cls, name, *indices, hs=0):
    return cls(StrLabel(IndexedBase(name)[indices]), hs=hs)


@pytest.mark.parametrize(
    'term',
    [
        lambda i: _indexed_symbol(OperatorSymbol, 'A', i),
        lambda i: _indexed_symbol(OperatorSymbol, 'A', i, 1).dag(),
        lambda i: _indexed_symbol(KetSymbol, 'Psi', i),
        lambda i: BraKet(
            _indexed_symbol(KetSymbol, 'Psi', i), KetSymbol('Phi', hs=0)
        ),
        lambda i: BasisKet(FockIndex(i), hs=LocalSpace(1, dimension=3)),
        lambda i: BasisKet(FockIndex(i), hs=LocalSpace(1)).dag(),
        lambda i: BasisKet(
            FockLabel(i, hs=LocalSpace('s', basis=('g', 'e', 'f'))),
            hs=LocalSpace('s', basis=('g', 'e', 'f')),
        ),
        lambda i: BasisKet(
            SpinIndex(i - 1, hs=SpinSpace('s', spin=1)),
            hs=SpinSpace('s', spin=1),
        ),
        lambda i: LocalSigma(FockIndex(i), 0, hs=LocalSpace(1, dimension=3)),
        lambda i: OperatorSymbol(
            'H', hs=LocalSpace(StrLabel(IndexedBase('q')[i]))
        ),
    ],
)
@pytest.mark.parametrize(
    'value', [lambda n: n, lambda n: n + 1, lambda n: 2 * n, lambda n: n / 2]
)
def test_indexed_sum_over_kronecker_symbol_in_label(term, value):
    """Test that a delta is not eliminated if this would put a symbol in a
    label, and that the sum is resolved when the symbol has a value."""
    i = IdxSym('i')
    n = symbols('n')
    term_i = term(i)
    delta = KroneckerDelta(i, value(n))
    for index_range in (
        IndexOverRange(i, 0, 2),
        IndexOverList(i, (0, 2, 2)),
        IndexOverFockSpace(i, LocalSpace(1, dimension=3)),
    ):
        create = term_i._indexed_sum_cls.create
        expr = create(delta * term_i, ranges=(index_range,))
        assert expr.adjoint().adjoint() == expr
        assert expr.expand() == expr
        sum_expr = expr.ket if isinstance(expr, Bra) else expr
        assert isinstance(sum_expr, IndexedSum)
        assert sum_expr.ranges == (index_range,)
        for number in (-1, 0, 1, 2, 3, 4):
            values = {n: number}
            terms = [
                (delta * term_i).substitute({**mapping, **values})
                for mapping in index_range.iter()
            ]
            expected = sum(terms[1:], terms[0])
            assert expr.substitute(values) == expected
            assert expr.doit().substitute(values) == expected


def test_indexed_sum_over_kronecker_symbol_infinite_range():
    """Test the sum over a delta with a symbol for an infinite range"""
    i = IdxSym('i')
    n = symbols('n')
    hs = LocalSpace(1)
    expr = Sum(i, hs)(KroneckerDelta(i, n) * BasisKet(FockIndex(i), hs=hs))
    assert isinstance(expr, IndexedSum)
    assert expr.substitute({n: 7}) == BasisKet(7, hs=hs)
    assert expr.substitute({n: -1}) == ZeroKet
    assert BasisKet(3, hs=hs).dag() * expr == KroneckerDelta(3, n)


def test_indexed_sum_over_kronecker_symbol_not_in_label():
    """Test that a delta with a symbol is eliminated if this doesn't put the
    symbol in a label."""
    i, j = symbols('i, j', cls=IdxSym)
    n, x = symbols('n, x')
    sum_i = Sum(i, 0, 2)

    def A(index):
        return _indexed_symbol(OperatorSymbol, 'A', index)

    assert sum_i(KroneckerDelta(i, n) * x**i) == ScalarValue(x**n)
    term = KroneckerDelta(i, n + 1) * OperatorSymbol('A', i, hs=0)
    assert sum_i(term) == OperatorSymbol('A', n + 1, hs=0)
    assert sum_i(KroneckerDelta(i, j + n) * A(i - n)) == A(j)
    assert sum_i(KroneckerDelta(i, n) * A(j)) == A(j)
    # The index inside of the other sum is a different symbol
    inner = Sum(i, 0, 1)(_indexed_symbol(KetSymbol, 'Psi', i))
    scalar = inner.dag() * KetSymbol('Phi', hs=0) + i
    res = sum_i(KroneckerDelta(i, n) * scalar)
    assert res == inner.dag() * KetSymbol('Phi', hs=0) + n


def test_indexed_sum_over_kronecker_symbol_multiple_deltas():
    """Test sums where only some of the deltas can be eliminated"""
    i, j = symbols('i, j', cls=IdxSym)
    m, n = symbols('m, n')
    sum_i = Sum(i, 0, 2)
    delta = KroneckerDelta

    def A(index):
        return _indexed_symbol(OperatorSymbol, 'A', index)

    A_1 = A(i).substitute({i: 1})

    # Several deltas for the same index, one of which can be eliminated. The
    # names of the symbols determine the order of the factors
    for symbol in symbols('a, n, z'):
        term = delta(i, symbol) * delta(i, j) * A(i)
        assert sum_i(term) == delta(j, symbol) * A(j)
        term = delta(i, symbol) * delta(i, 1) * A(i)
        assert sum_i(term) == delta(1, symbol) * A_1
    term = delta(i, m) * delta(i, n) * A(i)
    assert sum_i(term).term == term
    assert sum_i(term).substitute({m: 1}) == delta(1, n) * A_1

    # Sum of deltas
    expr = sum_i((delta(i, n) + delta(i, 1) + 1) * A(i))
    assert expr == A_1 + sum_i(delta(i, n) * A(i)) + sum_i(A(i))
    assert expr.substitute({n: 1}) == 2 * A_1 + sum_i(A(i))

    # Mixture of an index symbol and another symbol
    term = delta(i, j + n) * A(i)
    assert sum_i(term).term == term

    # Undefined function of an index symbol
    f = Function('f')
    term = delta(i, f(j)) * A(i)
    assert sum_i(term).term == term
    assert sum_i(term).substitute({f(j): 1}) == A_1


def test_indexed_sum_over_kronecker_symbol_multiple_indices():
    """Test sums over a delta with a symbol for multiple indices"""
    i, j = symbols('i, j', cls=IdxSym)
    n = symbols('n')
    sum_i, sum_j = Sum(i, 0, 2), Sum(j, 0, 2)
    delta = KroneckerDelta

    def A(*indices):
        return _indexed_symbol(OperatorSymbol, 'A', *indices)

    # Mixture of an index symbol and another symbol
    term = delta(i, j + n) * A(i, j)
    expr = sum_i(sum_j(term))
    assert expr.term == term
    assert set(expr.variables) == {i, j}
    for number in (-3, -1, 0, 1, 2, 3):
        expected = sum(
            term.substitute({i: a, j: b, n: number})
            for a in range(3)
            for b in range(3)
        )
        assert expr.doit().substitute({n: number}) == expected
        assert sum_j(sum_i(term)).doit().substitute({n: number}) == expected

    # One index can be eliminated
    term = delta(i, n) * delta(j, 1) * A(i, j)
    for expr in (sum_i(sum_j(term)), sum_j(sum_i(term))):
        assert expr == sum_i(delta(i, n) * A(i, j).substitute({j: 1}))
        assert expr.substitute({n: 2}) == A(i, j).substitute({i: 2, j: 1})

    # Product of sums
    A_1 = A(i).substitute({i: 1})
    expr = sum_i(delta(i, n) * A(i))
    prod = expr * expr
    assert len(prod.ranges) == 2
    assert prod.substitute({n: 1}) == A_1 * A_1
    assert prod.substitute({n: 3}) == ZeroOperator


def test_indexed_sum_over_kronecker_bare_index():
    """Test sums over the product of a delta and the index itself."""
    i, j = symbols('i, j', cls=IdxSym)
    n = symbols('n', integer=True)

    # symbolic replacement of the index
    assert Sum(i, 0, 2)(KroneckerDelta(i, j) * i) == ScalarValue(j)
    assert Sum(i, 0, 2)(KroneckerDelta(i, n) * i) == ScalarValue(n)

    # numeric replacement of the index
    for index_range in (
        IndexOverRange(i, 0, 2),
        IndexOverRange(i, 4, -1, -1),
        IndexOverList(i, (0, 1, 1)),
        IndexOverFockSpace(i, LocalSpace(1, dimension=3)),
    ):
        for number in (-1, 0, 1, 2, 5):
            for factor in (i, 2 * i, 0.5 * i, i**2, i + 1):
                term = ScalarValue(factor) * KroneckerDelta(i, number)
                expr = ScalarIndexedSum.create(term, ranges=(index_range,))
                expected = sum(
                    term.substitute(mapping) for mapping in index_range.iter()
                )
                assert isinstance(expr, Scalar)
                assert expr == expected

    # nested sums
    assert Sum(i, 0, 2)(Sum(j, 0, 2)(KroneckerDelta(i, j) * i)).doit() == 3
    assert Sum(i, 0, 2)(Sum(j, 0, 2)(KroneckerDelta(i, j) * j)).doit() == 3
    term = KroneckerDelta(i, 1) * KroneckerDelta(j, 2)
    assert Sum(i, 0, 2)(Sum(j, 0, 2)(term * j)) == 2
    assert Sum(i, 0, 2)(Sum(j, 0, 1)(term * j)) == Zero


def test_add_scalar_indexed_sum():
    """Test the sum and difference of an indexed sum and another scalar"""
    i, j = symbols('i, j', cls=IdxSym)
    sum_i = Sum(i, 0, 2)(i)
    sum_j = Sum(j, 0, 2)(j**2)
    braket = KetSymbol('Chi', hs=0).dag() * KetSymbol('Psi', hs=0)

    for val in (1, 1.5, 2j, symbols('x'), ScalarValue(3), i, braket, sum_j):
        other = ScalarValue.create(val)
        assert sum_i + val == val + sum_i == ScalarPlus.create(sum_i, other)
        assert sum_i - val == ScalarPlus.create(sum_i, -other)
        assert val - sum_i == ScalarPlus.create(-sum_i, other)
    for zero in (0, Zero):
        assert sum_i + zero == zero + sum_i == sum_i - zero == sum_i
        assert zero - sum_i == -sum_i == Sum(i, 0, 2)(-i)

    assert (sum_i + sum_i).doit() == 6
    assert (sum_i - sum_j).doit() == -2
    assert srepr(sum_i + 1) == (
        "ScalarPlus(One, ScalarIndexedSum(ScalarValue(IdxSym('i', "
        "integer=True)), ranges=(IndexOverRange(IdxSym('i', integer=True), "
        "0, 2),)))"
    )


def test_nested_scalar_kronecker_sum():
    """Test a Kronecker delta in a sum, multiplied with an indexed sum"""
    i, j = symbols('i, j', cls=IdxSym)
    expr = Sum(i, 0, 2)((KroneckerDelta(i, 1) + 1) * Sum(j, 0, 2)(i * j))
    assert expr == Sum(j, 0, 2)(j) + Sum(i, 0, 2)(Sum(j, 0, 2)(i * j))


def test_partial_expansion_scalar():
    """Test expanding a sum of plain numbers over its indices"""
    i, j = symbols('i, j', cls=IdxSym)
    res = Sum(i, 0, 2)(i).doit(indices=[i])
    assert isinstance(res, ScalarValue)
    assert res == 3
    expr = Sum(i, 0, 2)(Sum(j, 0, 2)(i * j))
    assert expr.doit(indices=[i]) == Sum(j, 0, 2)(3 * j)
    assert expr.doit(indices=[i, j]) == 9


@pytest.mark.parametrize('infinite', [True, False])
def test_cancel_scalar_indexed_sums(infinite):
    """Test that the difference of equal indexed sums is zero"""
    i = IdxSym('i')
    Phi_i = KetSymbol(StrLabel(IndexedBase('Phi')[i]), hs=0)
    Psi = KetSymbol('Psi', hs=0)
    braket_i = Psi.dag() * Phi_i
    braket = Psi.dag() * KetSymbol('Chi', hs=0)
    for term in (i, i + 1, -i, braket_i, -2 * braket_i):
        sum_i = Sum(i)(term) if infinite else Sum(i, 0, 2)(term)
        assert sum_i - sum_i == Zero
        assert -sum_i + sum_i == Zero
        assert (sum_i + braket + 1) - sum_i == braket + 1
        assert (sum_i + sum_i) + (-sum_i - sum_i) == Zero


def test_scalar_sum_times_expr_with_coeff():
    """Test the product of a sum of scalars with an operator, state, or
    super-operator, which may have a prefactor"""
    i = IdxSym('i')
    x = symbols('x')
    s = Sum(i, 0, 2)(i + 1)  # = 6
    A = OperatorSymbol('A', i, hs=0)
    ket = KetSymbol('Psi', i, hs=0)
    for expr in (A, ket, ket.dag(), SPre(A), SPre(A) + SPost(A)):
        assert (s * expr).doit([IndexedSum]) == 6 * expr
        for coeff in (x, i, 2):
            assert (s * (coeff * expr)).doit([IndexedSum]) == (
                6 * coeff * expr
            )
    assert s * (x * A) == x * Sum(i.prime, 0, 2)((i.prime + 1) * A)
    assert s * SPre(A) == SPre(A) * s
    assert s * ZeroSuperOperator == ZeroSuperOperator


def test_indexed_sum_times_zero_one():
    """Test that the product of an indexed sum with the neutral elements is
    simplified, in any order"""
    i = IdxSym('i')
    ket = KetSymbol('Psi', i, hs=0)
    for term, zero in (
        (i, Zero),
        (ket.dag() * KetSymbol('Psi', hs=0), Zero),
        (OperatorSymbol('A', i, hs=0), ZeroOperator),
        (ket, ZeroKet),
    ):
        expr = Sum(i, 0, 2)(term)
        for factor in (Zero, 0):
            assert expr * factor == zero
            assert factor * expr == zero
        for factor in (One, 1):
            assert expr * factor == expr
            assert factor * expr == expr
