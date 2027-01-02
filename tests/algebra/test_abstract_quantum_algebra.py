from collections import OrderedDict

import numpy as np
import pytest
import sympy
from sympy import IndexedBase, symbols

from qalgebra import (
    BasisKet,
    BraKet,
    Create,
    Destroy,
    FockIndex,
    FullSpace,
    IdentityOperator,
    IdentitySuperOperator,
    IdxSym,
    IndexedSum,
    IndexOverFockSpace,
    IndexOverList,
    IndexOverRange,
    KetIndexedSum,
    KetPlus,
    KetSymbol,
    KroneckerDelta,
    LocalSigma,
    LocalSpace,
    One,
    OperatorDerivative,
    OperatorIndexedSum,
    OperatorPlus,
    OperatorSymbol,
    OperatorTimes,
    QuantumDerivative,
    Scalar,
    ScalarExpression,
    ScalarIndexedSum,
    ScalarPlus,
    ScalarPower,
    ScalarTimes,
    ScalarValue,
    SPost,
    SPre,
    StrLabel,
    Sum,
    SuperOperatorPlus,
    SuperOperatorSymbol,
    SuperOperatorTimes,
    TensorKet,
    TrivialKet,
    TrivialSpace,
    Zero,
    ZeroKet,
    ZeroOperator,
    ZeroSuperOperator,
    pattern,
    wc,
)


def test_neutral_elements():
    """test the properties of the neutral elements in the quantum algebras.
    This tests the resolution of #63

    *Only* the scalar neutral elements compare to and hash as 0 and 1. The
    neutral elements of all other algebras are "unique" and don't compare to 0
    and 1. Elements of a quantum algebra have an is_zero attribute
    """
    assert One == 1
    assert One is not 1
    assert hash(One) == hash(1)
    assert Zero == 0
    assert Zero is not 0
    assert hash(Zero) == hash(0)
    assert Zero.is_zero

    assert IdentityOperator != 1
    assert hash(IdentityOperator) != hash(1)
    assert ZeroOperator != 0
    assert hash(ZeroOperator) != hash(0)
    assert ZeroOperator.is_zero

    assert IdentitySuperOperator != 1
    assert hash(IdentitySuperOperator) != hash(1)
    assert ZeroSuperOperator != 0
    assert hash(ZeroSuperOperator) != hash(0)
    assert ZeroSuperOperator.is_zero

    assert TrivialKet != 1
    assert hash(TrivialKet) != hash(1)
    assert ZeroKet != 0
    assert hash(ZeroKet) != hash(0)
    assert ZeroKet.is_zero

    #  the remainder are not quantum algebra elements, to they don't have
    #  is_zero
    assert FullSpace != 1
    assert hash(FullSpace) != hash(1)
    assert TrivialSpace != 0
    assert hash(TrivialSpace) != hash(0)


def test_create_without_operands():
    """Test that a sum or product without operands is the neutral element"""
    assert ScalarPlus.create() is Zero
    assert ScalarTimes.create() is One
    assert OperatorPlus.create() is ZeroOperator
    assert OperatorTimes.create() is IdentityOperator
    assert SuperOperatorPlus.create() is ZeroSuperOperator
    assert SuperOperatorTimes.create() is IdentitySuperOperator
    assert KetPlus.create() is ZeroKet
    assert TensorKet.create() is TrivialKet


def _symbols(algebra):
    """Three symbols of the given algebra, each depending on `x`"""
    x = symbols('x')
    if algebra == 'scalar':
        bra = KetSymbol('Psi', hs=0)
        return [BraKet(bra, ket) for ket in _symbols('ket')]
    elif algebra == 'bra':
        return [ket.dag() for ket in _symbols('ket')]
    cls = {
        'operator': OperatorSymbol,
        'ket': KetSymbol,
        'superoperator': SuperOperatorSymbol,
    }[algebra]
    return [cls(label, x, hs=0) for label in ('A', 'B', 'C')]


ALGEBRAS = ['operator', 'scalar', 'ket', 'bra', 'superoperator']


def _is_zero(expr):
    if getattr(expr, 'isbra', False):
        expr = expr.ket  # the adjoint of `ZeroKet` is not a zero element
    return expr.is_zero


@pytest.mark.parametrize("algebra", ALGEBRAS)
def test_difference_of_sums(algebra):
    """Test that a factor of -1 is distributed over a sum"""
    x = symbols('x')
    a, b, c = _symbols(algebra)
    expr = a + b

    assert -expr == (-a) + (-b)
    assert _is_zero(expr - expr)
    assert _is_zero(-expr + expr)
    assert -(-expr) == expr
    assert expr - a == b
    assert a - expr == -b
    assert a - (b - c) == a - b + c
    assert a - b == -(b - a)
    assert (-expr).adjoint() == -(expr.adjoint())
    assert _is_zero((2 * a - x * b) - (2 * a - x * b))
    assert (a + b + c) - (a + b) == c
    assert 2 * (-expr / 2) == -expr


@pytest.mark.parametrize("algebra", ALGEBRAS)
def test_distribute_only_minus_one(algebra):
    """Test that only a factor of -1 is distributed over a sum"""
    x = symbols('x')
    a, b, _ = _symbols(algebra)
    expr = a + b
    for minus_one in (-1, -1.0, sympy.Integer(-1), ScalarValue(-1), -One):
        assert minus_one * expr == -a - b
        assert expr * minus_one == -a - b
    for coeff in (2, -2, -x, x):
        assert coeff * expr != coeff * a + coeff * b
        assert (coeff * expr).expand() == coeff * a + coeff * b


@pytest.mark.parametrize("algebra", ['operator', 'scalar', 'ket'])
def test_difference_of_indexed_sums(algebra):
    """Test the difference of sums with or over indexed sums"""
    i = IdxSym('i')
    a, b, _ = _symbols(algebra)
    term = {
        'operator': OperatorSymbol(StrLabel(i), hs=0),
        'ket': KetSymbol(StrLabel(i), hs=0),
        'scalar': BraKet(KetSymbol('Psi', hs=0), KetSymbol(StrLabel(i), hs=0)),
    }[algebra]
    sum1 = Sum(i, 1, 3)(term)
    sum2 = Sum(i, 1, 3)(term + a)
    assert (sum2 - sum2).is_zero
    assert ((sum1 + a) - (sum1 + a)).is_zero
    assert (sum1 + a) - sum1 == a
    assert a - (sum1 + a) == -sum1


def test_difference_of_scalar_sums():
    """Test the difference of sums of scalar expressions and numbers"""
    x = symbols('x')
    a, b, c = _symbols('scalar')
    expr = a + x + 1
    assert expr - expr is Zero
    assert -expr == ScalarPlus.create(-x - 1, -a)
    assert 1 - (1 + a) == -a
    assert x - (a + x) == -a
    assert expr - a == x + 1
    # the product with another scalar keeps the minus sign as a prefactor
    assert (a + b) * c - (a + b) * c is Zero
    assert -((a + b) * c) == ScalarTimes(ScalarValue(-1), c, a + b)
    assert ((-(a + b)) * c).expand() == (-((a + b) * c)).expand()
    expr = a + b
    assert ((-expr) * expr + expr * expr).expand() is Zero


@pytest.mark.parametrize("algebra", ['operator', 'ket', 'superoperator'])
def test_difference_with_scalar_sum_as_coeff(algebra):
    """Test the difference of terms with a sum of scalars as coefficient"""
    coeff = _symbols('scalar')[0] + 1
    a, b, _ = _symbols(algebra)
    assert -(coeff * a) == (-coeff) * a == coeff * (-a)
    assert (-(coeff * a)).coeff == -coeff
    assert (coeff * a - coeff * a).is_zero
    assert coeff * a - a == (coeff - 1) * a
    assert (coeff * (a + b) - coeff * (a + b)).is_zero


@pytest.mark.parametrize("algebra", ['operator', 'scalar', 'ket'])
def test_derivative_of_difference(algebra):
    """Test the derivative and the series expansion of a negated sum"""
    x = symbols('x')
    a, b, _ = _symbols(algebra)
    expr = a + b
    assert (-expr).diff(x) == -(expr.diff(x))
    assert (expr.diff(x) - expr.diff(x)).is_zero
    assert (x * a - expr).series_expand(x, 0, 1)[0] == -(
        expr.substitute({x: 0})
    )


@pytest.mark.parametrize(
    'expr',
    [
        OperatorSymbol('A', hs=0),
        OperatorSymbol('A', hs=0) + OperatorSymbol('B', hs=0),
        SuperOperatorSymbol('S', hs=0),
        ScalarIndexedSum(
            IdxSym('i'), ranges=[IndexOverRange(IdxSym('i'), 1, 2)]
        ),
    ],
)
def test_power_with_integer_value(expr):
    """Test that a power does not depend on the type of the number for an
    exponent with an integer value"""
    number_types = [
        float,
        np.int64,
        np.float32,
        np.float64,
        sympy.Integer,
        sympy.Float,
        ScalarValue.create,
    ]
    expected = {0: expr**0, 1: expr, 2: expr * expr, 3: expr * expr * expr}
    for cls in number_types:
        for n in expected:
            assert expr ** cls(n) == expected[n]
    assert expr**0.0 is expr._one
    assert expr**10.0 == expr**10
    for exponent in (-1, -2):
        for cls in number_types:
            if isinstance(expr, Scalar):
                assert expr ** cls(exponent) == 1 / expr ** (-exponent)
            else:
                with pytest.raises(TypeError, match="for /"):
                    expr ** cls(exponent)
    for exponent in (2.5, sympy.Float(2.5), np.float64(2.5), 3 + 1j):
        if isinstance(expr, Scalar):
            assert expr**exponent == ScalarPower(expr, ScalarValue(exponent))
        else:
            with pytest.raises(TypeError, match="for \\*\\*"):
                expr**exponent


def test_sum_instantiator():
    """Test use of Sum instantiator."""
    i = IdxSym('i')
    j = IdxSym('j')
    ket_i = BasisKet(FockIndex(i), hs=0)
    ket_j = BasisKet(FockIndex(j), hs=0)
    A_i = OperatorSymbol(StrLabel(IndexedBase('A')[i]), hs=0)
    hs0 = LocalSpace('0')

    sum = Sum(i)(ket_i)
    ful = KetIndexedSum(ket_i, ranges=IndexOverFockSpace(i, hs=hs0))
    assert sum == ful
    assert sum == Sum(i, hs0)(ket_i)
    assert sum == Sum(i, hs=hs0)(ket_i)

    sum = Sum(i, 1, 10)(ket_i)
    ful = KetIndexedSum(ket_i, ranges=IndexOverRange(i, 1, 10))
    assert sum == ful
    assert sum == Sum(i, 1, 10, 1)(ket_i)
    assert sum == Sum(i, 1, to=10, step=1)(ket_i)
    assert sum == Sum(i, 1, 10, step=1)(ket_i)

    sum = Sum(i, (1, 2, 3))(ket_i)
    ful = KetIndexedSum(ket_i, ranges=IndexOverList(i, (1, 2, 3)))
    assert sum == KetIndexedSum(ket_i, ranges=IndexOverList(i, (1, 2, 3)))
    assert sum == Sum(i, [1, 2, 3])(ket_i)

    sum = Sum(i)(Sum(j)(ket_i * ket_j.dag()))
    ful = OperatorIndexedSum(
        ket_i * ket_j.dag(),
        ranges=(IndexOverFockSpace(i, hs0), IndexOverFockSpace(j, hs0)),
    )
    assert sum == ful

    # sum = Sum(i)(Sum(j)(ket_i.dag() * ket_j)) # TODO
    # assert sum == ful

    # TODO: sum over A_i


@pytest.mark.parametrize('expand_simplify', [True, False])
@pytest.mark.parametrize(
    'cls', [OperatorSymbol, SuperOperatorSymbol, KetSymbol]
)
def test_higher_diff_vanishes(cls, expand_simplify):
    """Test that a higher derivative is zero if a lower derivative no longer
    depends on the symbol"""
    x, y = symbols('x, y')
    A = cls.create('A', hs=LocalSpace(0))
    zero = A.__class__._zero

    def diff(expr, sym, n):
        return expr.diff(sym, n, expand_simplify=expand_simplify)

    assert diff(x * A, x, 1) == A
    assert diff(x * A, x, 2) == zero
    assert diff(x * A, x, 3) == zero
    assert diff(x**2 * A, x, 2) == 2 * A
    assert diff(x**2 * A, x, 3) == zero
    B = cls('B', x, hs=LocalSpace(0))
    assert diff(y * B, y, 2) == zero
    deriv_cls = B.diff(x).__class__
    assert deriv_cls.create(y * B, derivs={x: 1, y: 2}) == zero
    assert deriv_cls.create(y * B, derivs={y: 1, x: 1}) == B.diff(x)


def test_diff_invalid_symbol():
    """Test that the derivative with respect to something other than a symbol
    raises an exception instead of being zero"""
    x, z = symbols('x, z')
    t = IndexedBase('t')
    i, j = symbols('i, j', cls=IdxSym)
    f = sympy.Function('f')
    M = sympy.MatrixSymbol('M', 2, 2)
    z_cc = sympy.conjugate(z)

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    for sym in (z_cc, sympy.re(z), x + z, x**2, sympy.Integer(1), t):
        for expr in (A(), A(z), A(z, z_cc), z_cc * A(), ScalarValue(z * z_cc)):
            with pytest.raises(ValueError, match='not a scalar symbol'):
                expr.diff(sym)
        with pytest.raises(ValueError, match='not a scalar symbol'):
            OperatorDerivative(A(x, z), derivs={sym: 1})

    for sym in (f(x), f(x).diff(x), M[0, 1]):
        for expr in (A(sym), sym * A(x), sym * A(x, sym), ScalarValue(sym)):
            with pytest.raises(ValueError, match='Cannot differentiate'):
                expr.diff(sym)
        assert (
            A().diff(sym) == A(x).diff(sym) == A(z).diff(sym) == ZeroOperator
        )
    assert (f(x) * A()).series_expand(f(x), 0, 1) == (ZeroOperator, A())

    # array elements
    assert (t[i] * A()).diff(t[i]) == (t[1] * A()).diff(t[1]) == A()
    assert A(t[i]).diff(t[i]) == OperatorDerivative(A(t[i]), derivs={t[i]: 1})
    expr = Sum(i, 0, 2)(t[i] * A(i))
    for sym in (t[1], t[i], t[j]):
        for e in (expr, t[i] * expr, A(i) + expr):
            with pytest.raises(ValueError, match='Cannot differentiate'):
                e.diff(sym)
    assert expr.doit().diff(t[1]) == A(1)
    assert expr.diff(x) == ZeroOperator
    assert (x * expr).diff(x) == expr
    with pytest.raises(ValueError, match='Cannot differentiate'):
        # the elements `t[i]` inside and outside of the sum are different
        (t[j] * expr).diff(t[1])
    # an index that is the same in the values and inside of a list of values
    expr = Sum(i, (t[j], 2))(i * Sum(i, 0, 2)(t[i] * A(i)))
    with pytest.raises(ValueError, match='Cannot differentiate'):
        expr.diff(t[j])


def test_diff_indexed():
    """Test that the derivative with respect to an element of an array takes
    into account that other elements might be the same"""
    x = symbols('x')
    s, t = IndexedBase('s'), IndexedBase('t')
    i, j, k = symbols('i, j, k', cls=IdxSym)
    delta = KroneckerDelta
    D = OperatorDerivative
    B = OperatorSymbol('B', hs=0)

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    def D_i(expr):
        return D(expr, derivs={t[i]: 1})

    def D_j(expr):
        return D(expr, derivs={t[j]: 1})

    for expr, sym, expected in [
        (t[i] * B, t[j], delta(i, j) * B),
        (sympy.conjugate(t[i]) * B, t[j], delta(i, j) * B),
        (ScalarValue(t[i]), t[j], delta(i, j)),
        (A(t[i]), t[j], delta(i, j) * D_i(A(t[i]))),
        (A(t[i]), t[1], delta(i, 1) * D_i(A(t[i]))),
        (A(t[1]), t[2], ZeroOperator),
        (A(t[i], s[j]), s[i], delta(i, j) * A(t[i], s[j]).diff(s[j])),
        (A(s[i]), t[i], ZeroOperator),
        # several terms
        (
            A(t[i], t[j]),
            t[i],
            D_i(A(t[i], t[j])) + delta(i, j) * D_j(A(t[i], t[j])),
        ),
        (t[i] * t[j] * B, t[j], (t[i] + delta(i, j) * t[j]) * B),
        (t[i] * A(t[j]), t[j], delta(i, j) * A(t[j]) + t[i] * D_j(A(t[j]))),
        (A(t[i]) * B, t[j], delta(i, j) * D_i(A(t[i])) * B),
        # several indices, and compound indices
        (t[i, k] * B, t[j, 1], delta(i, j) * delta(k, 1) * B),
        (t[i, k] * B, t[j], ZeroOperator),
        (t[i + 1] * B, t[j], delta(i + 1, j) * B),
        (t[i + 1] * B, t[i], ZeroOperator),
        # elements outside of a sum, and in the values of its index
        (Sum(i, 0, 2)(t[j] * A(i)), t[k], delta(j, k) * Sum(i, 0, 2)(A(i))),
        (Sum(i, (t[j], 2))(i * B), t[1], delta(j, 1) * B),
    ]:
        assert expr.diff(sym) == expected
        assert expr.dag().diff(sym) == expected.dag()

    # higher derivatives
    expr = x * t[i] * t[j] * B
    assert expr.diff(t[j], n=2) == 2 * x * delta(i, j) * B
    assert expr.diff(t[j], n=3) == ZeroOperator
    d2A = D(A(t[i]), derivs={t[i]: 2})
    assert A(t[i]).diff(t[j], n=2) == delta(i, j) * d2A

    # a substitution after the derivative is taken
    expr = A(t[i]).diff(t[j])
    assert expr.substitute({i: 1, j: 2}) == ZeroOperator
    for var_map in ({i: 1, j: 1}, {i: j}, {j: i}):
        sym = t[j].subs(var_map)
        assert expr.substitute(var_map) == A(sym).diff(sym)


@pytest.mark.parametrize('n', [1, 2])
def test_diff_indexed_substitute(n):
    """Test that inserting numbers for the indices gives the same result before
    and after taking the derivative"""
    t = IndexedBase('t')
    i, j, k = symbols('i, j, k', cls=IdxSym)
    hs = LocalSpace(0)
    P, Q = OperatorSymbol('P', hs=hs), OperatorSymbol('Q', hs=hs)
    K = KetSymbol('K', hs=hs)

    def A(*args):
        return OperatorSymbol('A', *args, hs=hs)

    def make_explicit(expr):
        return expr.apply_rule(
            pattern(OperatorSymbol, 'A', wc('a'), wc('b'), hs=hs),
            lambda a, b: (a**2 * b**2 + sympy.conjugate(a)) * P + a * b * Q,
        )

    for expr in (
        A(t[i], t[j]),
        t[i] ** 2 * A(t[j], t[k]),
        A(t[i], t[k]) * A(t[j], t[i + 1]),
        t[2 * k] * A(t[i] * t[j], t[1]).dag() + t[i] * P,
        A(t[i], t[j]) * (t[k] * K),
    ):
        for sym in (t[j], t[1]):
            deriv = expr.diff(sym, n=n)
            assert not deriv.is_zero
            for vals in ((1, 1, 1), (1, 1, 2), (1, 2, 1), (2, 1, 1)):
                var_map = dict(zip((i, j, k), vals))
                expected = make_explicit(expr).substitute(var_map)
                for _ in range(n):
                    expected = expected.diff(sym.subs(var_map))
                for res in (
                    make_explicit(deriv).substitute(var_map),
                    make_explicit(deriv.substitute(var_map)),
                ):
                    diff = (res - expected).expand()
                    assert diff.simplify_scalar().expand().is_zero


def test_diff_by_index():
    """Test the derivative with respect to an index"""
    x = symbols('x')
    t = IndexedBase('t')
    i, j, k = symbols('i, j, k', cls=IdxSym)
    B = OperatorSymbol('B', hs=0)

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    for expr, sym in [
        (t[i] * B, i),
        (i * abs(t[i]) * A(i), i),
        (t[i + j] * B, j),
        (t[t[i]] * B, t[i]),
        (t[x] * B, x),
        (Sum(j, 0, 2)(t[i + j] * B), i),
        (Sum(j, (i, 2))(t[j] * B), i),
        (ScalarValue(t[i]), i),
    ]:
        with pytest.raises(ValueError, match='which is an index of'):
            expr.diff(sym)
    assert (i * t[j] * B).diff(i) == t[j] * B
    for expr in (A(i), A(t[i]), OperatorSymbol(StrLabel(t[i]), hs=0)):
        deriv = OperatorDerivative(expr, derivs={i: 1})
        assert expr.diff(i) == deriv
        assert (i * expr).diff(i) == expr + i * deriv
    # the index of a sum is not a free symbol
    assert Sum(i, 0, 2)(t[i] * B).diff(i) == ZeroOperator


def test_series_expand_indexed():
    """Test the series expansion in an element of an array"""
    t = IndexedBase('t')
    i, j = symbols('i, j', cls=IdxSym)
    B = OperatorSymbol('B', hs=0)
    expr = (t[1] + t[2] ** 2) * B
    assert expr.series_expand(t[2], 0, 2) == (t[1] * B, ZeroOperator, B)
    A = OperatorSymbol('A', t[i], hs=0)
    for expr in (t[i] * B, A, t[j] * A, t[i] * B + t[j] * B):
        for order in (0, 1):
            with pytest.raises(ValueError, match='may be the same symbol'):
                expr.series_expand(t[j], 0, order)
    for sym in (t[1], t[i], t[j]):
        with pytest.raises(ValueError, match='contains a sum'):
            Sum(i, 0, 2)(t[i] * B).series_expand(sym, 0, 1)


@pytest.mark.parametrize('n', [1, 2])
@pytest.mark.parametrize(
    'z', [symbols('z'), symbols('z', real=True), symbols('z', imaginary=True)]
)
def test_quantum_derivative_adjoint(z, n):
    """Test that the adjoint of a symbolic derivative is consistent with that
    of an explicit derivative"""
    x = symbols('x')
    z0 = 2 * sympy.I if z.is_imaginary else 2
    sgn = (-1) ** n if z.is_imaginary else 1
    for cls in (OperatorSymbol, SuperOperatorSymbol, KetSymbol):
        A_z, B = cls('A', z, x, hs=0), cls('B', hs=0)
        explicit = (z**3 + x * z) * B
        deriv = A_z.diff(z, n)
        assert A_z.dag().diff(z, n) == sgn * deriv.dag()
        assert deriv.dag().dag() == deriv
        assert deriv.diff(x).dag() == deriv.dag().diff(x)
        for expr, expected in (
            (deriv.dag(), explicit.diff(z, n).dag()),
            (A_z.dag().diff(z, n), explicit.dag().diff(z, n)),
        ):
            diff = expr.substitute({A_z: explicit}) - expected
            assert diff.expand().is_zero
            # first evaluate the symbolic derivative
            diff = expr.substitute({z: z0}).substitute(
                {A_z: explicit}
            ) - expected.substitute({z: z0})
            assert diff.expand().is_zero


@pytest.fixture
def MyScalarFunc():
    class MyScalarDerivative(QuantumDerivative, Scalar):
        pass

    class ScalarFunc(ScalarExpression):
        def __init__(self, name, *sym_args):
            self._name = name
            self._sym_args = sym_args
            super().__init__(name, *sym_args)

        def _adjoint(self):
            return self

        @property
        def args(self):
            return (self._name, *self._sym_args)

        def _diff(self, sym):
            return MyScalarDerivative(self, derivs={sym: 1})

    return ScalarFunc


def test_quantum_derivative(MyScalarFunc):
    """Test the basic properties of a QuantumDerivative"""
    s, t, x = symbols('s, t, x', real=True)
    f = MyScalarFunc("f", s, t)
    assert f.diff(x) == Zero
    fdot = f.diff(s, n=2).diff(t)
    with pytest.raises(ValueError):
        fdot.__class__(f, derivs={t: 0})
    with pytest.raises(TypeError):
        f.diff(2)
    with pytest.raises(TypeError):
        fdot.__class__(f, derivs={2: 1})
    assert isinstance(fdot, QuantumDerivative)
    assert fdot.kwargs == OrderedDict(
        [('derivs', ((s, 2), (t, 1))), ('vals', None)]
    )
    assert fdot.minimal_kwargs == {'derivs': ((s, 2), (t, 1))}
    assert fdot.derivs == {s: 2, t: 1}
    assert isinstance(fdot.derivs, OrderedDict)
    assert fdot.syms == {s, t}
    assert fdot.vals == dict()
    assert isinstance(fdot.vals, OrderedDict)
    assert fdot.free_symbols == set([t, s])
    assert len(fdot.bound_symbols) == 0
    assert fdot.n == 3
    assert fdot.adjoint() == fdot


def test_quantum_derivative_evaluated(MyScalarFunc):
    """Test the basic properties of a QuantumDerivative, evaluated at a
    point"""
    s, t, t0, x = symbols('s, t, t_0, x', real=True)
    f = MyScalarFunc("f", s, t)
    fdot = f.diff(s, n=2).diff(t)
    fdot = fdot.evaluate_at({t: t0})
    D = fdot.__class__
    with pytest.raises(ValueError):
        fdot.evaluate_at({x: t0})
    assert fdot == D(f, derivs={s: 2, t: 1}, vals={t: t0})
    assert fdot == D.create(f, derivs={s: 2, t: 1}, vals={t: t0})
    assert fdot.kwargs == OrderedDict(
        [('derivs', ((s, 2), (t, 1))), ('vals', ((t, t0),))]
    )
    assert fdot.minimal_kwargs == fdot.kwargs
    assert fdot.derivs == {s: 2, t: 1}
    assert fdot.syms == {s, t}
    assert fdot.vals == {t: t0}
    assert isinstance(fdot.vals, OrderedDict)
    assert fdot.free_symbols == set([s, t0])
    assert len(fdot.bound_symbols) == 1
    assert fdot.bound_symbols == set([t])
    assert fdot.all_symbols == set([s, t, t0])
    assert fdot.n == 3
    assert fdot.adjoint() == fdot
    assert fdot.diff(t0) == D(fdot, derivs={t0: 1})
    assert fdot.diff(t) == Zero
    assert fdot._diff(t) == Zero
    assert fdot.diff(s) == D(f, derivs={s: 3, t: 1}, vals={t: t0})
    with pytest.raises(TypeError):
        fdot.diff(2)
    with pytest.raises(TypeError):
        fdot._diff(2)


@pytest.mark.parametrize(
    'val',
    [
        1,
        1.5,
        1j,
        np.int64(1),
        np.float64(1.5),
        np.complex128(1j),
        sympy.Integer(1),
        sympy.pi,
        One,
    ],
)
def test_quantum_derivative_evaluated_at_number(val):
    """Test the symbols of a QuantumDerivative, evaluated at a number"""
    x, y, x0 = symbols('x, y, x_0')
    A = OperatorSymbol("A", x, hs=0)
    dA = OperatorDerivative(A, derivs={x: 1}, vals={x: val})
    assert dA.free_symbols == set()
    assert dA.bound_symbols == {x}
    assert dA.all_symbols == {x}
    assert dA.diff(x) == ZeroOperator

    A = OperatorSymbol("A", x, y, hs=0)
    dA = OperatorDerivative(A, derivs={x: 1}, vals={x: val})
    dAdy = OperatorDerivative(A, derivs={x: 1, y: 1}, vals={x: val})
    assert dA.free_symbols == {y}
    assert dA.bound_symbols == {x}
    assert dA.all_symbols == {x, y}
    assert dA.diff(y) == dAdy
    B = OperatorSymbol("B", hs=0)
    assert (dA + B).free_symbols == {y}
    assert (dA + B).diff(y) == dAdy

    # mix of a number and a symbolic value
    dA = dAdy.evaluate_at({y: x0 + 1})
    assert dA.free_symbols == {x0}
    assert dA.bound_symbols == {x, y}


def test_quantum_derivative_evaluated_at_expression():
    """Test the derivative and the series expansion of a QuantumDerivative
    that is evaluated at a point that depends on a symbol"""
    x, y, z, x0 = symbols('x, y, z, x_0')
    A = OperatorSymbol("A", x, y, hs=0)
    D = OperatorDerivative
    dA = A.diff(x)

    # the value depends on a symbol that `A` may also depend on
    for val, sym in (
        (y, y),
        (y**2, y),
        (ScalarValue(y) + 2, y),
        (z + 1, z),
        (y * z, y),
        (y * z, z),
    ):
        expr = dA.evaluate_at({x: val})
        assert expr.diff(sym) == D(expr, derivs={sym: 1})
        assert expr.diff(sym, n=2) == D(expr, derivs={sym: 2})
        assert expr.diff(x) == ZeroOperator
    expr = dA.evaluate_at({x: y**2})
    assert expr.series_expand(y, about=3, order=2) == (
        D(OperatorSymbol("A", x, 3, hs=0), derivs={x: 1}, vals={x: 9}),
        D(expr, derivs={y: 1}, vals={y: 3}),
        D(expr, derivs={y: 2}, vals={y: 3}) / 2,
    )

    # the value depends on the bound symbol
    for val in (x, x**2, x + y):
        expr = dA.evaluate_at({x: val})
        assert x in expr.free_symbols
        assert expr.diff(x) == D(expr, derivs={x: 1})
        assert expr.diff(x, n=2) == D(expr, derivs={x: 2})
    expr = dA.evaluate_at({x: x**2})
    assert expr.diff(y) == D(A, derivs={x: 1, y: 1}, vals={x: x**2})
    assert expr.series_expand(x, about=x0, order=2) == (
        D(A, derivs={x: 1}, vals={x: x0**2}),
        D(expr, derivs={x: 1}, vals={x: x0}),
        D(expr, derivs={x: 2}, vals={x: x0}) / 2,
    )

    # the value depends on another symbol of the derivative
    expr = dA.diff(y).evaluate_at({x: y**2})
    assert expr.diff(y) == D(expr, derivs={y: 1})
    assert expr.series_expand(y, about=3, order=1) == (
        D(A, derivs={x: 1, y: 1}, vals={x: 9, y: 3}),
        D(expr, derivs={y: 1}, vals={y: 3}),
    )


def test_quantum_derivative_evaluated_at_other_symbol(MyScalarFunc):
    """Test evaluating a derivative for a symbol of the operand that is not a
    symbol of the derivative"""
    x, y, z, x0 = symbols('x, y, z, x_0')
    for f in (
        lambda *args: OperatorSymbol("A", *args, hs=0),
        lambda *args: KetSymbol("Psi", *args, hs=0),
        lambda *args: SuperOperatorSymbol("S", *args, hs=0),
        lambda *args: MyScalarFunc("f", *args),
    ):
        df = f(x, y).diff(x)
        D = df.__class__

        # a value without `x` can be inserted
        assert df.evaluate_at({y: 3}) == f(x, 3).diff(x)
        assert df.evaluate_at({x: 2, y: x0}) == D(
            f(x, x0), derivs={x: 1}, vals={x: 2}
        )

        # a value with `x` can not
        expr = df.evaluate_at({y: 2 * x})
        assert expr == D(f(x, y), derivs={x: 1}, vals={y: 2 * x})
        assert expr == D.create(f(x, y), derivs={x: 1}, vals={y: 2 * x})
        assert expr == df.substitute({y: 2 * x})
        assert expr.vals == {y: 2 * x}
        assert expr.syms == {x}
        assert expr.free_symbols == {x}
        assert expr.bound_symbols == {y}
        assert expr.diff(y).is_zero
        assert expr.diff(x) == D(expr, derivs={x: 1})
        assert expr.rebuild() == expr
        assert expr.doit() == expr
        expr = df.evaluate_at({x: x0, y: x})
        assert expr == D(f(x, y), derivs={x: 1}, vals={x: x0, y: x})
        assert expr.free_symbols == {x, x0}

        for cls_or_method in (D, D.create):
            with pytest.raises(ValueError):
                cls_or_method(f(x, y), derivs={x: 1}, vals={z: 3})
        with pytest.raises(ValueError):
            df.evaluate_at({z: 3})


def test_quantum_derivative_dummy_free_symbols():
    """Test that an evaluated derivative depends on any dummy symbol of the
    user"""
    x = symbols('x')
    d, e = sympy.Dummy('d'), sympy.Dummy('e')
    dA = OperatorSymbol("A", x, d, hs=0).diff(x)
    expr = dA.evaluate_at({x: 1})
    assert expr.free_symbols == {d}
    assert expr.diff(d) == dA.diff(d).evaluate_at({x: 1})
    assert dA.evaluate_at({x: e}).free_symbols == {d, e}
    assert dA.diff(d).evaluate_at({d: 1}).free_symbols == {x}
    # the internal dummy symbols must not occur in any other symbol
    t = IndexedBase('t')
    i = IdxSym('i')
    dA = OperatorSymbol("A", t[i], i, d, hs=0).diff(i)
    assert dA.evaluate_at({i: 1}).free_symbols == {t.args[0], d}


def test_quantum_derivative_rebuild_without_symbol():
    """Test that a rule may remove an evaluated symbol from the operand"""
    x, y = symbols('x, y')
    hs = LocalSpace(0)
    A = OperatorSymbol("A", x, y, hs=hs)
    expr = A.diff(x).evaluate_at({y: x})
    result = expr.apply_rule(
        pattern(OperatorSymbol, 'A', wc('a'), wc('b'), hs=hs),
        lambda a, b: OperatorSymbol("B", a, hs=hs),
    )
    assert result == OperatorSymbol("B", x, hs=hs).diff(x)


def test_create_derivative_explicit_vals():
    """Test that `vals` is respected if the derivative is explicit"""
    x, y = symbols('x, y')
    A = OperatorSymbol("A", hs=0)
    create = OperatorDerivative.create
    assert create(x**2 * A, derivs={x: 1}, vals={x: 3}) == 6 * A
    assert create(x**2 * A, derivs={x: 1}, vals={x: y}) == 2 * y * A
    assert create(x**2 * A, derivs={x: 1}) == 2 * x * A


def test_quantum_derivative_nonatomic_free_symbols(MyScalarFunc):
    """Test the free_symbols of an evaluated derivative for non-atomic
    symbols"""
    s = IndexedBase('s')
    t = IndexedBase('t')
    i = IdxSym('i')
    j = IdxSym('j')
    t0 = symbols('t_0', real=True)
    f = MyScalarFunc("f", s[i], t[j])
    fdot = f.diff(s[i], n=2).diff(t[j]).evaluate_at({t[j]: t0})
    assert fdot == fdot.__class__(
        f, derivs={s[i]: 2, t[j]: 1}, vals={t[j]: t0}
    )
    assert fdot.kwargs == OrderedDict(
        [('derivs', ((s[i], 2), (t[j], 1))), ('vals', ((t[j], t0),))]
    )
    assert fdot.derivs == {s[i]: 2, t[j]: 1}
    assert fdot.syms == {s[i], t[j]}
    assert fdot.vals == {t[j]: t0}
    assert fdot.free_symbols == set([s.args[0], s[i], i, t0])
    assert fdot.bound_symbols == set([t.args[0], j, t[j]])
    assert fdot.all_symbols == set(
        [s.args[0], t.args[0], t0, i, j, s[i], t[j]]
    )
    assert fdot.diff(s[i]).n == 4
    assert fdot.diff(t[j]) == Zero

    f = MyScalarFunc("f", s[i], t[j], j)  # additional argument j
    fdot = f.diff(s[i], n=2).diff(t[j]).evaluate_at({t[j]: t0})
    assert fdot.free_symbols == set([s.args[0], i, j, s[i], t0])
    assert fdot.bound_symbols == set([t.args[0], j, t[j]])


def test_abstract_taylor_series(MyScalarFunc):
    """Test a series expansion that is the abstract Taylor series only"""
    s = IndexedBase('s')
    t = IndexedBase('t')
    i = IdxSym('i')
    j = IdxSym('j')
    t0 = symbols('t_0', real=True)
    f = MyScalarFunc("f", s[i], t[j])

    series = f.series_expand(t[j], about=0, order=3)
    assert isinstance(series[0], MyScalarFunc)
    assert isinstance(series[1], QuantumDerivative)
    assert isinstance(series[2], ScalarTimes)
    D = series[1].__class__
    assert series[0] == MyScalarFunc("f", s[i], 0)
    assert series[1] == D(f, derivs={t[j]: 1}, vals={t[j]: 0})
    assert series[2] == D(f, derivs={t[j]: 2}, vals={t[j]: 0}) / 2
    assert series[3] == D(f, derivs={t[j]: 3}, vals={t[j]: 0}) / 6

    series = f.series_expand(t[j], about=t0, order=3)
    assert series[0] == MyScalarFunc("f", s[i], t0)
    assert series[1] == D(f, derivs={t[j]: 1}, vals={t[j]: t0})
    assert series[2] == D(f, derivs={t[j]: 2}, vals={t[j]: t0}) / 2
    assert series[3] == D(f, derivs={t[j]: 3}, vals={t[j]: t0}) / 6


def test_series_expand_derivative():
    """Test the series expansion of a derivative"""
    x, y, z, x0 = symbols('x, y, z, x_0')
    A = OperatorSymbol("A", x, y, hs=0)
    D = OperatorDerivative
    dA = A.diff(x)

    # with respect to the symbol of the derivative
    series = dA.series_expand(x, about=x0, order=2)
    assert series == (
        D(A, derivs={x: 1}, vals={x: x0}),
        D(A, derivs={x: 2}, vals={x: x0}),
        D(A, derivs={x: 3}, vals={x: x0}) / 2,
    )
    series_A = A.series_expand(x, about=x0, order=3)
    assert series == tuple((n + 1) * series_A[n + 1] for n in range(3))

    # with respect to another symbol
    series = dA.series_expand(y, about=x0, order=2)
    assert series == (
        D(OperatorSymbol("A", x, x0, hs=0), derivs={x: 1}),
        D(A, derivs={x: 1, y: 1}, vals={y: x0}),
        D(A, derivs={x: 1, y: 2}, vals={y: x0}) / 2,
    )

    # about a point that contains the symbol of the derivative
    series = dA.series_expand(y, about=x, order=2)
    assert series == (
        D(A, derivs={x: 1}, vals={y: x}),
        D(A, derivs={x: 1, y: 1}, vals={y: x}),
        D(A, derivs={x: 1, y: 2}, vals={y: x}) / 2,
    )

    # no dependency on the expansion parameter
    zeros = (ZeroOperator, ZeroOperator)
    assert dA.series_expand(z, about=0, order=2) == (dA, *zeros)
    dA0 = dA.evaluate_at({x: x0})
    assert dA0.series_expand(x, about=0, order=2) == (dA0, *zeros)


def _assert_series_matches_doit(expr, param, about, order):
    """Check the series of `expr` against that of the explicit `expr.doit()`"""
    series = expr.series_expand(param, about, order)
    expected = expr.doit().series_expand(param, about, order)
    assert len(series) == len(expected) == order + 1
    for c, c_expected in zip(series, expected):
        diff = (c.doit() - c_expected).expand().simplify_scalar()
        assert diff.is_zero


def test_series_expand_indexed_sum():
    """Test the series expansion of indexed sums"""
    x, x0 = symbols('x, x_0')
    i = IdxSym('i')
    hs = LocalSpace(0, dimension=5)
    ket = BasisKet(FockIndex(i), hs=hs)
    A = OperatorSymbol("A", i, hs=0)
    C = OperatorSymbol("C", x, i, hs=0)
    sum_i = Sum(i, 0, 2)

    assert sum_i(x * ket).series_expand(x, 0, 1) == (ZeroKet, sum_i(ket))
    assert sum_i((x + i) ** 2 * A).series_expand(x, 0, 3) == (
        sum_i(i**2 * A),
        sum_i(2 * i * A),
        sum_i(A),
        ZeroOperator,
    )
    assert sum_i((x + i) ** 2).series_expand(x, 0, 3) == (
        sum_i(i**2),
        sum_i(2 * i),
        3,
        Zero,
    )
    # A sum with infinitely many terms is expanded term by term
    hs_inf = LocalSpace(1)
    ket_inf = BasisKet(FockIndex(i), hs=hs_inf)
    assert Sum(i, hs_inf)(sympy.exp(x * i) * ket_inf).series_expand(
        x, 0, 1
    ) == (Sum(i, hs_inf)(ket_inf), Sum(i, hs_inf)(i * ket_inf))

    for expr in (
        sum_i(sympy.exp(x * i) * ket),
        sum_i(sympy.exp(x * i) * ket * ket.dag()),
        sum_i((x + i) ** 3),
        sum_i((x + i) * C),
        # products that add up several indexed sums in one order
        (1 + x) * sum_i(x * ket),
        sympy.exp(x) * sum_i(sympy.exp(x * i) * ket),
        OperatorSymbol("B", x, hs=0) * sum_i((x + i) * A),
    ):
        _assert_series_matches_doit(expr, x, about=0, order=3)
        _assert_series_matches_doit(expr, x, about=x0, order=2)


def test_series_expand_indexed_sum_bound_symbols():
    """Test that the index of a sum is not confused with the same symbol in the
    arguments of the series expansion"""
    x = symbols('x')
    i = IdxSym('i')
    i_prime = i.incr_primed()
    hs = LocalSpace(0, dimension=5)

    def ket(i):
        return BasisKet(FockIndex(i), hs=hs)

    expr = Sum(i, 0, 2)((x + i) * ket(i))
    assert expr.series_expand(x, about=i, order=1) == (
        Sum(i_prime, 0, 2)((i + i_prime) * ket(i_prime)),
        Sum(i_prime, 0, 2)(ket(i_prime)),
    )
    assert expr.series_expand(i, about=0, order=1) == (
        Sum(i_prime, 0, 2)((x + i_prime) * ket(i_prime)),
        ZeroKet,
    )


def test_indexed_sum_times_free_index():
    """Test that no product of an indexed sum with another factor captures a
    free index in either of the factors"""
    i, j = symbols('i, j', cls=IdxSym)
    x, y = symbols('x, y')

    def op(label, *args, hs=0):
        return OperatorSymbol(label, *args, hs=hs)

    def ket(label, *args, hs=0):
        return KetSymbol(label, *args, hs=hs)

    def sum_i(term):
        return Sum(i, 0, 2)(term)

    def sum_j(term):
        return Sum(j, 0, 2)(term)

    def explicit(expr):
        return expr.doit([IndexedSum]).expand().simplify_scalar(sympy.expand)

    braket = ket('Phi', i, hs=1).dag() * ket('Chi', hs=1)
    ket_1 = ket('Psi', i, j, hs=1)
    super_op = SPre(op('C', i)) * SPost(op('D', i))
    for a, b in (
        # scalars
        (sum_i(i + 1), braket),
        (braket, sum_i(i + 1)),
        (sum_i(i + j), sum_j(i * j)),
        # operators
        (sum_i(i + 1), op('B', i)),
        (sum_i(op('A', i)), op('B', i)),
        (op('B', i), sum_i(op('A', i))),
        (sum_i(op('A', i)).dag(), op('B', i).dag()),
        (sum_i(op('A', i)), sum_j(op('B', i, j))),
        (sum_i(op('A', i, j)), sum_j(op('B', j))),
        (super_op, sum_i(op('A', i))),
        # operators and states
        (sum_i(op('A', i)), ket('Psi', i)),
        (op('A', i), sum_i(ket('Psi', i))),
        (ket('Psi', i).dag(), sum_i(op('A', i))),
        (sum_i(ket('Psi', i)).dag(), op('A', i)),
        (sum_i(op('A', i, j)), sum_j(ket('Psi', i, j))),
        # states
        (sum_i(ket('Psi', i)), ket_1),
        (ket_1, sum_i(ket('Psi', i))),
        (sum_i(ket('Psi', i, j)), sum_j(ket_1)),
        (sum_i(ket('Psi', i)).dag(), ket_1.dag()),
        (sum_i(ket('Psi', i)), ket('Phi', i).dag()),
        (ket('Phi', i), sum_i(ket('Psi', i)).dag()),
        (sum_i(ket('Psi', i, j)), sum_j(ket('Phi', i, j)).dag()),
        (sum_i(ket('Psi', i)).dag(), ket('Phi', i)),
        (ket('Phi', i).dag(), sum_i(ket('Psi', i))),
        (sum_i(ket('Psi', i, j)).dag(), sum_j(ket('Phi', i, j))),
    ):
        expr = a * b
        assert expr.free_symbols == a.free_symbols | b.free_symbols
        expected = a.doit([IndexedSum]) * b.doit([IndexedSum])
        assert explicit(expr) == explicit(expected)

    # the prefactor of an inner sum
    expr = sum_i((i + j) * sum_j(op('A', i, j)))
    assert expr.free_symbols == {j}
    assert explicit(expr) == explicit(
        sum_i((i + j) * sum_j(op('A', i, j)).doit())
    )

    # derivatives at a point have bound symbols that are not index symbols
    term = op('C', x).diff(x).evaluate_at({x: y})
    for a, b in (
        (sum_i((x + i) ** 2), term),
        (sum_i(op('A', i)), term),
    ):
        expr = a * b
        assert isinstance(expr, OperatorIndexedSum)
        assert expr.ranges == a.ranges
        assert expr.term == a.term * b


def test_quantum_symbols_with_symargs():
    """Test properties and behavior of symbols with scalar arguments,
    through the example of an OperatorSymbol"""
    t = IndexedBase('t')
    i = IdxSym('i')
    j = IdxSym('j')
    alpha, beta = symbols('alpha, beta')
    A = OperatorSymbol("A", t[i], (alpha + 1) ** 2, hs=0)
    assert A.label == 'A'
    assert len(A.args) == 3
    assert A.kwargs == {'hs': LocalSpace('0')}
    assert A._get_instance_key(A.args, A.kwargs) == (
        OperatorSymbol,
        'A',
        t[i],
        (alpha + 1) ** 2,
        ('hs', A.space),
    )
    A_beta = OperatorSymbol("A", beta, (alpha + 1) ** 2, hs=0)
    assert A != A_beta
    assert A.substitute({t[i]: beta}) == A_beta
    half = sympy.sympify(1) / 2
    assert A.sym_args == (t[i], (alpha + 1) ** 2)
    assert A.free_symbols == {symbols('t'), i, t[i], alpha}
    assert len(A.bound_symbols) == 0
    assert A.simplify_scalar(sympy.expand) == OperatorSymbol(
        "A", t[i], alpha**2 + 2 * alpha + 1, hs=0
    )
    assert A.diff(beta) == ZeroOperator
    for A_t in (A, OperatorSymbol("A", t[i], i, j, hs=0)):
        assert A_t.diff(t[j]) == KroneckerDelta(i, j) * A_t.diff(t[i])
    assert A.diff(alpha) == OperatorDerivative(A, derivs=((alpha, 1),))
    assert A.expand() == A
    series = A.series_expand(t[i], about=beta, order=2)
    assert len(series) == 3
    assert series[0] == OperatorSymbol("A", beta, (alpha + 1) ** 2, hs=0)
    assert series[2] == half * OperatorDerivative(
        A, derivs=((t[i], 2),), vals=((t[i], beta),)
    )


def test_quantum_symbols_with_indexedhs():
    """Test the free_symbols method for objects that have a Hilbert space with a
    sybmolic label, for the example of an OperatorSymbol"""
    i, j = symbols('i, j', cls=IdxSym)
    hs_i = LocalSpace(StrLabel(i))
    hs_j = LocalSpace(StrLabel(j))
    A = OperatorSymbol("A", hs=hs_i * hs_j)
    assert A.free_symbols == {i, j}
    expr = Create(hs=hs_i) * Destroy(hs=hs_i)
    assert expr.free_symbols == {
        i,
    }


@pytest.mark.parametrize(
    'term, zero',
    [
        (lambda i: ScalarValue(i), Zero),
        (lambda i: LocalSigma(FockIndex(i), 0, hs=0), ZeroOperator),
        (lambda i: BasisKet(FockIndex(i), hs=0), ZeroKet),
    ],
)
def test_doit_empty_sum(term, zero):
    """Test that writing out a sum without terms gives zero"""
    i, j = symbols('i, j', cls=IdxSym)
    for args in [(2, 1), (1, 2, -1), ([],)]:
        expr = Sum(i, *args)(term(i))
        assert expr.doit() is zero
        assert expr.doit(indices=[i]) is zero
        # with an additional non-empty range
        expr = Sum(j, 0, 2)(Sum(i, *args)(j * term(i)))
        assert expr.doit() is zero
        assert expr.doit(indices=[i]) is zero
        assert expr.doit(indices=[i, j]) is zero
    assert Sum(i, 0, 2)(term(i)).doit(max_terms=0) is zero
    term_3 = Sum(i, 3, 3)(term(i)).doit()
    assert (term_3 + Sum(i, 2, 1)(term(i))).doit() == term_3


def test_factor_for_space_non_commuting():
    """Test that the two parts of a product, multiplied with each other, are
    always equal to the product.
    """
    i = symbols('i', cls=IdxSym)
    h1, h2, h3 = LocalSpace(1), LocalSpace(2), LocalSpace(3)
    A = OperatorSymbol('A', hs=h1 * h3)
    B = OperatorSymbol('B', hs=h3)
    C = OperatorSymbol('C', hs=h2)
    D = OperatorSymbol('D', hs=h1)
    E = OperatorSymbol('E', hs=LocalSpace(StrLabel(i)))
    II = IdentityOperator
    for factors, spc, expected in [
        ((A, B), h1, (A, B)),
        ((B, A), h1, (B * A, II)),
        ((B, A, B, D), h1, (B * A * D, B)),
        ((C, B, A), h1, (B * A, C)),
        ((C, B, A), h2, (C, B * A)),
        ((D, B, C), h1 * h2, (D * C, B)),
        ((B, A), FullSpace, (B * A, II)),
        ((B, A), TrivialSpace, (II, B * A)),
        # `h1` could be the space of `E`
        ((D, E), h1, (D, E)),
        ((E, D), h1, (E * D, II)),
    ]:
        product = OperatorTimes.create(*factors)
        on_spc, not_on_spc = product.factor_for_space(spc)
        assert (on_spc, not_on_spc) == expected
        assert on_spc * not_on_spc == product

    # `SPre` and `SPost` always commute
    product = SPost(B) * SPre(B) * SPre(A)
    assert product.factor_for_space(h1) == (SPre(B * A), SPost(B))
    S = SuperOperatorSymbol('S', hs=h3)
    product = S * SPost(B) * SPre(A)
    assert product.factor_for_space(h1) == (S * SPre(A), SPost(B))
    product = SPost(B) * S * SPre(A)
    assert product.factor_for_space(h1) == (product, IdentitySuperOperator)
