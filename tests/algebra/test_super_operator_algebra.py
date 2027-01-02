import unittest

import pytest
from sympy import I
from sympy import S as sympy_S
from sympy import conjugate, symbols

from qalgebra.core.hilbert_space_algebra import LocalSpace, TrivialSpace
from qalgebra.core.operator_algebra import (
    IdentityOperator,
    LocalSigma,
    OperatorPlusMinusCC,
    OperatorSymbol,
    OperatorTrace,
    ZeroOperator,
)
from qalgebra.core.scalar_algebra import One, ScalarValue, Zero
from qalgebra.core.super_operator_algebra import (
    IdentitySuperOperator,
    ScalarTimesSuperOperator,
    SPost,
    SPre,
    SuperAdjoint,
    SuperOperator,
    SuperOperatorPlus,
    SuperOperatorSymbol,
    SuperOperatorTimes,
    SuperOperatorTimesOperator,
    ZeroSuperOperator,
    anti_commutator,
    commutator,
    lindblad,
    liouvillian,
)
from qalgebra.library.fock_operators import Create, Destroy
from qalgebra.pattern_matching import ProtoExpr, pattern_head, wc


class TestSuperOperatorCreation(unittest.TestCase):
    def testIdentity(self):
        assert SuperOperatorSymbol("a", hs=1) == SuperOperatorSymbol("a", hs=1)

    def testMatch(self):

        A = wc("A", head=SuperOperator)
        a = SuperOperatorSymbol("a", hs="hs")
        b = SuperOperatorSymbol("b", hs="hs")
        b2 = SuperOperatorSymbol("b", hs="hs")

        assert b == b2
        assert A.match(a)
        assert A.match(a)['A'] == a
        assert A.match(b)
        assert A.match(b)['A'] == b

        expr = ProtoExpr(args=[b, b], kwargs={})
        pat = pattern_head(A, A)
        assert pat.match(expr)
        assert pat.match(expr)['A'] == b

        expr = ProtoExpr(args=[b, b2], kwargs={})
        pat = pattern_head(A, A)
        assert pat.match(expr)
        assert pat.match(expr)['A'] == b


class TestSuperOperatorAddition(unittest.TestCase):
    def testAdditionToScalar(self):
        hs = LocalSpace("hs")
        a = SuperOperatorSymbol("a", hs=hs)
        id = IdentitySuperOperator
        assert a + 0 == a
        assert 0 + a == a
        assert 1 + a + 1 == a + 2
        assert a + 2 == SuperOperatorPlus(ScalarTimesSuperOperator(2, id), a)

    def testAdditionToSuperOperator(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = SuperOperatorSymbol("a", hs=h1)
        b = SuperOperatorSymbol("b", hs=h2)
        assert a + b == b + a
        assert a + b == SuperOperatorPlus(a, b)
        assert (a + b).space == h1 * h2

    def testSubtraction(self):
        hs = LocalSpace("hs")
        a = SuperOperatorSymbol("a", hs=hs)
        b = SuperOperatorSymbol("b", hs=hs)
        z = ZeroSuperOperator
        assert a - a == z
        assert a - b == SuperOperatorPlus(a, ScalarTimesSuperOperator(-1, b))

    def testHilbertSpace(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = SuperOperatorSymbol("a", hs=h1)
        b = SuperOperatorSymbol("b", hs=h2)
        assert (a + b).space == h1 * h2

    def testCommutativity(self):
        h1 = LocalSpace("h1")
        assert SuperOperatorSymbol("A", hs=h1) + SuperOperatorSymbol(
            "B", hs=h1
        ) == (
            SuperOperatorSymbol("B", hs=h1) + SuperOperatorSymbol("A", hs=h1)
        )


class TestSuperOperatorTimes(unittest.TestCase):
    def testIdentity(self):
        h1 = LocalSpace("h1")
        a = SuperOperatorSymbol("a", hs=h1)
        id = IdentitySuperOperator
        assert a * id == a
        assert id * a == a

    def testOrdering(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = SuperOperatorSymbol("a", hs=h1)
        b = SuperOperatorSymbol("b", hs=h2)
        c = SuperOperatorSymbol("c", hs=h2)
        dpre = SPre(SuperOperatorSymbol("d", hs=h1))
        epre = SPre(SuperOperatorSymbol("e", hs=h1))
        dpost = SPost(SuperOperatorSymbol("d", hs=h1))
        epost = SPost(SuperOperatorSymbol("e", hs=h1))

        assert a * b == SuperOperatorTimes(a, b)
        assert b * a == a * b
        assert c * a * b * c * a == SuperOperatorTimes(a, a, c, b, c)

    def testSPreSPostRules(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        d = OperatorSymbol("d", hs=h1)
        e = OperatorSymbol("e", hs=h1)
        dpre = SPre(d)
        epre = SPre(e)
        dpost = SPost(d)
        epost = SPost(e)
        assert dpre * epre == SPre(d * e)
        assert dpost * epost == SPost(e * d)
        assert dpost * epre == SPre(e) * SPost(d)

    def testHilbertSpace(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = SuperOperatorSymbol("a", hs=h1)
        b = SuperOperatorSymbol("b", hs=h2)
        assert a.space == h1
        assert (a * b).space == h1 * h2

    def testCommutativity(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = SuperOperatorSymbol("a", hs=h1)
        b = SuperOperatorSymbol("b", hs=h2)
        assert a * b == b * a


class TestScalarTimesSuperOperator(unittest.TestCase):
    def testZeroOne(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = SuperOperatorSymbol("a", hs=h1)
        b = SuperOperatorSymbol("b", hs=h2)
        z = ZeroSuperOperator

        assert a + a == 2 * a
        assert a * 1 == a
        assert 1 * a == a
        assert a * 5 == ScalarTimesSuperOperator(5, a)
        assert 5 * a == a * 5
        assert 2 * a * 3 == 6 * a
        assert a * 5 * b == ScalarTimesSuperOperator(5, a * b)
        assert a * (5 * b) == ScalarTimesSuperOperator(5, a * b)

        assert 0 * a == z
        assert a * 0 == z
        assert 10 * z == z

    def testEquality(self):
        h1 = LocalSpace("h1")
        a = SuperOperatorSymbol("a", hs=h1)
        assert 5 * a == ScalarTimesSuperOperator(5, a)

    def testScalarCombination(self):
        a = SuperOperatorSymbol("a", hs="h1")
        assert a + a == 2 * a
        assert 3 * a + 4 * a == 7 * a

    def testHilbertSpace(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = SuperOperatorSymbol("a", hs=h1)
        b = SuperOperatorSymbol("b", hs=h2)
        assert (5 * (a * b)).space == h1 * h2


class TestSuperOperatorTimesOperator(unittest.TestCase):
    def testZeroOne(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = OperatorSymbol("a", hs=h1)
        B = SuperOperatorSymbol("B", hs=h2)
        z = ZeroSuperOperator
        one = IdentitySuperOperator

        assert one * a == a
        assert z * a == ZeroOperator
        # self.assertEqual(B * a, a * (B * IdentityOperator))

    def testEqual2(self):
        h1 = LocalSpace("h1")
        A = SuperOperatorSymbol("A", hs=h1)
        a = OperatorSymbol("a", hs=h1)

        OTO = SuperOperatorTimesOperator(A, a)
        assert A * a == OTO

    def testCombination(self):

        h1 = LocalSpace("h1")
        a = OperatorSymbol("a", hs=h1)
        A = SuperOperatorSymbol("A", hs=h1)
        B = SuperOperatorSymbol("B", hs=h1)
        assert A * (B * a) == (A * B) * a

    def testHilbertSpace(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = SuperOperatorSymbol("a", hs=h1)
        b = SuperOperatorSymbol("b", hs=h2)
        assert (5 * (a * b)).space == h1 * h2


def test_scalar_times_superoperator_adjoint():
    """Test the adjoint of a scaled superoperator"""
    S = SuperOperatorSymbol('S', hs=0)
    assert (2j * S).adjoint() == -2j * S.adjoint()


def test_adjoint_spre_spost():
    """Test that the adjoint is the Hilbert-Schmidt adjoint"""
    z = symbols('z')
    A, B = (OperatorSymbol(label, hs=0) for label in 'AB')
    A_dag, B_dag = A.dag(), B.dag()
    S = SuperOperatorSymbol('S', hs=0)
    for cls in (SPre, SPost):
        assert cls(A).dag() == cls(A_dag)
        assert cls(A).dag().dag() == cls(A)
        assert SuperAdjoint.create(cls(A)) == cls(A_dag)
        assert (S * cls(A)).dag() == cls(A_dag) * S.dag()
        expr = cls(A + z * B)
        assert expr.dag() == cls(A_dag + conjugate(z) * B_dag)
        assert expr.dag().expand() == expr.expand().dag()
        # the operand may be an instance that `create` would simplify
        assert cls(z * A).dag() == conjugate(z) * cls(A_dag)
    assert (SPre(A) * SPost(B)).dag() == SPre(A_dag) * SPost(B_dag)
    # this is not the adjoint of the resulting operator
    assert SPre(A).dag() * B == A_dag * B
    assert (SPre(A) * B).dag() == B_dag * A_dag
    assert (SPost(A) * B).dag() == A_dag * B_dag


def test_adjoint_liouvillian():
    """Test that the adjoint generates the dynamics in the Heisenberg
    picture"""
    hs = LocalSpace(0)
    a = Destroy(hs=hs)
    H = a.dag() * a
    L1, L2, O = (OperatorSymbol(s, hs=hs) for s in ('L1', 'L2', 'O'))
    assert (-I * commutator(H)).dag() == I * commutator(H)
    expected = I * commutator(H, O)
    for L in (L1, L2):
        L_dag = L.dag()
        expected += L_dag * O * L - anti_commutator(L_dag * L, O) / 2
    res = liouvillian(H, [L1, L2]).dag() * O
    assert (res - expected).expand() == ZeroOperator


@pytest.mark.parametrize('cls', [SPre, SPost])
def test_diff_adjoint_spre_spost(cls):
    """Test that the derivative of an unevaluated adjoint is consistent with
    that of the explicit form"""
    z = symbols('z')
    A, B = (OperatorSymbol(label, hs=0) for label in 'AB')
    for coeff in (z, conjugate(z)):
        sop = cls(A + coeff * B)
        expected = conjugate(coeff).diff(z) * cls(B.dag())
        assert sop.dag().diff(z) == expected
        assert SuperAdjoint(sop).diff(z) == expected


@pytest.mark.parametrize('zero', [0, 0.0, sympy_S.Zero, Zero, ZeroOperator])
def test_commutator_with_zero(zero):
    """Test that a zero is not treated as a missing second argument"""
    A = OperatorSymbol('A', hs=1)
    assert commutator(A, zero) is ZeroOperator
    assert commutator(zero, A) is ZeroOperator
    assert anti_commutator(A, zero) is ZeroOperator
    assert anti_commutator(zero, A) is ZeroOperator


def test_commutator_with_scalars():
    """Test that (anti-)commutators of two numbers are numbers"""
    assert commutator(2, 0) == 0
    assert commutator(0, 0) == 0
    assert anti_commutator(2, 0) == 0
    assert anti_commutator(2, 3) == 12


def test_commutator_superoperator():
    """Test the superoperators returned without a second argument"""
    A = OperatorSymbol('A', hs=1)
    B = OperatorSymbol('B', hs=1)
    assert commutator(A) == commutator(A, None) == SPre(A) - SPost(A)
    assert anti_commutator(A) == SPre(A) + SPost(A)
    assert anti_commutator(A, None) == SPre(A) + SPost(A)
    assert (commutator(A) * B).expand() == commutator(A, B)
    assert (anti_commutator(A) * B).expand() == anti_commutator(A, B)


@pytest.mark.parametrize(
    'scalar', [3, 2.5, 2j, symbols('x'), ScalarValue(3), One, 0, Zero]
)
def test_commutator_superoperator_of_scalar(scalar):
    """Test the superoperators for a scalar without a second argument"""
    B = OperatorSymbol('B', hs=1)
    assert commutator(scalar) is ZeroSuperOperator
    assert commutator(scalar) * B == commutator(scalar, B) == ZeroOperator
    expr = anti_commutator(scalar)
    assert isinstance(expr, SuperOperator)
    assert expr == 2 * scalar * IdentitySuperOperator
    assert expr * B == anti_commutator(scalar, B) == 2 * scalar * B
    assert liouvillian(scalar) is ZeroSuperOperator


@pytest.mark.parametrize('cls', [SPre, SPost])
def test_spre_spost_of_scalar(cls):
    """Test that a scalar stands for a multiple of the identity"""
    B = OperatorSymbol('B', hs=1)
    for scalar in (3, 2.5, symbols('x'), ScalarValue(3)):
        expr = cls.create(scalar)
        assert expr == scalar * IdentitySuperOperator
        assert expr == cls.create(scalar * IdentityOperator)
        assert expr.space == TrivialSpace
        assert expr * B == scalar * B
    assert cls.create(1) is cls.create(One) is IdentitySuperOperator
    assert cls.create(0) is cls.create(Zero) is ZeroSuperOperator


def test_commutator_superoperator_simplified():
    """Test that superoperators are simplified when they are created"""
    A = OperatorSymbol('A', hs=1)
    x = symbols('x', real=True)
    pre, post = SPre(A), SPost(A)
    for coeff in (2, x):
        assert commutator(coeff * A) == coeff * pre - coeff * post
        assert anti_commutator(coeff * A) == coeff * pre + coeff * post
        assert (
            lindblad(coeff * A).expand() == (coeff**2 * lindblad(A)).expand()
        )
    assert commutator(IdentityOperator) is ZeroSuperOperator
    assert anti_commutator(IdentityOperator) == 2 * IdentitySuperOperator
    assert lindblad(IdentityOperator) is ZeroSuperOperator
    assert liouvillian(2 * IdentityOperator) is ZeroSuperOperator
    assert lindblad(x * A).operands[1] == x**2 * pre * SPost(A.dag())
    assert commutator(x * A).diff(x) == commutator(A)


@pytest.mark.parametrize('cls', [SPre, SPost])
def test_diff_spre_spost(cls):
    """Test that the derivative of `SPre` and `SPost` is the derivative of the
    operator that they multiply with"""
    t, s = symbols('t, s', real=True)
    A_t = OperatorSymbol("A", t, hs=0)
    A_ts = OperatorSymbol("A", t, s, hs=0)
    B = OperatorSymbol("B", hs=0)

    assert cls(A_t).diff(t) == cls(A_t.diff(t))
    assert cls(A_t).diff(t, n=2) == cls(A_t.diff(t, n=2))
    assert cls(A_t).diff(t).diff(t) == cls(A_t).diff(t, n=2)
    assert cls(A_ts).diff(t).diff(s) == cls(A_ts).diff(s).diff(t)
    assert cls(A_t).diff(s) == ZeroSuperOperator
    assert cls(t * B).diff(t) == cls(B)
    assert cls(t**2 * A_t + B).diff(t) == (
        2 * t * cls(A_t) + t**2 * cls(A_t.diff(t))
    )
    assert cls(A_t).diff(t) * B == (cls(A_t) * B).diff(t)
    assert (cls(A_t) * cls(A_t)).diff(t) == (
        cls(A_t) * cls(A_t.diff(t)) + cls(A_t.diff(t)) * cls(A_t)
    )
    assert commutator(A_t).diff(t) == commutator(A_t.diff(t))

    deriv_at_0 = A_t.diff(t).evaluate_at({t: 0})
    assert cls(A_t).diff(t).substitute({A_t.diff(t): deriv_at_0}) == (
        cls(deriv_at_0)
    )


@pytest.mark.parametrize(
    'z', [symbols('z'), symbols('z', imaginary=True), symbols('z', real=True)]
)
def test_diff_unevaluated_adjoint(z):
    """Test the derivative of adjoints that cannot be written out, if the
    coefficients that depend on the symbol are inside of the adjoint"""
    dz = conjugate(z).diff(z)  # unevaluated unless `z` is real or imaginary
    hs = LocalSpace(0) * LocalSpace(1)
    A, B, C = (OperatorSymbol(label, hs=hs) for label in 'ABC')
    C_z = OperatorSymbol('C', z, hs=hs)
    S = SuperOperatorSymbol('S', hs=hs)
    T = SuperOperatorSymbol('T', hs=hs)

    def tr(op):
        return OperatorTrace.create(op, over_space=LocalSpace(1))

    for coeff, d in ((z, dz), (conjugate(z), 1)):
        op = B + coeff * A
        for expr, expected in (
            (tr(C * op), tr(C * A)),
            (S * op, S * A),
            (S * (T * op), S * (T * A)),
            ((T + coeff * S) * C, S * C),
        ):
            deriv = expr.dag().diff(z)
            assert deriv == d * expected.dag()
            assert deriv == expr.expand().dag().diff(z)
        for expr in ((SPre(op) * S) * C_z, (S * SPost(op) * T) * C_z):
            assert expr.expand() != expr
            assert expr.dag().diff(z) == expr.expand().dag().diff(z)

    # both the operator and its adjoint depend on the symbol
    expr = (S * OperatorPlusMinusCC(B + z * A)).dag()
    expected = dz * (S * A).dag() + (S * A.dag()).dag()
    assert expr.diff(z).doit().expand() == expected


@pytest.mark.parametrize('cls', [SPre, SPost])
@pytest.mark.parametrize('about', [0, 1, symbols('t_0', real=True)])
def test_series_expand_spre_spost(cls, about):
    """Test that the series of `SPre` and `SPost` is the series of the operator
    that they multiply with"""
    t = symbols('t', real=True)
    A_t = OperatorSymbol("A", t, hs=0)
    B = OperatorSymbol("B", hs=0)

    terms = A_t.series_expand(t, about, 2)
    series = cls(A_t).series_expand(t, about, 2)
    assert series == tuple(cls.create(term) for term in terms)
    assert tuple(term * B for term in series) == (
        (cls(A_t) * B).series_expand(t, about, 2)
    )
    assert cls(t * B).series_expand(t, 0, 2) == (
        ZeroSuperOperator,
        cls(B),
        ZeroSuperOperator,
    )


def test_series_expand_superoperator_times_operator():
    """Test that the series of a superoperator applied to an operator takes
    into account that both can depend on the parameter"""
    t = symbols('t', real=True)
    S, T = (SuperOperatorSymbol(name, hs=0) for name in ('S', 'T'))
    S_t = SuperOperatorSymbol("S", t, hs=0)
    A, B = (OperatorSymbol(name, hs=0) for name in ('A', 'B'))
    B_t = OperatorSymbol("B", t, hs=0)

    # only one of the two depends on the parameter
    s0, s1 = S_t.series_expand(t, 0, 1)
    assert (S_t * B).series_expand(t, 0, 1) == (s0 * B, s1 * B)
    b0, b1 = B_t.series_expand(t, 0, 1)
    assert (S * B_t).series_expand(t, 0, 1) == (S * b0, S * b1)
    assert (S * B).series_expand(t, 0, 1) == (S * B, ZeroOperator)

    # both depend on the parameter
    expr = SuperOperatorTimesOperator(S + t * T, A + t * B)
    terms = expr.series_expand(t, 0, 3)
    assert [term.expand() for term in terms[:3]] == [
        S * A,
        S * B + T * A,
        T * B,
    ]
    assert terms[3] == ZeroOperator


def test_product_with_vanishing_factors():
    """Test that a product is zero if some of its factors multiply to zero."""
    hs = LocalSpace(1, dimension=2)
    A = OperatorSymbol('A', hs=hs)
    S = SuperOperatorSymbol('S', hs=2)
    pre = (SPre(Create(hs=hs)), SPre(LocalSigma(1, 0, hs=hs)))
    post = (SPost(LocalSigma(0, 0, hs=hs)), SPost(LocalSigma(1, 1, hs=hs)))
    for zero in (pre, post):
        for factors in [
            zero,
            (*zero, SPost(A)),
            (*zero, SPre(A)),
            (SPre(A), *zero),
            (SPost(A), *zero),
            (S, *zero, SPost(A), S),
        ]:
            assert SuperOperatorTimes.create(*factors) is ZeroSuperOperator
    for factors in [(ZeroSuperOperator, S), (S, ZeroSuperOperator, SPre(A))]:
        assert SuperOperatorTimes.create(*factors) is ZeroSuperOperator


def test_superoperator_times_zero():
    """Test that any superoperator maps zero to zero."""
    x = symbols('x')
    S = SuperOperatorSymbol('S', hs=1)
    S_x = SuperOperatorSymbol('S', x, hs=1)
    A, B = (OperatorSymbol(name, hs=1) for name in ('A', 'B'))
    for sop in [
        S,
        SPre(A),
        SPost(A),
        2 * S,
        S + SPre(A),
        S * S_x,
        SPre(A) * S,
        SPost(A) * S,
        S * SPre(A),
        S * SPost(A),
        SPre(A) * S * SPost(B),
        S.dag(),
        S_x.diff(x),
        IdentitySuperOperator,
        ZeroSuperOperator,
    ]:
        assert sop * ZeroOperator is ZeroOperator
    # operators that vanish only after a simplification
    sig = LocalSigma(0, 1, hs=1)
    assert S * (sig * sig) is ZeroOperator
    assert (S * SPre(sig)) * sig is ZeroOperator
    assert (S * SPost(sig)) * sig is ZeroOperator
    assert (S * B).diff(x) is ZeroOperator
    assert (S_x * B).diff(x) == S_x.diff(x) * B
    assert (S * (x * A)).substitute({x: 0}) is ZeroOperator
