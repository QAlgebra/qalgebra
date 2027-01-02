import pytest
from sympy import I, Symbol, conjugate

from qalgebra.core.hilbert_space_algebra import LocalSpace
from qalgebra.core.operator_algebra import (
    IdentityOperator,
    LocalSigma,
    OperatorPlus,
    OperatorPlusMinusCC,
    OperatorSymbol,
    ZeroOperator,
    rewrite_with_operator_pm_cc,
)
from qalgebra.library.fock_operators import Create, Destroy
from qalgebra.printing import srepr


def test_simple_cc():
    """Test that we can find complex conjugates in a sum directly"""
    hs_c = LocalSpace('c', dimension=3)
    hs_q = LocalSpace('q1', basis=('g', 'e'))
    Delta_1 = Symbol('Delta_1')
    Omega_1 = Symbol('Omega_1')
    g_1 = Symbol('g_1')
    a = Destroy(hs=hs_c)
    a_dag = Create(hs=hs_c)
    sig_p = LocalSigma('e', 'g', hs=hs_q)
    sig_m = LocalSigma('g', 'e', hs=hs_q)
    coeff = (-I / 2) * (Omega_1 * g_1 / Delta_1)
    jc_expr = coeff * (a * sig_p - a_dag * sig_m)

    simplified = rewrite_with_operator_pm_cc(jc_expr)
    assert simplified == coeff * OperatorPlusMinusCC(a * sig_p, sign=-1)
    assert (
        srepr(simplified.term)
        == "OperatorPlusMinusCC(OperatorTimes(Destroy(hs=LocalSpace('c', "
        "dimension=3)), LocalSigma('e', 'g', hs=LocalSpace('q1', "
        "basis=('g', 'e')))), sign=-1)"
    )
    expanded = simplified.doit()
    assert expanded == jc_expr


def test_scalar_coeff_cc():
    """Test that we can find complex conjugates in a sum of
    ScalarTimesOperator"""
    hs_1 = LocalSpace('q1', basis=('g', 'e'))
    hs_2 = LocalSpace('q2', basis=('g', 'e'))
    kappa = Symbol('kappa', real=True)
    a1 = Destroy(hs=hs_1)
    a2 = Destroy(hs=hs_2)

    jc_expr = (
        I / 2 * (2 * kappa * (a1.dag() * a2) - 2 * kappa * (a1 * a2.dag()))
    )

    simplified = rewrite_with_operator_pm_cc(jc_expr)
    assert simplified == I * kappa * OperatorPlusMinusCC(
        a1.dag() * a2, sign=-1
    )
    expanded = simplified.doit()
    assert expanded == I * kappa * (a1.dag() * a2 - a1 * a2.dag())


def test_difference_cc():
    """Test that the difference of an operator and its adjoint is rewritten,
    independently of the order of the two terms in the sum"""
    A = OperatorSymbol('A', hs=1)
    a = Destroy(hs=1)
    b = Destroy(hs=2)

    # the subtracted term comes second, respectively first, in the sum
    assert (A - A.dag()).operands == (A, -A.dag())
    assert (A.dag() - A).operands == (-A, A.dag())

    for op in (A, A.dag(), a, a.dag(), a * b.dag(), a.dag() * b):
        expr = op - op.dag()
        simplified = rewrite_with_operator_pm_cc(expr)
        assert simplified == OperatorPlusMinusCC(op, sign=-1)
        assert simplified.doit() == expr


@pytest.mark.parametrize('coeff', [2, -2, I, 1j, Symbol('z')])
def test_difference_cc_factor(coeff):
    """Test the rewriting inside of a product with a scalar"""
    A = OperatorSymbol('A', hs=1)
    expr = coeff * (A - A.dag())
    simplified = rewrite_with_operator_pm_cc(expr)
    assert simplified == coeff * OperatorPlusMinusCC(A, sign=-1)
    assert simplified.doit().expand() == expr.expand()


def test_difference_cc_imaginary_coeff():
    """Test that conjugate coefficients are included in the operand"""
    A = OperatorSymbol('A', hs=1)
    for coeff in (I, 1j):
        expr = coeff * A - coeff * A.dag()
        simplified = rewrite_with_operator_pm_cc(expr)
        assert simplified == OperatorPlusMinusCC(coeff * A, sign=+1)
        assert simplified.doit() == expr


def test_difference_cc_complex_coeff():
    """Test the difference of two terms with conjugate coefficients,
    independently of the order of the two terms in the sum"""
    A = OperatorSymbol('A', hs=1)
    a = Destroy(hs=1)
    b = Destroy(hs=2)
    for coeff in (Symbol('c'), 1 + I, I * Symbol('c')):
        for op in (A, A.dag(), a, a.dag(), a * b.dag(), a.dag() * b):
            expr = coeff * op - conjugate(coeff) * op.dag()
            simplified = rewrite_with_operator_pm_cc(expr)
            assert isinstance(simplified, OperatorPlusMinusCC)
            assert simplified.kwargs == {'sign': -1}
            assert simplified.doit() == expr
            if coeff != I * Symbol('c'):  # both terms may have a minus sign
                assert simplified.operand == coeff * op


def test_difference_cc_in_sum():
    """Test the rewriting of two neighboring terms in a longer sum"""
    A = OperatorSymbol('A', hs=1)
    B = OperatorSymbol('B', hs=2)
    expr = A - A.dag() + B
    simplified = rewrite_with_operator_pm_cc(expr)
    assert simplified == OperatorPlus.create(
        OperatorPlusMinusCC(A, sign=-1), B
    )
    assert simplified.doit() == expr


def test_cc_not_neighbors():
    """Test the rewriting of pairs of terms that are not next to each other in
    a sum"""
    A, B, C = (OperatorSymbol(s, hs=1) for s in ('A', 'B', 'C'))
    c = Symbol('c')
    simplifications = OperatorPlus.simplifications.copy()

    expr = A + B + A.dag()
    assert expr.operands == (A, B, A.dag())
    simplified = rewrite_with_operator_pm_cc(expr)
    assert simplified == OperatorPlusMinusCC(A) + B
    assert simplified.doit() == expr

    expr = A + c * B + C - A.dag() - conjugate(c) * B.dag() + 2 * C.dag()
    simplified = rewrite_with_operator_pm_cc(expr)
    assert simplified == (
        OperatorPlusMinusCC(A, sign=-1)
        + OperatorPlusMinusCC(c * B, sign=-1)
        + C
        + 2 * C.dag()
    )
    assert simplified.doit() == expr

    # inside of a product
    expr = C * (A + B + A.dag())
    simplified = rewrite_with_operator_pm_cc(expr)
    assert simplified == C * (OperatorPlusMinusCC(A) + B)

    # no pairs
    expr = A + B + 2 * A.dag()
    assert rewrite_with_operator_pm_cc(expr) == expr

    assert OperatorPlus.simplifications == simplifications


@pytest.mark.parametrize('sign', [+1, -1])
def test_diff_real_symbol(sign):
    """Test that the derivative for a real symbol keeps the form of an
    operator plus/minus its complex conjugate"""
    x = Symbol('x', real=True)
    A = OperatorSymbol('A', hs=0)
    B = OperatorSymbol('B', x, hs=0)

    expr = OperatorPlusMinusCC(I * x**2 * A + B, sign=sign)
    deriv = expr.diff(x)
    assert deriv == OperatorPlusMinusCC(2 * I * x * A + B.diff(x), sign=sign)
    assert deriv.doit() == expr.doit().diff(x)

    expr = OperatorPlusMinusCC(x * A, sign=sign)
    assert expr.diff(x) == OperatorPlusMinusCC(A, sign=sign)
    assert expr.diff(x, n=2) == ZeroOperator


@pytest.mark.parametrize('sign', [+1, -1])
def test_diff_zero(sign):
    """Test a derivative that is zero even though the expression contains the
    symbol"""
    x = Symbol('x', real=True)
    A = OperatorSymbol('A', hs=0)
    coeff = (x + 1) ** 2 - x**2 - 2 * x  # = 1
    expr = OperatorPlusMinusCC(coeff * A, sign=sign)
    assert x in expr.free_symbols
    assert expr.diff(x) == ZeroOperator


@pytest.mark.parametrize('sign', [+1, -1])
def test_diff_non_real_symbol(sign):
    """Test that the derivative for a symbol that is not real accounts for the
    conjugate of the symbol in the complex conjugate summand"""
    A = OperatorSymbol('A', hs=0)

    z = Symbol('z')
    expr = OperatorPlusMinusCC(z * A, sign=sign)
    assert expr.diff(z) == A + sign * conjugate(z).diff(z) * A.dag()
    assert expr.diff(z) == expr.doit().diff(z)

    y = Symbol('y', imaginary=True)
    expr = OperatorPlusMinusCC(y * A, sign=sign)
    assert expr.diff(y) == A - sign * A.dag()


def test_series_expand():
    """Test that the series expansion preserves the sign"""
    x = Symbol('x', real=True)
    a = Destroy(hs=0)
    for sign in (+1, -1):
        expr = OperatorPlusMinusCC((1 + x) * a, sign=sign)
        term = OperatorPlusMinusCC(a, sign=sign)
        assert expr.series_expand(x, 0, 1) == (term, term)


@pytest.mark.parametrize('sign', [+1, -1])
def test_series_expand_zero(sign):
    """Test that vanishing coefficients are `ZeroOperator`"""
    x = Symbol('x', real=True)
    A = OperatorSymbol('A', hs=0)
    expr = OperatorPlusMinusCC(x * A, sign=sign)
    term = OperatorPlusMinusCC(A, sign=sign)
    assert expr.series_expand(x, 0, 2) == (ZeroOperator, term, ZeroOperator)


@pytest.mark.parametrize('sign', [+1, -1])
def test_series_expand_non_real(sign):
    """Test that the series expansion accounts for the conjugate of a parameter
    or expansion point that is not real"""
    A = OperatorSymbol('A', hs=0)

    y = Symbol('y', imaginary=True)
    expr = OperatorPlusMinusCC((1 + y) * A, sign=sign)
    coeffs = (A + sign * A.dag(), A - sign * A.dag())
    assert expr.series_expand(y, 0, 1) == coeffs
    assert expr.doit().series_expand(y, 0, 1) == coeffs

    # The expansion point is not conjugated: the expansion for a real `x` is
    # I * (A ± A^†) + (A ± A^†) * (x - I)
    x = Symbol('x', real=True)
    expr = OperatorPlusMinusCC(x * A, sign=sign)
    for x0 in (I, Symbol('z')):
        assert expr.series_expand(x, x0, 1) == (
            x0 * A + sign * x0 * A.dag(),
            A + sign * A.dag(),
        )
    for x0 in (2, Symbol('x_0', real=True)):
        assert expr.series_expand(x, x0, 1) == (
            OperatorPlusMinusCC(x0 * A, sign=sign),
            OperatorPlusMinusCC(A, sign=sign),
        )


@pytest.mark.parametrize('sign', [+1, -1])
def test_zero_operand(sign):
    """Test that the expression is zero if the operand is zero"""
    x = Symbol('x')
    A = OperatorSymbol('A', hs=0)
    assert OperatorPlusMinusCC.create(ZeroOperator, sign=sign) is ZeroOperator
    assert OperatorPlusMinusCC.create(0, sign=sign) is ZeroOperator
    expr = OperatorPlusMinusCC.create(x * A, sign=sign)
    assert expr == OperatorPlusMinusCC(x * A, sign=sign)
    assert expr.substitute({x: 0}) is ZeroOperator
    assert expr.substitute({A: ZeroOperator}) is ZeroOperator
    assert (1 + expr).substitute({x: 0}) is IdentityOperator
