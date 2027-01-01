import pytest
from sympy import I, Symbol

from qalgebra.core.hilbert_space_algebra import LocalSpace
from qalgebra.core.operator_algebra import (
    LocalSigma,
    OperatorPlus,
    OperatorPlusMinusCC,
    OperatorSymbol,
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
