import unittest

import pytest
from sympy import (
    E,
    Function,
    I,
    IndexedBase,
    Rational,
    conjugate,
    exp,
    factorial,
    pi,
    sqrt,
    symbols,
)

from qalgebra.core.abstract_algebra import _apply_rules
from qalgebra.core.exceptions import SpaceTooLargeError, UnequalSpaces
from qalgebra.core.hilbert_space_algebra import (
    FullSpace,
    LocalSpace,
    TrivialSpace,
)
from qalgebra.core.indexed_operations import IndexedSum
from qalgebra.core.operator_algebra import (
    IdentityOperator,
    LocalProjector,
    LocalSigma,
    OperatorIndexedSum,
    OperatorPlus,
    OperatorSymbol,
    OperatorTimes,
    ZeroOperator,
)
from qalgebra.core.scalar_algebra import (
    KroneckerDelta,
    One,
    ScalarIndexedSum,
    ScalarPower,
    ScalarValue,
    Zero,
)
from qalgebra.core.state_algebra import (
    BasisKet,
    Bra,
    BraKet,
    CoherentStateKet,
    KetBra,
    KetIndexedSum,
    KetPlus,
    KetSymbol,
    OperatorTimesKet,
    ScalarTimesKet,
    StateDerivative,
    TensorKet,
    TrivialKet,
    ZeroKet,
)
from qalgebra.library.fock_operators import Create, Destroy, Displace, Phase
from qalgebra.library.spin_algebra import (
    Jminus,
    Jplus,
    Jz,
    SpinBasisKet,
    SpinSpace,
)
from qalgebra.pattern_matching import wc
from qalgebra.printing import ascii, latex, srepr, unicode
from qalgebra.toolbox.core import temporary_rules
from qalgebra.utils.indices import (
    FockIndex,
    FockLabel,
    IdxSym,
    IndexOverFockSpace,
    IndexOverRange,
    IntIndex,
    SpinIndex,
    StrLabel,
    SymbolicLabelBase,
)


class TestStateAddition(unittest.TestCase):
    def testAdditionToZero(self):
        hs = LocalSpace("hs")
        a = KetSymbol("a", hs=hs)
        z = ZeroKet
        assert a + z == a
        assert z + a == a
        assert z + z == z
        assert z != 0
        assert z.is_zero

    def testAdditionToOperator(self):
        hs = LocalSpace("hs")
        a = KetSymbol("a", hs=hs)
        b = KetSymbol("b", hs=hs)
        assert a + b == b + a
        assert a + b == KetPlus(a, b)

    def testSubtraction(self):
        hs = LocalSpace("hs")
        a = KetSymbol("a", hs=hs)
        b = KetSymbol("b", hs=hs)
        z = ZeroKet
        lhs = a - a
        assert lhs == z
        lhs = a - b
        rhs = KetPlus(a, ScalarTimesKet(-1, b))
        assert lhs == rhs

    def testHilbertSpace(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = KetSymbol("a", hs=h1)
        b = KetSymbol("b", hs=h2)
        with pytest.raises(UnequalSpaces):
            a.__add__(b)

    def testEquality(self):
        h1 = LocalSpace("h1")
        assert CoherentStateKet(10.0, hs=h1) + CoherentStateKet(
            20.0, hs=h1
        ) == CoherentStateKet(20.0, hs=h1) + CoherentStateKet(10.0, hs=h1)


class TestTensorKet(unittest.TestCase):
    def testFactorForSpace(self):
        """Test factoring a product, where one of the factors may be empty"""
        hs0, hs1, hs2 = (LocalSpace(i) for i in range(3))
        a = KetSymbol("a", hs=hs0)
        b = KetSymbol("b", hs=hs1)
        ket = a * b
        assert ket.factor_for_space(hs0) == (a, b)
        assert ket.factor_for_space(hs0 * hs1) == (ket, TrivialKet)
        assert ket.factor_for_space(FullSpace) == (ket, TrivialKet)
        assert ket.factor_for_space(hs2) == (TrivialKet, ket)
        assert ket.factor_for_space(TrivialSpace) == (TrivialKet, ket)

    def testIdentity(self):
        h1 = LocalSpace("h1")
        a = KetSymbol("a", hs=h1)
        id = TrivialKet
        assert a * id == a
        assert id * a == a

    def testOrdering(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = KetSymbol("a", hs=h1)
        b = KetSymbol("b", hs=h2)
        assert a * b == TensorKet(a, b)
        assert a * b == b * a

    def testHilbertSpace(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = KetSymbol("a", hs=h1)
        b = KetSymbol("b", hs=h2)
        assert a.space == h1
        assert (a * b).space == h1 * h2

    def testEquality(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")

        assert CoherentStateKet(1, hs=h1) * CoherentStateKet(
            2, hs=h2
        ) == CoherentStateKet(2, hs=h2) * CoherentStateKet(1, hs=h1)


class TestScalarTimesKet(unittest.TestCase):
    def testZeroOne(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = KetSymbol("a", hs=h1)
        b = KetSymbol("b", hs=h2)
        z = ZeroKet

        assert a + a == 2 * a
        assert a * 1 == a
        assert 1 * a == a
        assert a * 5 == ScalarTimesKet(5, a)
        assert 5 * a == a * 5
        assert 2 * a * 3 == 6 * a
        assert a * 5 * b == ScalarTimesKet(5, a * b)
        assert a * (5 * b) == ScalarTimesKet(5, a * b)

        assert 0 * a == z
        assert a * 0 == z
        assert 10 * z == z

    def testScalarCombination(self):
        a = KetSymbol("a", hs="h1")
        assert a + a == 2 * a
        assert 3 * a + 4 * a == 7 * a
        assert CoherentStateKet("1", hs=1) + CoherentStateKet(
            "1", hs=1
        ) == 2 * CoherentStateKet("1", hs=1)

    def testHilbertSpace(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = KetSymbol("a", hs=h1)
        b = KetSymbol("b", hs=h2)
        assert (5 * (a * b)).space == h1 * h2


class TestOperatorTimesKet(unittest.TestCase):
    def testZeroOne(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = KetSymbol("a", hs=h1)
        b = KetSymbol("b", hs=h2)
        A = OperatorSymbol("A", hs=h1)
        Ap = OperatorSymbol("Ap", hs=h1)
        B = OperatorSymbol("B", hs=h2)

        assert IdentityOperator * a == a
        assert A * (Ap * a) == (A * Ap) * a
        assert (A * B) * (a * b) == (A * a) * (B * b)

    def testScalarCombination(self):
        a = KetSymbol("a", hs="h1")
        assert a + a == 2 * a
        assert 3 * a + 4 * a == 7 * a
        assert CoherentStateKet("1", hs=1) + CoherentStateKet(
            "1", hs=1
        ) == 2 * CoherentStateKet("1", hs=1)

    def testHilbertSpace(self):
        h1 = LocalSpace("h1")
        h2 = LocalSpace("h2")
        a = KetSymbol("a", hs=h1)
        b = KetSymbol("b", hs=h2)
        assert (5 * (a * b)).space == h1 * h2


class TestLocalOperatorKetRelations(unittest.TestCase):
    def testCreateDestroy(self):
        hs1 = LocalSpace(1)
        assert Create(hs=hs1) * BasisKet(2, hs=hs1) == sqrt(3) * BasisKet(
            3, hs=hs1
        )
        assert Destroy(hs=hs1) * BasisKet(2, hs=hs1) == sqrt(2) * BasisKet(
            1, hs=hs1
        )
        assert Destroy(hs=hs1) * BasisKet(0, hs=hs1) == ZeroKet
        coh = CoherentStateKet(10.0, hs=hs1)
        a = Destroy(hs=hs1)
        lhs = a * coh
        rhs = 10 * coh
        assert lhs == rhs

    def testSpin(self):
        j = 3
        h = SpinSpace('j', spin=j)
        assert Jplus(hs=h) * BasisKet('+2', hs=h) == sqrt(
            j * (j + 1) - 2 * (2 + 1)
        ) * BasisKet('+3', hs=h)
        assert Jminus(hs=h) * BasisKet('+2', hs=h) == sqrt(
            j * (j + 1) - 2 * (2 - 1)
        ) * BasisKet('+1', hs=h)
        assert Jz(hs=h) * BasisKet('+2', hs=h) == 2 * BasisKet('+2', hs=h)

        tls = SpinSpace('tls', spin='1/2', basis=('-', '+'))
        assert Jplus(hs=tls) * BasisKet('-', hs=tls) == BasisKet('+', hs=tls)
        assert Jminus(hs=tls) * BasisKet('+', hs=tls) == BasisKet('-', hs=tls)
        assert Jz(hs=tls) * BasisKet('+', hs=tls) == BasisKet('+', hs=tls) / 2
        assert Jz(hs=tls) * BasisKet('-', hs=tls) == -BasisKet('-', hs=tls) / 2

    def testPhase(self):
        hs1 = LocalSpace(1)
        assert Phase(5, hs=hs1) * BasisKet(3, hs=hs1) == exp(
            I * 15
        ) * BasisKet(3, hs=hs1)
        lhs = Phase(pi, hs=hs1) * CoherentStateKet(3.0, hs=hs1)
        rhs = CoherentStateKet(-3.0, hs=hs1)
        assert lhs.__class__ == rhs.__class__
        assert lhs.space == rhs.space
        assert abs(lhs.ampl - rhs.ampl) < 1e-14

    def testPhaseWithLabel(self):
        """Test that the phase depends on the index of a basis state, for any
        type of label"""
        phi = symbols('phi', real=True)
        n = symbols('n', cls=IdxSym)
        hs1 = LocalSpace(1, dimension=3)
        hs2 = LocalSpace(1, basis=('g', 'e', '0'))
        for hs in (hs1, hs2, SpinSpace('s', spin=1)):
            for i, psi in enumerate(hs.basis_states):
                P = Phase(phi, hs=hs)
                assert P * psi == exp(I * i * phi) * psi
                assert (P * (psi * psi.dag())) * psi == P * psi
        for label in (FockIndex(n), FockLabel(n, hs2)):
            psi = BasisKet(label, hs=hs2)
            expr = Phase(phi, hs=hs2) * psi
            assert expr == exp(I * n * phi) * psi
            assert expr.substitute({n: 1}) == exp(I * phi) * BasisKet(
                'e', hs=hs2
            )

    def testDisplace(self):
        hs1 = LocalSpace(1)
        assert Displace(5 + 6j, hs=hs1) * CoherentStateKet(3.0, hs=hs1) == exp(
            I * ((5 + 6j) * 3).imag
        ) * CoherentStateKet(8 + 6j, hs=hs1)
        assert Displace(5 + 6j, hs=hs1) * BasisKet(
            0, hs=hs1
        ) == CoherentStateKet(5 + 6j, hs=hs1)

    def testDisplaceWithBasis(self):
        """Test displacing the basis states of a space with a basis"""
        hs1 = LocalSpace(1, dimension=3)
        hs2 = LocalSpace(1, basis=('g', 'e', '0'))
        for hs in (hs1, hs2):
            D = Displace(2, hs=hs)
            psi0, psi1, psi2 = hs.basis_states
            assert D * psi0 == CoherentStateKet(2, hs=hs)
            assert D * psi1 == OperatorTimesKet(D, psi1)
            assert D * psi2 == OperatorTimesKet(D, psi2)
            assert D * CoherentStateKet(3, hs=hs) == CoherentStateKet(5, hs=hs)
        n = symbols('n', cls=IdxSym)
        for hs in (LocalSpace(1), hs1):
            D = Displace(2, hs=hs)
            psi_n = BasisKet(FockIndex(n), hs=hs)
            assert D * psi_n == OperatorTimesKet(D, psi_n)
            assert (D * psi_n).substitute({n: 0}) == CoherentStateKet(2, hs=hs)
        hs = SpinSpace('s', spin=1)
        D = Displace(2, hs=hs)
        for psi in hs.basis_states:
            assert D * psi == OperatorTimesKet(D, psi)

    def testLocalSigmaPi(self):
        assert LocalSigma(0, 1, hs=1) * BasisKet(1, hs=1) == BasisKet(0, hs=1)
        assert LocalSigma(0, 0, hs=1) * BasisKet(1, hs=1) == ZeroKet

    def testActLocally(self):
        hs1 = LocalSpace(1)
        hs2 = LocalSpace(2)
        assert (Create(hs=hs1) * Destroy(hs=hs2)) * (
            BasisKet(2, hs=hs1) * BasisKet(1, hs=hs2)
        ) == sqrt(3) * BasisKet(3, hs=hs1) * BasisKet(0, hs=hs2)

    def testActLocallyNonCommuting(self):
        """Test that a product is only split if the two parts commute, even if
        some of the factors would cancel in one of the two parts.
        """
        hs1, hs2, hs3 = (LocalSpace(i, dimension=2) for i in (1, 2, 3))
        A = OperatorSymbol("A", hs=hs1 * hs2)
        k = KetSymbol("k", hs=hs1 * hs2)
        b = KetSymbol("b", hs=hs3)
        P0, P1 = LocalProjector(0, hs=hs2), LocalProjector(1, hs=hs2)
        U, U_dag = Phase(1, hs=hs2), Phase(-1, hs=hs2)
        for op in [P0 * A * P1, U * A * U_dag]:
            assert op * (k * b) == OperatorTimesKet(op, k) * b

    def testActLocallySymbolicSpace(self):
        """Test that operators act on the factors of a product, for which the
        symbolic label of one of the Hilbert spaces must be different.
        """
        i = symbols('i', cls=IdxSym)
        hs1, hs_i = LocalSpace(1), LocalSpace(StrLabel(i))
        A, B = OperatorSymbol("A", hs=hs1), OperatorSymbol("B", hs=hs_i)
        a, b = KetSymbol("a", hs=hs1), KetSymbol("b", hs=hs_i)
        assert (A * B) * (a * b) == (A * a) * (B * b)
        assert (B * A) * (a * b) == (A * a) * (B * b)

    def testOperatorTensorProduct(self):
        hs1 = LocalSpace(1)
        hs2 = LocalSpace(2)
        assert (Create(hs=hs1) * Destroy(hs=hs2)) * (
            BasisKet(0, hs=hs1) * BasisKet(1, hs=hs2)
        ) == BasisKet(1, hs=hs1) * BasisKet(0, hs=hs2)

    def testOperatorProduct(self):
        hs1 = LocalSpace(1)
        hs2 = LocalSpace(2)
        assert (Create(hs=hs1) * Destroy(hs=hs1)) * (
            BasisKet(1, hs=hs1) * BasisKet(1, hs=hs2)
        ) == BasisKet(1, hs=hs1) * BasisKet(1, hs=hs2)
        assert (Create(hs=hs1) * Destroy(hs=hs1) * Destroy(hs=hs1)) * (
            BasisKet(2, hs=hs1) * BasisKet(1, hs=hs2)
        ) == sqrt(2) * BasisKet(1, hs=hs1) * BasisKet(1, hs=hs2)
        assert (Create(hs=hs1) * Destroy(hs=hs1) * Destroy(hs=hs1)) * BasisKet(
            2, hs=hs1
        ) == sqrt(2) * BasisKet(1, hs=hs1)
        assert (Create(hs=hs1) * Destroy(hs=hs1)) * BasisKet(
            1, hs=hs1
        ) == BasisKet(1, hs=hs1)
        assert (Create(hs=hs1) * Destroy(hs=hs1)) * BasisKet(
            0, hs=hs1
        ) == ZeroKet


def test_expand_ketbra():
    """Test expansion of KetBra"""
    hs = LocalSpace('0', basis=('0', '1'))
    expr = KetBra(
        KetPlus(BasisKet('0', hs=hs), BasisKet('1', hs=hs)),
        KetPlus(BasisKet('0', hs=hs), BasisKet('1', hs=hs)),
    )
    with temporary_rules(KetBra, clear=True):
        expr_expand = expr.expand()
    assert expr_expand == OperatorPlus(
        KetBra(BasisKet('0', hs=hs), BasisKet('0', hs=hs)),
        KetBra(BasisKet('0', hs=hs), BasisKet('1', hs=hs)),
        KetBra(BasisKet('1', hs=hs), BasisKet('0', hs=hs)),
        KetBra(BasisKet('1', hs=hs), BasisKet('1', hs=hs)),
    )


def test_orthonormality_fock():
    """Test orthonormality of Fock space BasisKets (including symbolic)"""
    hs = LocalSpace('tls', basis=('g', 'e'))
    i = IdxSym('i')
    j = IdxSym('j')
    ket_0 = BasisKet(0, hs=hs)
    bra_0 = ket_0.dag()
    ket_1 = BasisKet(1, hs=hs)
    ket_g = BasisKet('g', hs=hs)
    bra_g = ket_g.dag()
    ket_e = BasisKet('e', hs=hs)
    ket_i = BasisKet(FockIndex(i), hs=hs)
    ket_j = BasisKet(FockIndex(j), hs=hs)
    bra_i = ket_i.dag()
    ket_i_lb = BasisKet(FockLabel(i, hs=hs), hs=hs)
    ket_j_lb = BasisKet(FockLabel(j, hs=hs), hs=hs)
    bra_i_lb = ket_i_lb.dag()

    assert bra_0 * ket_1 == Zero
    assert bra_0 * ket_0 == One

    assert bra_g * ket_g == One
    assert bra_g * ket_e == Zero
    assert bra_0 * ket_g == One
    assert bra_0 * ket_e == Zero
    assert bra_g * ket_0 == One
    assert bra_g * ket_1 == Zero

    delta_ij = KroneckerDelta(i, j)
    delta_i0 = KroneckerDelta(i, 0)
    delta_0j = KroneckerDelta(0, j)
    assert bra_i * ket_j == delta_ij
    assert bra_i * ket_0 == delta_i0
    assert bra_0 * ket_j == delta_0j
    assert bra_i * ket_g == delta_i0
    assert bra_g * ket_j == delta_0j
    assert delta_ij.substitute({i: 0, j: 0}) == One
    assert delta_ij.substitute({i: 0, j: 1}) == Zero
    assert delta_i0.substitute({i: 0}) == One
    assert delta_i0.substitute({i: 1}) == Zero

    delta_ij = KroneckerDelta(i, j)
    delta_ig = KroneckerDelta(i, 0)
    delta_gj = KroneckerDelta(0, j)
    assert bra_i_lb * ket_j_lb == delta_ij
    assert bra_i_lb * ket_0 == delta_ig
    assert bra_0 * ket_j_lb == delta_gj
    assert bra_i_lb * ket_g == delta_ig
    assert bra_g * ket_j_lb == delta_gj
    assert delta_ij.substitute({i: 0, j: 0}) == One
    assert delta_ij.substitute({i: 0, j: 1}) == Zero
    assert delta_ig.substitute({i: 0}) == One
    assert delta_ig.substitute({i: 1}) == Zero


def test_orthonormality_spin():
    hs = SpinSpace('s', spin='1/2')
    i = IdxSym('i')
    j = IdxSym('j')
    ket_dn = SpinBasisKet(-1, 2, hs=hs)
    ket_up = SpinBasisKet(1, 2, hs=hs)
    bra_dn = ket_dn.dag()
    ket_i = BasisKet(SpinIndex(i / 2, hs), hs=hs)
    bra_i = ket_i.dag()
    ket_j = BasisKet(SpinIndex(j / 2, hs), hs=hs)

    assert bra_dn * ket_dn == One
    assert bra_dn * ket_up == Zero

    delta_ij = KroneckerDelta(i, j, simplify=False)
    delta_i_dn = KroneckerDelta(i, -1, simplify=False)
    delta_dn_j = KroneckerDelta(-1, j, simplify=False)

    assert bra_i * ket_j == delta_ij
    assert bra_i * ket_dn == delta_i_dn
    assert bra_dn * ket_j == delta_dn_j
    assert delta_ij.substitute({i: 0, j: 0}) == One
    assert delta_ij.substitute({i: 0, j: 1}) == Zero


def test_indexed_local_sigma():
    """Test that brakets involving indexed symbols evaluate to Kronecker
    deltas"""
    hs = LocalSpace('tls', basis=('g', 'e'))
    i = IdxSym('i')
    j = IdxSym('j')
    ket_i = BasisKet(FockIndex(i), hs=hs)
    ket_j = BasisKet(FockIndex(j), hs=hs)

    expr = LocalSigma('g', 'e', hs=hs) * ket_i
    expected = KroneckerDelta(i, 1) * BasisKet('g', hs=hs)
    assert expr == expected
    assert expr == LocalSigma(0, 1, hs=hs) * ket_i

    braopket = BraKet(
        ket_i,
        OperatorTimesKet(
            (LocalSigma('g', 'e', hs=hs) + LocalSigma('e', 'g', hs=hs)), ket_j
        ),
    )
    expr = braopket.expand()
    assert expr == (
        KroneckerDelta(i, 0) * KroneckerDelta(1, j)
        + KroneckerDelta(i, 1) * KroneckerDelta(0, j)
    )


def eval_lb(expr, mapping):
    """Evaluate symbolic labels with the given mapping"""
    return _apply_rules(
        expr,
        rules=[
            (
                wc('label', head=SymbolicLabelBase),
                lambda label: label.substitute(mapping),
            )
        ],
    )


def test_ket_symbolic_labels():
    """Test that we can instantiate Kets with symbolic labels"""
    i = IdxSym('i')
    j = IdxSym('j')
    hs0 = LocalSpace(0)
    hs1 = LocalSpace(1)
    Psi = IndexedBase('Psi')

    assert eval_lb(BasisKet(FockIndex(2 * i), hs=hs0), {i: 2}) == BasisKet(
        4, hs=hs0
    )
    with pytest.raises(TypeError) as exc_info:
        BasisKet(IntIndex(2 * i), hs=hs0)
    assert "not IntIndex" in str(exc_info.value)
    with pytest.raises(TypeError) as exc_info:
        BasisKet(StrLabel(2 * i), hs=hs0)
    assert "not StrLabel" in str(exc_info.value)
    with pytest.raises(TypeError) as exc_info:
        BasisKet(2 * i, hs=hs0)
    assert "not Mul" in str(exc_info.value)

    assert eval_lb(KetSymbol(StrLabel(2 * i), hs=hs0), {i: 2}) == KetSymbol(
        "4", hs=hs0
    )
    with pytest.raises(TypeError) as exc_info:
        eval_lb(KetSymbol(FockIndex(2 * i), hs=hs0), {i: 2})
    assert "type of label must be str" in str(exc_info.value)

    assert StrLabel(Psi[i, j]).substitute({i: 'i', j: 'j'}) == 'Psi_ij'
    assert eval_lb(
        KetSymbol(StrLabel(Psi[i, j]), hs=hs0 * hs1), {i: 'i', j: 'j'}
    ) == KetSymbol("Psi_ij", hs=hs0 * hs1)
    assert eval_lb(
        KetSymbol(StrLabel(Psi[i, j]), hs=hs0 * hs1), {i: 1, j: 2}
    ) == KetSymbol("Psi_12", hs=hs0 * hs1)

    assert eval_lb(
        LocalSigma(FockIndex(i), FockIndex(j), hs=hs0), {i: 1, j: 2}
    ) == LocalSigma(1, 2, hs=hs0)
    assert BasisKet(FockIndex(i), hs=hs0) * BasisKet(
        FockIndex(j), hs=hs0
    ).dag() == LocalSigma(FockIndex(i), FockIndex(j), hs=hs0)


def test_coherent_state_in_spin_space():
    """Test that a coherent state cannot be in a `SpinSpace`"""
    alpha, beta = symbols('alpha, beta')
    hs = LocalSpace('1', dimension=3)
    spin = SpinSpace('s', spin=1)
    ket = CoherentStateKet(alpha, hs=hs)
    for create in (
        lambda: CoherentStateKet(alpha, hs=spin),
        lambda: CoherentStateKet.create(alpha, hs=spin),
        lambda: ket.substitute({hs: spin}),
        lambda: ket.dag().substitute({hs: spin}),
        lambda: (Create(hs=hs) * ket).substitute({hs: spin}),
    ):
        with pytest.raises(TypeError) as exc_info:
            create()
        assert "must not be an instance of SpinSpace" in str(exc_info.value)

    # the rules for Fock operators do not create a coherent state
    psi = SpinBasisKet(-1, hs=spin)
    D = Displace(alpha, hs=spin)
    D_psi = OperatorTimesKet(D, psi)
    P = Phase(beta, hs=spin)
    assert D * psi == D_psi
    assert Displace(-alpha, hs=spin) * D_psi == psi
    assert P * D_psi == OperatorTimesKet(P * D, psi)
    assert D_psi * psi.dag() == D * (psi * psi.dag())


def test_coherent_state_to_fock_representation():
    """Test the representation of a coherent state in the Fock basis"""
    alpha = symbols('alpha')

    expr1 = CoherentStateKet(alpha, hs=1).to_fock_representation()
    expr2 = CoherentStateKet(alpha, hs=1).to_fock_representation(max_terms=10)
    expr3 = CoherentStateKet(alpha, hs=1).to_fock_representation(
        index_symbol='i'
    )
    expr4 = CoherentStateKet(alpha, hs=1).to_fock_representation(
        index_symbol=IdxSym('m', positive=True)
    )

    assert expr1.term.ranges[0] == IndexOverFockSpace(
        IdxSym('n'), LocalSpace('1')
    )
    assert expr2.term.ranges[0] == IndexOverRange(
        IdxSym('n', integer=True), 0, 9
    )
    assert expr3.term.ranges[0] == IndexOverFockSpace(
        IdxSym('i'), LocalSpace('1')
    )
    assert expr4.term.ranges[0] == IndexOverFockSpace(
        IdxSym('m', positive=True), LocalSpace('1')
    )

    for expr in (expr1, expr2):
        assert expr.coeff == exp(-alpha * alpha.conjugate() / 2)
        sum = expr.term
        assert len(sum.ranges) == 1
        n = sum.ranges[0].index_symbol
        assert sum.term.coeff == alpha**n / sqrt(factorial(n))
        assert sum.term.term == BasisKet(
            FockIndex(IdxSym('n')), hs=LocalSpace('1')
        )


def test_coherent_state_to_fock_representation_index():
    """Test that the summation index is distinct from any index symbol in the
    amplitude of the coherent state"""
    n, m = IdxSym('n'), IdxSym('m')
    alpha = IndexedBase('alpha')
    ket = CoherentStateKet(alpha[n], hs=1)

    expr = ket.to_fock_representation()
    assert expr.term.variables == [n.prime]
    assert expr.free_symbols == ket.free_symbols
    assert expr == CoherentStateKet(alpha[m], hs=1).to_fock_representation(
        index_symbol=n.prime
    ).substitute({m: n})
    assert ket.to_fock_representation(index_symbol=n) == expr
    assert ket.to_fock_representation(index_symbol=m).term.variables == [m]

    expr = ket.to_fock_representation(max_terms=2)
    assert expr.doit([IndexedSum]) == (
        exp(-alpha[n] * alpha[n].conjugate() / 2)
        * (BasisKet(0, hs=1) + alpha[n] * BasisKet(1, hs=1))
    )


def test_coherent_state_to_fock_representation_scalar():
    """Test the Fock representation for an amplitude that cannot be converted
    to SymPy"""
    hs = LocalSpace(1, dimension=5)
    n = IdxSym('n')
    braket = KetSymbol('Psi', hs=0).dag() * KetSymbol('Phi', hs=0)
    x = symbols('x')
    index_range = IndexOverRange(n, 1, 2)
    for ampl, abs_sq in [
        (braket, braket * braket.dag()),
        (2 * x * braket, 4 * x * x.conjugate() * braket * braket.dag()),
        (1 + braket, (1 + braket) * (1 + braket.dag())),
        (braket**2, braket**2 * braket.dag() ** 2),
        (
            ScalarIndexedSum(n * braket, ranges=[index_range]),
            ScalarIndexedSum(n * braket, ranges=[index_range])
            * ScalarIndexedSum(n * braket.dag(), ranges=[index_range]),
        ),
    ]:
        ket = CoherentStateKet(ampl, hs=hs)
        expr = ket.to_fock_representation()
        assert expr.coeff == ScalarPower.create(E, Rational(-1, 2) * abs_sq)
        assert expr.term.ranges == (IndexOverFockSpace(n, hs),)
        assert expr.term.term == (
            ampl**n / sqrt(factorial(n)) * BasisKet(FockIndex(n), hs=hs)
        )
        expr = ket.to_fock_representation(max_terms=3)
        assert expr.coeff == ScalarPower.create(E, Rational(-1, 2) * abs_sq)
        expected = (
            BasisKet(0, hs=hs)
            + ampl * BasisKet(1, hs=hs)
            + ampl**2 / sqrt(2) * BasisKet(2, hs=hs)
        )
        assert expr.term.doit().expand() == expected.doit().expand()


def test_coherent_state_deriv():
    """Test the derivative of a coherent state."""
    t = symbols('t', is_positive=True)
    alpha = Function('alpha')
    expr = CoherentStateKet(alpha(t), hs=1)
    assert not expr.diff(t).is_zero


@pytest.mark.parametrize(
    'ampl', [lambda t: t, lambda t: t + I, lambda t: t * exp(I * t**2)]
)
def test_coherent_state_deriv_fock_representation(ampl):
    """Test that the derivative of a coherent state is the derivative of its
    expansion in Fock states, also if the phase of the amplitude varies"""
    t = symbols('t', real=True)
    n_max = 3
    hs = LocalSpace(1, dimension=n_max + 2)
    ket = CoherentStateKet(ampl(t), hs=hs)
    fock = ket.to_fock_representation(max_terms=n_max + 1).doit()
    deriv = ket.diff(t)
    assert ket.dag().diff(t) == deriv.dag()
    diff = (deriv.substitute({ket: fock}) - fock.diff(t)).expand()
    for n in range(n_max + 1):
        bra = BasisKet(n, hs=hs).dag()
        assert (bra * diff).expand().simplify_scalar() == 0


def test_coherent_state_deriv_phase():
    """Test the derivative of a coherent state with a rotating amplitude"""
    t = symbols('t', real=True)
    ket = CoherentStateKet(exp(I * t), hs=1)
    assert ket.diff(t) == I * exp(I * t) * Create(hs=1) * ket


def test_unevaluated_local_operator_products():
    """Test products of operators and a local ket, where the right-most
    operator cannot be applied to the ket"""
    hs = LocalSpace(1)
    x, y = symbols('x, y')
    a, a_dag = Destroy(hs=hs), Create(hs=hs)
    A = OperatorSymbol('A', hs=hs)
    sig = LocalSigma(2, 1, hs=hs)
    D = Displace(x, hs=hs)
    alpha = CoherentStateKet(y, hs=hs)
    psi = KetSymbol('Psi', hs=hs)

    for op1, op2, ket in [
        (A, sig, alpha),
        (A, a_dag, alpha),
        (a_dag, a_dag, alpha),
        (D, D.dag() + a_dag, alpha),
        (A, a, psi),
        (a_dag, a, psi),
        (A, D, BasisKet(1, hs=hs)),
    ]:
        expr = (op1 * op2) * ket
        assert expr == OperatorTimesKet(op1 * op2, ket)
        assert expr == op1 * (op2 * ket)
        assert (A * op1) * (op2 * ket) == (A * op1 * op2) * ket
    # operators that can be applied
    assert (a_dag * a) * alpha == y * a_dag * alpha
    assert (A * a) * alpha == A * (a * alpha) == y * A * alpha
    assert (A * a_dag * a) * alpha == y * (A * a_dag) * alpha
    assert (a_dag * sig) * BasisKet(1, hs=hs) == sqrt(3) * BasisKet(3, hs=hs)


def test_displace_phase_scalar_expression():
    """Test displacement and phase operators with a scalar expression, which
    has no exponential function"""
    hs = LocalSpace(1)
    x = symbols('x')
    braket = KetSymbol('a', hs=0).dag() * KetSymbol('b', hs=0)
    a, a_dag = Destroy(hs=hs), Create(hs=hs)
    sig = LocalSigma(1, 2, hs=hs)
    one = BasisKet(1, hs=hs)
    alpha = CoherentStateKet(x, hs=hs)

    for u in (braket, 2 * braket):
        D, P = Displace(u, hs=hs), Phase(u, hs=hs)
        for op1, op2 in (
            (D, Displace(1, hs=hs)),
            (Displace(1, hs=hs), D),
            (a, P),
            (P, a_dag),
            (P, sig),
            (sig, P),
        ):
            assert op1 * op2 == OperatorTimes(op1, op2)
        for op, ket in ((D, alpha), (P, one), (P, alpha)):
            assert op * ket == OperatorTimesKet(op, ket)

        # products that do not require the exponential function
        assert D * Displace(-u, hs=hs) == IdentityOperator
        assert D * CoherentStateKet(-u, hs=hs) == BasisKet(0, hs=hs)
        assert D * BasisKet(0, hs=hs) == CoherentStateKet(u, hs=hs)
        assert P * BasisKet(0, hs=hs) == BasisKet(0, hs=hs)
        assert P * P == Phase(2 * u, hs=hs)
        assert a * D == D * (a + u)

        # evaluation after a substitution
        val = u.substitute({braket: x})
        for op1, op2 in ((Displace, alpha), (Phase, alpha), (Phase, one)):
            expr = op1(u, hs=hs) * op2
            assert expr.substitute({braket: x}) == op1(val, hs=hs) * op2


@pytest.mark.parametrize(
    'ampl',
    [lambda t: t, lambda t: (1 + I) * t + 2, lambda t: t * exp(I * t**2)],
)
def test_coherent_state_higher_orders(ampl):
    """Test the higher derivatives and the series expansion of a coherent
    state against those of its expansion in Fock states"""
    t = symbols('t', real=True)
    n_max = 2
    hs = LocalSpace(1, dimension=n_max + 4)

    def fock(ket):
        return ket.to_fock_representation(max_terms=n_max + 1).doit()

    ket = CoherentStateKet(ampl(t), hs=hs)
    ket0 = CoherentStateKet(ampl(0), hs=hs)
    diffs = [
        ket.diff(t, 2).substitute({ket: fock(ket)}) - fock(ket).diff(t, 2)
    ]
    for coeff, expected in zip(
        ket.series_expand(t, 0, 3), fock(ket).series_expand(t, 0, 3)
    ):
        diffs.append(coeff.substitute({ket0: fock(ket0)}) - expected)
    for diff in diffs:
        for n in range(n_max + 1):
            overlap = BasisKet(n, hs=hs).dag() * diff.expand()
            assert overlap.expand().simplify_scalar() == 0


def test_coherent_state_series_expand():
    """Test that the series expansion of a coherent state assumes a real
    distance from the expansion point"""
    x = symbols('x', real=True)
    z, z0 = symbols('z, z_0')
    for param, about, d_norm in (
        (x, 2, -2),
        (x, I, 0),
        (z, 0, 0),
        (z, 2 + I, -2),
        (z, z0, -(z0 + z0.conjugate()) / 2),
    ):
        ket = CoherentStateKet(param, hs=1)
        ket0 = CoherentStateKet(about, hs=1)
        series = ket.series_expand(param, about, 1)
        assert series[0] == ket0
        diff = series[1] - (Create(hs=1) * ket0 + d_norm * ket0)
        assert diff.expand().simplify_scalar() == ZeroKet
        assert ket.dag().series_expand(param, about, 1) == (
            series[0].dag(),
            series[1].dag(),
        )


def test_scalar_times_bra():
    """Test that multiplication of a scalar with a bra is handled correctly"""
    alpha_sym = symbols('alpha')
    alpha = ScalarValue(alpha_sym)
    ket = KetSymbol('Psi', hs=0)
    bra = ket.bra

    # first, let's try the ket case, just to establish a working baseline
    expr = alpha * ket
    assert expr == ScalarTimesKet(alpha, ket)
    assert expr == alpha_sym * ket
    assert isinstance((alpha_sym * ket).coeff, ScalarValue)
    assert expr == ket * alpha
    assert expr == ket * alpha_sym

    # now, the bra
    expr = alpha * bra
    assert expr == Bra(ScalarTimesKet(alpha.conjugate(), ket))
    assert expr == alpha_sym * bra
    assert isinstance((alpha_sym * bra).ket.coeff, ScalarValue)
    assert expr == bra * alpha
    assert expr == bra * alpha_sym


def test_disallow_inner_bra():
    """Test that it is not possible to instantiate a State Opereration that has
    a Bra as an operator: we accept Bra to be at the root of the expression
    tree"""
    alpha = symbols('alpha')
    A = OperatorSymbol('A', hs=0)
    ket1 = KetSymbol('Psi_1', hs=0)
    ket2 = KetSymbol('Psi_1', hs=0)
    bra1 = Bra(ket1)
    bra2 = Bra(ket2)
    bra1_hs1 = Bra(KetSymbol('Psi_1', hs=1))

    with pytest.raises(TypeError) as exc_info:
        KetPlus(bra1, bra2)
    assert "must be Kets" in str(exc_info.value)
    assert isinstance(KetPlus.create(bra1, bra2), Bra)

    with pytest.raises(TypeError) as exc_info:
        TensorKet(bra1, bra1_hs1)
    assert "must be Kets" in str(exc_info.value)
    assert isinstance(TensorKet.create(bra1, bra1_hs1), Bra)

    with pytest.raises(TypeError) as exc_info:
        ScalarTimesKet(alpha, bra1)
    assert "must be Kets" in str(exc_info.value)
    assert isinstance(ScalarTimesKet.create(alpha, bra1), Bra)

    with pytest.raises(TypeError) as exc_info:
        OperatorTimesKet(A, bra1)
    assert "must be Kets" in str(exc_info.value)
    with pytest.raises(TypeError) as exc_info:
        OperatorTimesKet(bra1, A)
    assert "must be Kets" in str(exc_info.value)

    with pytest.raises(TypeError) as exc_info:
        BraKet(bra1, ket2)
    assert "must be Kets" in str(exc_info.value)

    with pytest.raises(TypeError) as exc_info:
        KetBra(ket1, bra2)
    assert "must be Kets" in str(exc_info.value)

    i = IdxSym('i')
    Psi = IndexedBase('Psi')
    psi_i = KetSymbol(StrLabel(Psi[i]), hs=0)
    with pytest.raises(TypeError) as exc_info:
        KetIndexedSum(Bra(psi_i), ranges=(IndexOverFockSpace(i, hs=0),))
    assert "must be Kets" in str(exc_info.value)
    expr = KetIndexedSum.create(
        Bra(psi_i), ranges=(IndexOverFockSpace(i, hs=0),)
    )
    assert isinstance(
        expr,
        Bra,
    )


def test_ketbra_zero_ket():
    """Test that an outer product with a zero ket is the zero operator"""
    x = symbols('x', real=True)
    i = IdxSym('i')
    hs = LocalSpace(0)
    a = KetSymbol('a', hs=hs)
    b = KetSymbol('b', hs=hs)
    ket_sum = KetIndexedSum(
        BasisKet(FockIndex(i), hs=hs), ranges=(IndexOverFockSpace(i, hs=hs),)
    )
    kets = [a, a + b, 2 * a, CoherentStateKet(x, hs=hs), ket_sum, ZeroKet]
    for ket in kets:
        assert KetBra.create(ket, ZeroKet) is ZeroOperator
        assert KetBra.create(ZeroKet, ket) is ZeroOperator
    assert KetBra.create(a + x * b, a).diff(x) == KetBra(b, a)


def test_series_expand_state_products():
    """Test that the series expansion of a product that involves states has one
    coefficient per order"""
    x = symbols('x', real=True)
    hs = LocalSpace(0)
    A = OperatorSymbol('A', hs=hs)
    B = OperatorSymbol('B', hs=hs)
    a = KetSymbol('a', hs=hs)
    b = KetSymbol('b', hs=hs)
    c = KetSymbol('c', hs=1)

    expr = OperatorTimesKet(A + x * B, a + x * b)
    assert expr.series_expand(x, 0, 0) == (A * a,)
    assert expr.series_expand(x, 0, 1) == (A * a, A * b + B * a)
    assert expr.series_expand(x, 0, 3) == (
        A * a,
        A * b + B * a,
        B * b,
        ZeroKet,
    )
    expr = OperatorTimesKet(A, a)
    assert expr.series_expand(x, 0, 2) == (A * a, ZeroKet, ZeroKet)

    A_x = OperatorSymbol('A', x, hs=hs)
    b_x = KetSymbol('b', x, hs=hs)
    A_0 = OperatorSymbol('A', 0, hs=hs)
    b_0 = KetSymbol('b', 0, hs=hs)
    assert OperatorTimesKet(A_x, b_x).series_expand(x, 0, 1) == (
        A_0 * b_0,
        A_0 * b_x.diff(x).evaluate_at({x: 0})
        + A_x.diff(x).evaluate_at({x: 0}) * b_0,
    )

    ketbra = KetBra(a, b)
    expr = KetBra.create((1 + x) * a, (1 + x) * b)
    assert expr.series_expand(x, 0, 2) == (ketbra, 2 * ketbra, ketbra)
    expr = KetBra((1 + x) * a, (1 + x) * b)
    assert expr.series_expand(x, 0, 2) == (ketbra, 2 * ketbra, ketbra)
    expr = KetBra(a + x * b, a + I * x * b)
    assert expr.series_expand(x, 0, 3) == (
        KetBra(a, a),
        KetBra(b, a) - I * KetBra(a, b),
        -I * KetBra(b, b),
        ZeroOperator,
    )
    assert ketbra.series_expand(x, 0, 2) == (
        ketbra,
        ZeroOperator,
        ZeroOperator,
    )

    braket = BraKet(a, b)
    expr = BraKet((1 + x) * a, (1 + x) * b)
    assert expr.series_expand(x, 0, 3) == (braket, 2 * braket, braket, Zero)

    expr = TensorKet(a + x * b, (1 + x) * c)
    assert expr.series_expand(x, 0, 3) == (
        a * c,
        a * c + b * c,
        b * c,
        ZeroKet,
    )


def test_state_derivative_adjoint():
    """Test that the adjoint of the derivative of a ket is a bra"""
    x, y, x0, c = symbols('x, y, x_0, c')
    psi = KetSymbol('Psi', x, y, hs=0)
    chi = KetSymbol('chi', hs=1)
    A = OperatorSymbol('A', hs=0)
    dpsi = psi.diff(x)

    for ket in (dpsi, psi.diff(x).diff(y).evaluate_at({x: x0})):
        assert isinstance(ket, StateDerivative)
        assert ket.isket and not ket.isbra
        bra = ket.dag()
        assert bra == Bra(ket) == ket.bra
        assert bra.isbra and not bra.isket
        assert bra.dag() is ket
        assert bra.ket is ket

        assert bra * psi == BraKet(ket, psi)
        assert bra * ket == BraKet(ket, ket)
        assert psi * bra == KetBra(psi, ket)
        assert ket * bra == KetBra(ket, ket)
        assert bra * A == Bra(A.dag() * ket)
        assert bra * chi.dag() == Bra(ket * chi)
        assert c * bra == Bra(c.conjugate() * ket)
        assert bra + psi.dag() == Bra(ket + psi)
        assert psi.dag() - bra == Bra(psi - ket)

    bra = dpsi.dag()
    assert psi.dag().diff(x) == bra
    assert bra.diff(x) == Bra(psi.diff(x, n=2))
    assert bra.expand() == bra
    assert ascii(bra) == '(D_x |Psi(x, y)>^(0))^H'
    assert unicode(bra) == '(∂ₓ |Ψ(x, y)⟩⁽⁰⁾)^†'
    assert latex(bra) == (
        r'\left(\frac{\partial}{\partial x} \left\lvert '
        r'\Psi\left(x, y\right) \right\rangle^{(0)}\right)^{\dagger}'
    )
    assert srepr(bra) == 'Bra(%s)' % srepr(dpsi)


@pytest.mark.parametrize(
    'z',
    [
        symbols('z'),
        symbols('z', complex=True),
        symbols('z', imaginary=True),
        symbols('z', real=True),
    ],
)
def test_bra_deriv(z):
    """Test that the derivative of a bra is the same as for the adjoint of an
    operator, and that it commutes with the adjoint unless the symbol is
    imaginary"""
    i = IdxSym('i')
    hs = LocalSpace(0)
    z_cc = conjugate(z)
    d = -1 if z.is_imaginary else 1  # derivative of `z_cc`
    k = KetSymbol('k', hs=hs)
    phi = KetSymbol('phi', hs=hs)
    m = KetSymbol('m', hs=1)
    A = OperatorSymbol('A', hs=hs)
    B = OperatorSymbol('B', hs=hs)
    psi = KetSymbol('Psi', z, hs=hs)

    # coefficient of the ket, and the derivative of its conjugate
    for c, dc in (
        (z, d),
        (z_cc, 1),
        (z**2, 2 * z_cc * d),
        (z * z_cc, z_cc + z * d),
        (exp(I * z_cc), -I * exp(-I * z)),
    ):
        bra = k.dag()
        assert (c * A).dag().diff(z) == (dc * A.dag()).simplify_scalar()
        for ket, expected in (
            (c * k, dc * bra),
            (phi + c * k, dc * bra),
            ((B + c * A) * k, dc * Bra(A * k)),
            ((phi + c * k) * m, dc * (bra * m.dag())),
            (c * psi, dc * psi.dag() + c.conjugate() * psi.dag().diff(z)),
        ):
            for expand_simplify in (True, False):
                deriv = ket.dag().diff(z, expand_simplify=expand_simplify)
                assert isinstance(deriv, Bra)
                diff = (deriv - expected).expand().simplify_scalar()
                assert diff == Bra(ZeroKet)
                diff = (deriv - d * ket.diff(z).dag()).expand()
                assert diff.simplify_scalar() == Bra(ZeroKet)

        braket = BraKet.create(phi + c * k, phi)
        assert braket.diff(z) == (dc * (bra * phi)).simplify_scalar()
        assert braket.diff(z) == braket.conjugate().conjugate().diff(z)
        ketbra = KetBra.create(phi, phi + c * k)
        assert ketbra.diff(z) == (dc * KetBra(phi, k)).simplify_scalar()

    ket = KetIndexedSum(
        z**i * BasisKet(FockIndex(i), hs=hs), ranges=(IndexOverRange(i, 0, 2),)
    )
    expected = Bra(
        conjugate(d) * (BasisKet(1, hs=hs) + 2 * z * BasisKet(2, hs=hs))
    )
    deriv = ket.dag().diff(z).ket.doit().dag()
    assert (deriv - expected).expand().simplify_scalar() == Bra(ZeroKet)

    # a symbolic derivative
    assert psi.dag().diff(z) == d * Bra(psi.diff(z))

    bra = (z**2 * k).dag()
    for about in (0, 1 if z.is_real else I):
        coeffs = bra.series_expand(z, about, 2)
        assert coeffs[0] == bra.substitute({z: about})
        assert coeffs[1] == bra.diff(z).substitute({z: about})
        assert coeffs[2] == bra.diff(z, 2) / 2


def test_coherent_state_bra_deriv():
    """Test the derivative of a coherent bra for a symbol that is not real"""
    for z, d in (
        (symbols('z'), 1),
        (symbols('z', imaginary=True), -1),
    ):
        ket = CoherentStateKet(z, hs=1)
        bra = ket.dag()
        d_norm = -(conjugate(z) + z * d) / 2
        for deriv, expected in (
            (ket.diff(z), Create(hs=1) * ket + d_norm * ket),
            (bra.diff(z), d * (bra * Destroy(hs=1)) + d_norm * bra),
        ):
            diff = (deriv - expected).expand().simplify_scalar()
            assert diff.is_zero
        for expr in (ket, bra):
            for about in (0, I):
                coeff = expr.series_expand(z, about, 1)[1]
                diff = coeff - expr.diff(z).substitute({z: about})
                assert diff.expand().simplify_scalar().is_zero


def test_state_products_second_derivative():
    """Test the derivatives and the series expansion of products of states that
    implicitly depend on a parameter"""
    x = symbols('x')
    psi = KetSymbol('Psi', x, hs=0)
    dpsi = psi.diff(x)
    d2psi = psi.diff(x, n=2)
    psi_0 = psi.substitute({x: 0})
    dpsi_0 = dpsi.evaluate_at({x: 0})
    d2psi_0 = d2psi.evaluate_at({x: 0})
    for cls in (KetBra, BraKet):
        expr = cls(psi, psi)
        assert expr.diff(x) == cls(dpsi, psi) + cls(psi, dpsi)
        assert expr.diff(x, n=2) == (
            cls(d2psi, psi) + 2 * cls(dpsi, dpsi) + cls(psi, d2psi)
        )
        series = expr.series_expand(x, about=0, order=2)
        assert series == (
            cls.create(psi_0, psi_0),
            cls(dpsi_0, psi_0) + cls(psi_0, dpsi_0),
            cls(d2psi_0, psi_0) / 2
            + cls(dpsi_0, dpsi_0)
            + cls(psi_0, d2psi_0) / 2,
        )


def test_bra_neutral_elements():
    """Test that bras have neutral elements that are bras themselves"""
    x = symbols('x', real=True)
    hs = LocalSpace(0)
    psi = KetSymbol('Psi', hs=hs)
    psi_x = KetSymbol('Psi', x, hs=hs)
    bra = Bra(psi)
    zero = Bra(ZeroKet)
    one = Bra(TrivialKet)

    for expr in (zero, ZeroKet.dag(), bra - bra, 0 * bra, Zero * bra):
        assert expr == zero
        assert expr.is_zero
    for expr in (bra, one, TrivialKet.dag(), Bra(psi_x).diff(x)):
        assert not expr.is_zero
    assert zero != ZeroKet
    assert bra**0 == one

    assert bra.diff(x) == zero
    assert bra.diff(x) * psi == Zero
    assert bra.diff(x) + bra == bra
    assert (x * bra).diff(x) == bra
    assert bra.series_expand(x, 0, 1) == (bra, zero)
    assert (x * bra).series_expand(x, 0, 2) == (zero, bra, zero)


def test_trivial_ket_products():
    """Test that `TrivialKet` is normalized, and spans the trivial space"""
    k = KetSymbol('k', hs=0)
    bra = Bra(TrivialKet)
    assert bra * TrivialKet is One
    assert (2 * bra) * (3 * TrivialKet) == 6
    assert TrivialKet * bra is IdentityOperator
    assert (TrivialKet * bra) * TrivialKet is TrivialKet
    assert (TrivialKet * bra) * k == k
    with pytest.raises(UnequalSpaces):
        bra * k


def test_products_in_different_spaces():
    """Test that a product of operators and a `TensorKet`, or a product of two
    instances of `TensorKet`, raises an exception if the Hilbert spaces don't
    match, including Hilbert spaces that overlap only partly"""
    A, B, C = (OperatorSymbol(s, hs=i) for (i, s) in enumerate('ABC'))
    D = OperatorSymbol('D', hs=LocalSpace(1) * LocalSpace(2))
    k, l, m = (KetSymbol(s, hs=i) for (i, s) in enumerate('klm'))

    for op in (A * C, B * C, A * B * C, A * D, B * D):
        with pytest.raises(SpaceTooLargeError):
            op * (k * l)
    assert (A * C) * (k * l * m) == (A * k) * (C * (l * m))
    assert (A * D) * (k * l * m) == (A * k) * (D * (l * m))

    for ket in (k * m, l * m, k * l * m):
        for ket1, ket2 in [(k * l, ket), (ket, k * l)]:
            with pytest.raises(UnequalSpaces):
                ket1.dag() * ket2
            with pytest.raises(UnequalSpaces):
                ket1 * ket2.dag()


def test_operator_times_ket_symbolic_space_labels():
    """Test that the product of an operator and a ket is unevaluated if it
    depends on a symbolic label whether the operator acts on the ket"""
    i, j = symbols('i, j', cls=IdxSym)
    h1, h2, h3 = LocalSpace(1), LocalSpace(2), LocalSpace(3)
    h_i, h_j = LocalSpace(StrLabel(i)), LocalSpace(StrLabel(j))
    A1, A2, A_i = (OperatorSymbol('A', hs=hs) for hs in (h1, h2, h_i))
    sig1, sig2, sig_i = (LocalSigma(0, 1, hs=hs) for hs in (h1, h2, h_i))
    k1, k2, k3, k_i, k_j = (
        BasisKet(1, hs=hs) for hs in (h1, h2, h3, h_i, h_j)
    )

    for op, ket, matching, excluded in [
        (sig1, k_i, {i: 1}, {i: 2}),
        (A1, k_i, {i: 1}, {i: 2}),
        (sig1, k_i * k_j, {i: 1, j: 2}, {i: 2, j: 3}),
        (sig1, k_i * k_j, {i: 2, j: 1}, {i: 2, j: 3}),
        (A1, k_i * k_j, {i: 1, j: 2}, {i: 2, j: 3}),
        (sig1, k_i * k2, {i: 1}, {i: 3}),
        (sig1 * sig2, k_i * k_j, {i: 1, j: 2}, {i: 1, j: 3}),
        (sig_i, k1, {i: 1}, {i: 2}),
        (A_i, k1, {i: 1}, {i: 2}),
        (sig_i, k1 * k2, {i: 2}, {i: 3}),
        (sig_i, k_j, {i: 1, j: 1}, {i: 1, j: 2}),
        (sig1 * A_i, k1 * k2, {i: 2}, {i: 3}),
    ]:
        expr = op * ket
        assert expr == OperatorTimesKet(op, ket)
        assert expr.space == ket.space
        assert expr.substitute(matching) == (
            op.substitute(matching) * ket.substitute(matching)
        )
        with pytest.raises(SpaceTooLargeError):
            expr.substitute(excluded)

    expr = sig1 * (k_i * k_j)
    assert expr.substitute({i: 1}) == BasisKet(0, hs=h1) * k_j
    assert expr.substitute({i: 1, j: 2}) == BasisKet(0, hs=h1) * k2
    # the factors of a ket are in different spaces
    assert sig1 * (k_i * k1) == k_i * BasisKet(0, hs=h1)
    assert sig_i * (k_i * k1) == BasisKet(0, hs=h_i) * k1

    # a collective operator
    op_sum = OperatorIndexedSum(sig_i, ranges=(IndexOverRange(i, 1, 2),))
    assert (op_sum * (k1 * k2)).doit() == (
        BasisKet(0, hs=h1) * k2 + k1 * BasisKet(0, hs=h2)
    )

    # not possible for any value of the labels
    for op, ket in [
        (sig1, k2),
        (sig1, k2 * k3),
        (sig1 * A_i, k2 * k3),
        (OperatorSymbol('A', hs=FullSpace), k_i),
        (sig_i, TrivialKet),
    ]:
        with pytest.raises(SpaceTooLargeError):
            op * ket


@pytest.mark.parametrize('hs', [FullSpace, LocalSpace(1)])
def test_tensor_products_with_trivial_space(hs):
    """Test the products of a `TensorKet` with one factor in the
    `TrivialSpace` and one factor in the `FullSpace` or a local space"""
    t1, t2 = (KetSymbol(s, hs=TrivialSpace) for s in ('t_1', 't_2'))
    f1, f2 = (KetSymbol(s, hs=hs) for s in ('f_1', 'f_2'))
    T = OperatorSymbol('T', hs=TrivialSpace)
    F = OperatorSymbol('F', hs=hs)
    ket1, ket2 = t1 * f1, t2 * f2

    assert ket1.dag() * ket2 == BraKet(ket1, ket2)
    assert (ket1.dag() * ket2).adjoint() == ket2.dag() * ket1
    assert ket1 * ket2.dag() == KetBra(ket1, ket2)
    assert (ket1 * ket2.dag()).space == hs
    assert (ket1 * ket2.dag()).dag() == ket2 * ket1.dag()
    assert (T * F) * ket1 == OperatorTimesKet(T * F, ket1)
    assert (T * F) * ket1 == T * (F * ket1) == F * (T * ket1)
    assert ket1.dag() * (F * ket2) == (ket1.dag() * F) * ket2


def test_basis_ket_simplify_scalar():
    """Test that simplifying a basis state has no effect, whether or not the
    Hilbert space has a basis"""
    x = symbols('x')
    i = IdxSym('i')
    hs_tls = LocalSpace('tls', basis=('g', 'e'))
    psi = KetSymbol('Psi', x, hs=2)
    for ket in (
        BasisKet(0, hs=1),
        BasisKet(FockIndex(i), hs=1),
        BasisKet(1, hs=hs_tls),
    ):
        assert ket.simplify_scalar() == ket
        assert (ket * psi).diff(x) == ket * psi.diff(x)
