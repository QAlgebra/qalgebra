import numpy as np
import pytest
import qutip
from numpy import sqrt
from scipy.linalg import expm
from sympy import I, conjugate, exp, symbols

from qalgebra.convert.to_qutip import (
    _time_dependent_to_qutip,
    convert_to_qutip,
)
from qalgebra.convert.to_sympy_matrix import convert_to_sympy_matrix
from qalgebra.core.abstract_quantum_algebra import Sum
from qalgebra.core.exceptions import (
    AlgebraError,
    BasisNotSetError,
    InfiniteSumError,
)
from qalgebra.core.hilbert_space_algebra import LocalSpace
from qalgebra.core.indexed_operations import IndexedSum
from qalgebra.core.operator_algebra import (
    Adjoint,
    IdentityOperator,
    LocalProjector,
    LocalSigma,
    OperatorSymbol,
    ScalarTimesOperator,
    ZeroOperator,
)
from qalgebra.core.scalar_algebra import (
    One,
    ScalarDerivative,
    ScalarIndexedSum,
    ScalarValue,
    Zero,
)
from qalgebra.core.scalar_algebra import sqrt as scalar_sqrt
from qalgebra.core.state_algebra import (
    BasisKet,
    Bra,
    BraKet,
    CoherentStateKet,
    KetBra,
    KetSymbol,
    OperatorTimesKet,
    TensorKet,
    TrivialKet,
    ZeroKet,
)
from qalgebra.core.super_operator_algebra import (
    IdentitySuperOperator,
    SPost,
    SPre,
    SuperOperatorSymbol,
    SuperOperatorTimesOperator,
    commutator,
    liouvillian,
)
from qalgebra.library.fock_operators import (
    Create,
    Destroy,
    Displace,
    Phase,
    Squeeze,
)
from qalgebra.library.spin_algebra import Jminus, Jplus, Jz, SpinSpace
from qalgebra.utils.indices import FockIndex, IdxSym, IndexOverFockSpace

_hs_counter = 0


def hs_name():
    global _hs_counter
    _hs_counter += 1
    return 'QT%d' % _hs_counter


def test_create_destoy():
    H = LocalSpace(hs_name(), dimension=5)
    ad = Create(hs=H)
    a = Create(hs=H).adjoint()
    aq = convert_to_qutip(a)
    for k in range(H.dimension - 1):
        assert abs(aq[k, k + 1] - sqrt(k + 1)) < 1e-10
    assert convert_to_qutip(ad) == convert_to_qutip(a).dag()


def test_N():
    H = LocalSpace(hs_name(), dimension=5)
    ad = Create(hs=H)
    a = Create(hs=H).adjoint()
    aq = convert_to_qutip(a).dag()
    assert aq == qutip.create(5)
    n = ad * a
    nq = convert_to_qutip(n)
    for k in range(H.dimension):
        assert abs(nq[k, k] - k) < 1e-10


@pytest.mark.parametrize("amplitude", [0.3, 0.2 + 0.1j])
def test_displace_squeeze_phase(amplitude):
    """Test the conversion of exponentials of Fock operators.

    The result must match the definition of the respective operator, up to the
    truncation of the Hilbert space.
    """
    N = 40
    low = slice(0, 10)  # levels that are unaffected by truncation
    H = LocalSpace(hs_name(), dimension=N)
    a = qutip.destroy(N).full()
    ad = a.conj().T
    c = np.conj(amplitude)

    op = convert_to_qutip(Displace(amplitude, hs=H)).full()
    expected = expm(amplitude * ad - c * a)
    assert np.allclose(op[low, low], expected[low, low])

    op = convert_to_qutip(Squeeze(amplitude, hs=H)).full()
    expected = expm(amplitude / 2 * ad @ ad - c / 2 * a @ a)
    assert np.allclose(op[low, low], expected[low, low])

    op = convert_to_qutip(Phase(0.3, hs=H)).full()
    assert np.allclose(op, expm(0.3j * ad @ a))


def test_adjoint_symbol():
    """Test the conversion of the adjoint of a mapped symbol"""
    H = LocalSpace(hs_name(), dimension=5)
    A = OperatorSymbol("A", hs=H)
    mapping = {A: qutip.create(5)}
    assert convert_to_qutip(A.dag(), mapping=mapping) == qutip.destroy(5)


@pytest.mark.parametrize(
    'hs',
    [
        SpinSpace('s', spin='1/2'),
        SpinSpace('s', spin='1/2', basis=('down', 'up')),
        SpinSpace('s', spin=1),
        SpinSpace('s', spin='3/2'),
        SpinSpace('s', spin=2),
    ],
)
def test_spin_operators(hs):
    """Test that spin operators are consistent with states and `LocalSigma`.

    The basis is in the order of the `basis_labels` of the `SpinSpace`, from
    the lowest to the highest level. Products of the converted factors must
    match the conversion of the product that the algebra calculates.
    """

    def assert_close(res, expected):
        # ZeroOperator and ZeroKet have no Hilbert space of their own
        if expected in (ZeroOperator, ZeroKet):
            assert res.norm() < 1e-12
        else:
            expected = convert_to_qutip(expected)
            assert res.dims == expected.dims
            assert np.allclose(res.full(), expected.full())

    spin_ops = [Jz(hs=hs), Jplus(hs=hs), Jminus(hs=hs)]
    spin = float(hs.spin)
    jz = convert_to_qutip(spin_ops[0]).full()
    assert np.allclose(jz, np.diag(np.arange(-spin, spin + 1)))
    for op in spin_ops:
        opq = convert_to_qutip(op)
        expected = np.array(convert_to_sympy_matrix(op)).astype(complex)
        assert np.allclose(opq.full(), expected)
        for label in hs.basis_labels:
            ket = BasisKet(label, hs=hs)
            assert_close(opq * convert_to_qutip(ket), op * ket)
            for label2 in hs.basis_labels:
                sigma = LocalSigma(label, label2, hs=hs)
                sigma_q = convert_to_qutip(sigma)
                assert_close(opq * sigma_q, op * sigma)
                assert_close(sigma_q * opq, sigma * op)
        for op2 in spin_ops:
            assert_close(opq * convert_to_qutip(op2), op * op2)


def test_sigma():
    H = LocalSpace(hs_name(), basis=("e", "g", "h"))
    sigma = LocalSigma('g', 'e', hs=H)
    sq = convert_to_qutip(sigma)
    assert sq[1, 0] == 1
    assert (sq**2).norm() == 0


def test_Pi():
    H = LocalSpace(hs_name(), basis=("e", "g", "h"))
    Pi_h = LocalProjector('h', hs=H)
    assert convert_to_qutip(Pi_h).tr() == 1
    assert convert_to_qutip(Pi_h) ** 2 == convert_to_qutip(Pi_h)


def test_tensor_product():
    H = LocalSpace(hs_name(), dimension=5)
    a = Create(hs=H).adjoint()
    H2 = LocalSpace(hs_name(), basis=("e", "g", "h"))
    sigma = LocalSigma('g', 'e', hs=H2)
    assert convert_to_qutip(sigma * a) == qutip.tensor(
        convert_to_qutip(a), convert_to_qutip(sigma)
    )


def test_local_sum():
    H = LocalSpace(hs_name(), dimension=5)
    ad = Create(hs=H)
    a = Create(hs=H).adjoint()
    assert convert_to_qutip(a + ad) == convert_to_qutip(a) + convert_to_qutip(
        ad
    )


def test_nonlocal_sum():
    H = LocalSpace(hs_name(), dimension=5)
    a = Create(hs=H).adjoint()
    H2 = LocalSpace(hs_name(), basis=("e", "g", "h"))
    sigma = LocalSigma('g', 'e', hs=H2)
    assert convert_to_qutip(a + sigma) ** 2 == convert_to_qutip(
        (a + sigma) * (a + sigma)
    )


def test_nonlocal_sum_times_local_operators():
    """Test that the order of non-commuting factors is preserved."""
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=3)
    ops = [Create(hs=hs1) + Create(hs=hs2), Destroy(hs=hs2), Destroy(hs=hs1)]
    a, one = qutip.destroy(3), qutip.qeye(3)
    a1, a2 = qutip.tensor(a, one), qutip.tensor(one, a)
    expected = (a1 + a2).dag() * a2 * a1
    for prod in [(ops[0] * ops[1]) * ops[2], ops[0] * (ops[1] * ops[2])]:
        assert prod == ops[0] * ops[2] * ops[1]
        assert (convert_to_qutip(prod) - expected).norm() < 1e-12
        assert (convert_to_qutip(prod.expand()) - expected).norm() < 1e-12


def test_scalar_coeffs():
    H = LocalSpace(hs_name(), dimension=5)
    a = Create(hs=H).adjoint()
    assert 2 * convert_to_qutip(a) == convert_to_qutip(2 * a)


def test_tensor_key():
    hs_mech = LocalSpace('m', dimension=5)
    hs_opt = LocalSpace('o', dimension=5)
    hs = hs_mech * hs_opt
    ket00 = hs.basis_state(0)
    ket0m = hs_mech.basis_state(0)
    ket0o = hs_opt.basis_state(0)
    qutip_ket00 = convert_to_qutip(ket00)
    qutip_ket0m = convert_to_qutip(ket0m)
    qutip_ket0o = convert_to_qutip(ket0o)
    expected = qutip.tensor(qutip_ket0m, qutip_ket0o)
    assert (qutip_ket00 - expected).norm() < 1e-15


def test_product_state_full_space():
    """Test the conversion of a state in a product space to a larger space.

    As for a state in a local space, the result has an identity for each
    additional factor, in the order of the local factors of the full space.
    """
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    hs3 = LocalSpace('3', dimension=4)
    full_space = hs1 * hs2 * hs3
    one = qutip.qeye(2)
    ket_a = BasisKet(0, hs=hs1) * BasisKet(3, hs=hs3)
    ket_b = BasisKet(2, hs=hs1) * BasisKet(1, hs=hs3)
    expected_a = qutip.tensor(qutip.basis(3, 0), one, qutip.basis(4, 3))
    expected_b = qutip.tensor(qutip.basis(3, 2), one, qutip.basis(4, 1))
    assert convert_to_qutip(ket_a, full_space=full_space) == expected_a
    assert convert_to_qutip(ket_a + 2j * ket_b, full_space=full_space) == (
        expected_a + 2j * expected_b
    )
    op_ket = OperatorTimesKet(Destroy(hs=hs3), ket_b)
    assert convert_to_qutip(op_ket, full_space=full_space) == (
        qutip.tensor(qutip.basis(3, 2), one, qutip.basis(4, 0))
    )


def test_trivial_ket():
    """Test that `TrivialKet` is converted to the identity.

    It is the neutral element of the tensor product, and a state is extended to
    the full space with an identity for each additional factor.
    """
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    for space, one in [
        (hs1, qutip.qeye(3)),
        (hs1 * hs2, qutip.qeye([3, 2])),
    ]:
        assert convert_to_qutip(TrivialKet, full_space=space) == one
        assert convert_to_qutip(Bra(TrivialKet), full_space=space) == one
        assert convert_to_qutip(2j * TrivialKet, full_space=space) == 2j * one
    # The `TrivialKet` is the factor for the space that a state is not in
    ket = BasisKet(2, hs=hs1)
    assert convert_to_qutip(ket, full_space=hs1 * hs2) == qutip.tensor(
        convert_to_qutip(ket), convert_to_qutip(TrivialKet, full_space=hs2)
    )
    with pytest.raises(AlgebraError) as exc_info:
        convert_to_qutip(TrivialKet)
    assert "Cannot convert object in TrivialSpace" in str(exc_info.value)


def test_operator_times_ket():
    """Test the conversion of an operator applied to a ket"""
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    a = Destroy(hs=hs1)
    ket = BasisKet(1, hs=hs1) + 2j * BasisKet(2, hs=hs1)
    expected = qutip.destroy(3) * (qutip.basis(3, 1) + 2j * qutip.basis(3, 2))
    assert convert_to_qutip(OperatorTimesKet(a, ket)) == expected

    ket = BasisKet(1, hs=hs1) * BasisKet(0, hs=hs2)
    ket += BasisKet(2, hs=hs1) * BasisKet(1, hs=hs2)
    expected = qutip.tensor(qutip.basis(3, 0), qutip.basis(2, 0)) + sqrt(
        2
    ) * qutip.tensor(qutip.basis(3, 1), qutip.basis(2, 1))
    assert convert_to_qutip(OperatorTimesKet(a, ket)) == expected


@pytest.mark.parametrize("amplitude", [0.5, 0.5 + 0.2j, I / 2])
def test_coherent_state(amplitude):
    """Test the conversion of a coherent state.

    The result must be the displaced vacuum state, in agreement with the
    conversion of `Displace`, also in a small Hilbert space.
    """
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    ket = CoherentStateKet(amplitude, hs=hs1)
    displace = Displace(amplitude, hs=hs1)
    expected = convert_to_qutip(displace) * qutip.basis(3, 0)
    res = convert_to_qutip(ket)
    assert res == expected
    assert abs(res.norm() - 1) < 1e-12
    assert res == convert_to_qutip(
        OperatorTimesKet(displace, BasisKet(0, hs=hs1))
    )
    assert convert_to_qutip(ket.dag()) == expected.dag()
    assert convert_to_qutip(KetBra.create(ket, ket)) == (
        expected * expected.dag()
    )
    assert convert_to_qutip(ket * BasisKet(1, hs=hs2)) == (
        qutip.tensor(expected, qutip.basis(2, 1))
    )
    assert convert_to_qutip(ket, full_space=hs1 * hs2) == (
        qutip.tensor(expected, qutip.qeye(2))
    )

    # Without truncation, this matches the expansion in Fock states
    hs = LocalSpace('1', dimension=30)
    ket = CoherentStateKet(amplitude, hs=hs)
    expected = convert_to_qutip(ket.to_fock_representation().doit())
    assert np.allclose(convert_to_qutip(ket).full(), expected.full())


def test_bra():
    """Test the conversion of bras"""
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    ket = BasisKet(0, hs=hs1) + 2j * BasisKet(1, hs=hs1)
    expected = qutip.basis(3, 0).dag() - 2j * qutip.basis(3, 1).dag()
    assert convert_to_qutip(ket.dag()) == expected
    ket = BasisKet(0, hs=hs1) * BasisKet(1, hs=hs2)
    expected = qutip.tensor(qutip.basis(3, 0), qutip.basis(2, 1)).dag()
    assert convert_to_qutip(ket.dag()) == expected


def test_ketbra():
    """Test the conversion of a `KetBra` in a local space"""
    hs = LocalSpace('1', dimension=3)
    ket0, ket1 = (BasisKet(n, hs=hs) for n in range(2))
    op = KetBra(ket0, ket1)
    expected = qutip.basis(3, 0) * qutip.basis(3, 1).dag()
    assert convert_to_qutip(op) == expected
    assert convert_to_qutip(2j * op) == 2j * expected
    assert convert_to_qutip(op + KetBra(ket1, ket1)) == (
        expected + qutip.fock_dm(3, 1)
    )
    assert convert_to_qutip(Destroy(hs=hs) * KetBra(ket1, ket0)) == (
        qutip.fock_dm(3, 0)
    )
    assert convert_to_qutip(KetBra(ket0, ket0 + 2j * ket1)) == (
        qutip.fock_dm(3, 0) - 2j * expected
    )
    psi = KetSymbol('Psi', hs=hs)
    mapping = {psi: qutip.coherent(3, 0.5)}
    assert convert_to_qutip(KetBra(ket0, psi), mapping=mapping) == (
        qutip.basis(3, 0) * qutip.coherent(3, 0.5).dag()
    )


def test_ketbra_full_space():
    """Test the conversion of a `KetBra` in a product space.

    The factors must be in the order of the local factors of the full space,
    even if the states are in a space whose factors are not adjacent.
    """
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    hs3 = LocalSpace('3', dimension=4)
    one1, one3 = qutip.qeye(3), qutip.qeye(4)

    op = KetBra(BasisKet(0, hs=hs2), BasisKet(1, hs=hs2))
    opq = qutip.basis(2, 0) * qutip.basis(2, 1).dag()
    for full_space in (hs1 * hs2, hs2 * hs1):
        res = convert_to_qutip(op, full_space=full_space)
        assert res == qutip.tensor(one1, opq)
    assert convert_to_qutip(op, full_space=hs1 * hs2 * hs3) == (
        qutip.tensor(one1, opq, one3)
    )

    op1 = KetBra(BasisKet(2, hs=hs1), BasisKet(0, hs=hs1))
    op1q = qutip.basis(3, 2) * qutip.basis(3, 0).dag()
    for product in (op * op1, op1 * op):
        assert convert_to_qutip(product) == qutip.tensor(op1q, opq)

    # an entangled state of the first and the last factor
    ket = BasisKet(0, hs=hs1) * BasisKet(3, hs=hs3)
    ket += 1j * BasisKet(2, hs=hs1) * BasisKet(1, hs=hs3)
    dm = convert_to_qutip(KetBra(ket, ket), full_space=hs1 * hs2 * hs3)
    expected = 0
    for n in range(2):
        ketq = qutip.tensor(
            qutip.basis(3, 0), qutip.basis(2, n), qutip.basis(4, 3)
        ) + 1j * qutip.tensor(
            qutip.basis(3, 2), qutip.basis(2, n), qutip.basis(4, 1)
        )
        expected += ketq * ketq.dag()
    assert dm == expected


def test_symbol():
    expN = OperatorSymbol("expN", hs=1)
    hs1 = LocalSpace("sym1", dimension=10)
    hs2 = LocalSpace("sym2", dimension=5)
    N = Create(hs=hs1) * Destroy(hs=hs1)

    M = Create(hs=hs2) * Destroy(hs=hs2)

    converter1 = {expN: convert_to_qutip(N).expm()}
    expNq = convert_to_qutip(expN, mapping=converter1)

    assert (
        np.linalg.norm(expNq.full() - (convert_to_qutip(N).expm().full()))
        < 1e-8
    )

    expNMq = convert_to_qutip(expN * M, mapping=converter1)

    assert (
        np.linalg.norm(
            expNMq.full()
            - (
                qutip.tensor(
                    convert_to_qutip(N).expm(), convert_to_qutip(M)
                ).full()
            )
        )
        < 1e-8
    )

    converter2 = {expN: lambda expr: convert_to_qutip(N).expm()}
    expNq = convert_to_qutip(expN, mapping=converter2)

    assert (
        np.linalg.norm(expNq.full() - (convert_to_qutip(N).expm().full()))
        < 1e-8
    )

    expNMq = convert_to_qutip(expN * M, mapping=converter1)

    assert (
        np.linalg.norm(
            expNMq.full()
            - (
                qutip.tensor(
                    convert_to_qutip(N).expm(), convert_to_qutip(M)
                ).full()
            )
        )
        < 1e-8
    )


def test_mapping_full_space():
    """Test that mapped objects are extended to the full space"""
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    hs3 = LocalSpace('3', dimension=4)
    full_space = hs1 * hs2 * hs3
    one1, one2, one3 = (qutip.qeye(n) for n in (3, 2, 4))

    A = OperatorSymbol('A', hs=hs1)
    C = OperatorSymbol('C', hs=hs3)
    AC = OperatorSymbol('AC', hs=hs1 * hs3)
    psi = KetSymbol('Psi', hs=hs1)
    phi = KetSymbol('Phi', hs=hs1 * hs3)
    S = SuperOperatorSymbol('S', hs=hs1)
    T = SuperOperatorSymbol('T', hs=hs1 * hs3)
    a, c = qutip.rand_dm(3, seed=1), qutip.rand_unitary(4, seed=2)
    a1, a2, c1, c2 = a, a**2, c, c.dag()
    psi_q, chi_q = qutip.rand_ket(3, seed=3), qutip.rand_ket(4, seed=4)
    mapping = {
        A: a,
        C: lambda expr: c,
        AC: qutip.tensor(a1, c1) + 2j * qutip.tensor(a2, c2),
        psi: psi_q,
        phi: (
            qutip.tensor(psi_q, chi_q)
            + 2j * qutip.tensor(qutip.basis(3, 0), qutip.basis(4, 1))
        ),
        S: qutip.to_super(a),
        T: qutip.sprepost(qutip.tensor(a1, c1), qutip.tensor(a2, c2)),
    }

    b = qutip.destroy(2)
    op1, op3 = qutip.tensor(a, one2, one3), qutip.tensor(one1, one2, c)
    phi_ext = qutip.tensor(psi_q, one2, chi_q)
    phi_ext += 2j * qutip.tensor(qutip.basis(3, 0), one2, qutip.basis(4, 1))
    for expr, expected in [
        (A, op1),
        (A.dag() + C, op1.dag() + op3),
        (A + Destroy(hs=hs2), op1 + qutip.tensor(one1, b, one3)),
        (A * C, op1 * op3),
        (
            AC,
            qutip.tensor(a1, one2, c1) + 2j * qutip.tensor(a2, one2, c2),
        ),
        (psi, qutip.tensor(psi_q, one2, one3)),
        (psi.dag(), qutip.tensor(psi_q, one2, one3).dag()),
        (phi, phi_ext),
        (OperatorTimesKet(C, phi), op3 * phi_ext),
        (KetBra(phi, phi), phi_ext * phi_ext.dag()),
        (SPre(A), qutip.spre(op1)),
        (S, qutip.sprepost(op1, op1.dag())),
        (
            T,
            qutip.sprepost(
                qutip.tensor(a1, one2, c1), qutip.tensor(a2, one2, c2)
            ),
        ),
    ]:
        res = convert_to_qutip(expr, full_space=full_space, mapping=mapping)
        assert res.dims == expected.dims
        assert np.allclose(res.full(), expected.full())

    # the full space is implied by the sum
    res = convert_to_qutip(A + Destroy(hs=hs2), mapping={A: a})
    assert res == qutip.tensor(a, one2) + qutip.tensor(one1, b)

    # an object that is already in the full space
    mapping = {A: qutip.tensor(a, one2)}
    assert convert_to_qutip(A + Destroy(hs=hs2), mapping=mapping) == res

    with pytest.raises(ValueError) as exc_info:
        convert_to_qutip(A, full_space=full_space, mapping=mapping)
    assert "Cannot extend object" in str(exc_info.value)


def test_mapping_nonlocal_products():
    """Test products with mapped symbols on a product space.

    The spaces of the factors may overlap, and the local factors of a space do
    not have to be adjacent in the full space.
    """
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    hs3 = LocalSpace('3', dimension=4)
    hs4 = LocalSpace('4', dimension=2)
    one1, one2, one3, one4 = (qutip.qeye(n) for n in (3, 2, 4, 2))
    A = OperatorSymbol('A', hs=hs1 * hs3)
    B = OperatorSymbol('B', hs=hs2 * hs3)
    b2, b3 = Destroy(hs=hs2), Destroy(hs=hs3)
    # operators of the form ∑ᵢ xᵢ ⊗ yᵢ that do not factorize
    x = [qutip.rand_unitary(3, seed=n) for n in (1, 2)]
    y = [qutip.rand_unitary(4, seed=n) for n in (3, 4)]
    u = [qutip.rand_unitary(2, seed=n) for n in (5, 6)]
    v = [qutip.rand_unitary(4, seed=n) for n in (7, 8)]
    mapping = {
        A: sum(qutip.tensor(x[i], y[i]) for i in range(2)),
        B: sum(qutip.tensor(u[i], v[i]) for i in range(2)),
    }
    a = sum(qutip.tensor(x[i], one2, y[i]) for i in range(2))
    b = sum(qutip.tensor(one1, u[i], v[i]) for i in range(2))
    b2q = qutip.tensor(one1, qutip.destroy(2), one3)
    b3q = qutip.tensor(one1, one2, qutip.destroy(4))
    full_space = hs1 * hs2 * hs3
    for expr, expected in [
        (A * b2, a * b2q),
        (A * b3, a * b3q),
        (b3 * A, b3q * a),
        (A * B, a * b),
        (B * A, b * a),
        (b3 * B * A.dag() * b2, b3q * b * a.dag() * b2q),
        (A * (b2 + 2j * b3), a * (b2q + 2j * b3q)),
        (2j * A * b2 + b3, 2j * a * b2q + b3q),
    ]:
        for space, ext in [(full_space, None), (full_space * hs4, one4)]:
            res = convert_to_qutip(expr, full_space=space, mapping=mapping)
            if ext is not None:
                expected = qutip.tensor(expected, ext)
            assert res.dims == expected.dims
            assert np.allclose(res.full(), expected.full())
    # the full space is implied by the product
    res = convert_to_qutip(A * b2, mapping=mapping)
    assert res.dims == b2q.dims
    assert np.allclose(res.full(), (a * b2q).full())

    with pytest.raises(ValueError) as exc_info:
        convert_to_qutip(A * b2)
    assert "Cannot convert" in str(exc_info.value)


def test_mapping_nonlocal_tensor_ket():
    """Test tensor products with mapped kets on a product space"""
    spaces = [LocalSpace(str(n), dimension=n) for n in (2, 3, 4, 5)]
    hs2, hs3, hs4, hs5 = spaces
    phi = KetSymbol('Phi', hs=hs2 * hs4)
    chi = KetSymbol('Chi', hs=hs3 * hs5)
    ket = BasisKet(1, hs=hs3)
    x = [qutip.rand_ket(2, seed=n) for n in (1, 2)]
    y = [qutip.rand_ket(4, seed=n) for n in (3, 4)]
    u = [qutip.rand_ket(3, seed=n) for n in (5, 6)]
    v = [qutip.rand_ket(5, seed=n) for n in (7, 8)]
    mapping = {
        phi: sum(qutip.tensor(x[i], y[i]) for i in range(2)),
        chi: sum(qutip.tensor(u[i], v[i]) for i in range(2)),
    }

    expected = sum(
        qutip.tensor(x[i], qutip.basis(3, 1), y[i]) for i in range(2)
    )
    res = convert_to_qutip(phi * ket, mapping=mapping)
    assert res.isket
    assert res.dims == expected.dims
    assert np.allclose(res.full(), expected.full())
    res = convert_to_qutip((phi * ket).dag(), mapping=mapping)
    assert np.allclose(res.full(), expected.dag().full())

    expected = sum(
        qutip.tensor(x[i], qutip.basis(3, 1), y[i], qutip.qeye(5))
        for i in range(2)
    )
    res = convert_to_qutip(
        phi * ket, full_space=hs2 * hs3 * hs4 * hs5, mapping=mapping
    )
    assert res.dims == expected.dims
    assert np.allclose(res.full(), expected.full())

    expected = sum(
        qutip.tensor(x[i], u[j], y[i], v[j])
        for i in range(2)
        for j in range(2)
    )
    res = convert_to_qutip(phi * chi, mapping=mapping)
    assert res.dims == expected.dims
    assert np.allclose(res.full(), expected.full())

    with pytest.raises(ValueError) as exc_info:
        convert_to_qutip(phi * ket)
    assert "Cannot convert" in str(exc_info.value)


def test_mapping_composite_factors():
    """Test mapped sums that are part of a factor in a product.

    The mapped objects are random, so they don't match the conversion of the
    terms in the sum.
    """
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    hs3 = LocalSpace('3', dimension=4)
    a, b, c = (Destroy(hs=hs) for hs in (hs1, hs2, hs3))
    one1, one2, one3 = (qutip.qeye(n) for n in (3, 2, 4))
    a_q = qutip.tensor(qutip.destroy(3), one2, one3)
    b_q = qutip.tensor(one1, qutip.destroy(2), one3)
    c_q = qutip.tensor(one1, one2, qutip.destroy(4))
    ab_q = qutip.rand_dm([3, 2], seed=1) + 1j * qutip.rand_dm([3, 2], seed=2)
    x_q = qutip.rand_dm(3, seed=3)
    mapping = {a + b: ab_q, a + a.dag(): lambda expr: x_q}
    ab_q, x_q = qutip.tensor(ab_q, one3), qutip.tensor(x_q, one2, one3)
    for expr, expected in [
        ((a + b) * c, ab_q * c_q),
        ((a + b) * (b + c), ab_q * (b_q + c_q)),
        ((a + b) * (a + b) * c, ab_q * ab_q * c_q),
        ((a + a.dag()) * (b + c), x_q * (b_q + c_q)),
        # nested more deeply
        ((2j * (a + b) + c) * b, (2j * ab_q + c_q) * b_q),
        (
            ((a + b) * c + b) * (a + c),
            (ab_q * c_q + b_q) * (a_q + c_q),
        ),
        (Adjoint(a + b) * c, ab_q.dag() * c_q),
        (
            SuperOperatorTimesOperator(SPre(a) + SPost(c), a + b) * b,
            (a_q * ab_q + ab_q * c_q) * b_q,
        ),
        (SPre((a + b) * c), qutip.spre(ab_q * c_q)),
    ]:
        res = convert_to_qutip(expr, mapping=mapping)
        assert res.dims == expected.dims
        assert np.allclose(res.full(), expected.full())

    ket = BasisKet(0, hs=hs1) * BasisKet(1, hs=hs2)
    ket += BasisKet(1, hs=hs1) * BasisKet(0, hs=hs2)
    ket_q = qutip.rand_ket([3, 2], seed=4)
    mapping[ket] = ket_q
    zero, one = (BasisKet(n, hs=hs3) for n in range(2))
    zero_q, one_q = (qutip.basis(4, n) for n in range(2))
    psi, psi_q = ket * one, qutip.tensor(ket_q, one_q)
    for expr, expected in [
        (psi, psi_q),
        (psi.dag(), psi_q.dag()),
        (
            TensorKet(ket, zero + 2j * one),
            qutip.tensor(ket_q, zero_q + 2j * one_q),
        ),
        (OperatorTimesKet(a + b, psi), ab_q * psi_q),
        (TensorKet(OperatorTimesKet(a + b, ket), one), ab_q * psi_q),
        (KetBra(psi, psi), psi_q * psi_q.dag()),
        (
            KetBra(ket, ket) * c,
            qutip.tensor(ket_q * ket_q.dag(), one3) * c_q,
        ),
    ]:
        res = convert_to_qutip(expr, mapping=mapping)
        assert res.shape == expected.shape
        assert np.allclose(res.full(), expected.full())


def test_mapping_full_space_object_in_product():
    """Test that a factor in a product cannot be mapped to an object that
    already has all the factors of the full space.
    """
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    hs3 = LocalSpace('3', dimension=4)
    A = OperatorSymbol('A', hs=hs1)
    psi = KetSymbol('Psi', hs=hs1)
    phi = KetSymbol('Phi', hs=hs2 * hs3)
    b = Destroy(hs=hs2)
    mapping = {
        A: qutip.tensor(qutip.create(3), qutip.qeye(2)),
        psi: qutip.tensor(qutip.basis(3, 1), qutip.qeye(2)),
        phi: qutip.tensor(qutip.basis(2, 1), qutip.basis(4, 1)),
    }
    for expr in [
        A * b,
        A * b + A,
        A * (Destroy(hs=hs1) + b),
        psi * BasisKet(0, hs=hs2),
        psi * phi,
    ]:
        with pytest.raises(ValueError) as exc_info:
            convert_to_qutip(expr, mapping=mapping)
        assert "must be in space" in str(exc_info.value)

    # without any other space, the object does not have to be combined
    expected = mapping[A] * mapping[A].dag()
    assert convert_to_qutip(A * A.dag(), mapping=mapping) == expected


def test_mapping_internal_tensor_structure():
    """Test that an object for a local space may be a tensor product, if its
    size matches the dimension of the space"""
    hs1 = LocalSpace('1', dimension=4)
    hs2 = LocalSpace('2', dimension=3)
    A = OperatorSymbol('A', hs=hs1)
    psi = KetSymbol('Psi', hs=hs1)
    mapping = {
        A: qutip.tensor(qutip.sigmax(), qutip.sigmay()),
        psi: qutip.tensor(qutip.basis(2, 1), qutip.basis(2, 0)),
    }
    assert convert_to_qutip(A * Destroy(hs=hs2), mapping=mapping) == (
        qutip.tensor(mapping[A], qutip.destroy(3))
    )
    assert convert_to_qutip(psi * BasisKet(1, hs=hs2), mapping=mapping) == (
        qutip.tensor(mapping[psi], qutip.basis(3, 1))
    )


def test_time_dependent_to_qutip():
    """Test conversion of a time-dependent Hamiltonian"""
    Hil = LocalSpace(hs_name(), dimension=5)
    ad = Create(hs=Hil)
    a = Create(hs=Hil).adjoint()

    w, g, t = symbols('w, g, t', real=True)

    H = ad * a + (a + ad)
    assert _time_dependent_to_qutip(H) == convert_to_qutip(H)

    H = g * t * a
    res = _time_dependent_to_qutip(H, time_symbol=t)
    assert res[0] == convert_to_qutip(a)
    assert res[1](1, {}) == g
    assert res[1](1, {g: 2}) == 2

    H = ad * a + g * t * (a + ad)
    res = _time_dependent_to_qutip(H, time_symbol=t)
    assert len(res) == 3
    assert res[0] == convert_to_qutip(ad * a)
    assert res[1][0] == convert_to_qutip(ad)
    assert res[1][1](1, {}) == g
    assert res[2][0] == convert_to_qutip(a)
    assert res[2][1](1, {}) == g

    res = _time_dependent_to_qutip(H, time_symbol=t, convert_as='str')
    terms = [term for H, term in res[1:]]
    assert terms == ['g*t', 'g*t']

    H = (ad * a + t * (a + ad)) ** 2
    res = _time_dependent_to_qutip(H, time_symbol=t, convert_as='str')
    assert len(res) == 9
    terms = sorted([term for H, term in res[1:]])
    expected = sorted(
        [
            str(op.coeff.val)
            for op in H.expand().operands
            if isinstance(op, ScalarTimesOperator)
        ]
    )
    assert terms == expected


def test_trivial_space_conversion():
    """Test that the conversion of objects in TrivialSpace gives useful error
    messages and that the conversion works successfully if the full Hilbert
    space is given explicitly

    This tests the resolution of issue #48
    """

    with pytest.raises(AlgebraError) as excinfo:
        O = convert_to_qutip(ZeroOperator)
    assert "Cannot convert object in TrivialSpace" in str(excinfo.value)

    O = convert_to_qutip(ZeroOperator, full_space=LocalSpace(0, dimension=10))
    assert np.linalg.norm((O.full() - np.zeros((10, 10)))) == 0.0


def test_superoperators():
    """Test the conversion of superoperators"""
    H = LocalSpace(hs_name(), dimension=5)
    a = qutip.destroy(5)
    A = Destroy(hs=H)
    assert convert_to_qutip(SPre(A)) == qutip.spre(a)
    assert convert_to_qutip(SPost(A)) == qutip.spost(a)
    assert convert_to_qutip(SPre(A) + 2 * SPost(A)) == (
        qutip.spre(a) + 2 * qutip.spost(a)
    )
    identity = convert_to_qutip(IdentitySuperOperator, full_space=H)
    assert identity == qutip.spre(qutip.qeye(5))


def test_superoperator_adjoint():
    """Test that the adjoint of a superoperator is the conjugate transpose of
    its matrix, and fulfills the definition of the Hilbert-Schmidt adjoint"""
    hs1 = LocalSpace('1', dimension=2)
    hs2 = LocalSpace('2', dimension=3)
    hs = hs1 * hs2
    A, B = (OperatorSymbol(label, hs=hs1) for label in 'AB')
    C = OperatorSymbol('C', hs=hs2)
    H, M, N = (OperatorSymbol(label, hs=hs) for label in 'HMN')
    S = SuperOperatorSymbol('S', hs=hs1)
    z = symbols('z')
    rng = np.random.default_rng(1)

    def rand_op(*dims):
        n = int(np.prod(dims))
        array = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        return qutip.Qobj(array, dims=[list(dims), list(dims)])

    mapping = {A: rand_op(2), B: rand_op(2), C: rand_op(3), z: 0.3 - 0.7j}
    mapping.update({op: rand_op(2, 3) for op in (H, M, N)})
    mapping[S] = qutip.sprepost(rand_op(2), rand_op(2))

    def convert(expr):
        return convert_to_qutip(expr, full_space=hs, mapping=mapping)

    def inner_product(op1, op2):
        return (convert(op1).dag() * convert(op2)).tr()

    for sop in [
        IdentitySuperOperator,
        SPre(A),
        SPost(A),
        SPre(A + z * B),
        SPost(z * A * B + C),
        z * SPre(A) * SPost(B * C) + 2j * SPost(H) * SPre(B),
        (SPre(A) + z * SPost(C)) * (SPost(H) - 1j * SPre(H * B)),
        -1j * commutator(H),
        liouvillian(H, [A, z * B, A * C + z * H]),
        S,
        SPre(A) + z * S * SPost(H),
    ]:
        sop_dag = sop.dag()
        _assert_close(convert(sop_dag), convert(sop).dag())
        _assert_close(convert(sop_dag.expand()), convert(sop).dag())
        _assert_close(convert(sop.expand().dag()), convert(sop).dag())
        assert np.isclose(
            inner_product(M, sop * N), inner_product(sop_dag * M, N)
        )


def test_superoperator_times_operator():
    """Test the conversion of a superoperator applied to an operator"""
    H = LocalSpace(hs_name(), dimension=5)
    a = qutip.destroy(5)
    A = Destroy(hs=H)
    B = LocalSigma(1, 3, hs=H)
    b = qutip.basis(5, 1) * qutip.basis(5, 3).dag()
    sop = SPre(A) + 2 * SPost(A)
    expr = SuperOperatorTimesOperator(sop, B)
    assert convert_to_qutip(expr) == a * b + 2 * b * a


def test_superoperators_full_space():
    """Test the conversion of superoperators in a larger Hilbert space.

    The result must act on all of the full space, with the factors in the order
    of its local factors, just like the identity superoperator.
    """
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    hs3 = LocalSpace('3', dimension=4)
    full_space = hs1 * hs2 * hs3
    A, C = Destroy(hs=hs1), Create(hs=hs3)
    a = qutip.tensor(qutip.destroy(3), qutip.qeye(2), qutip.qeye(4))
    c = qutip.tensor(qutip.qeye(3), qutip.qeye(2), qutip.create(4))
    for expr, expected in [
        (SPre(A), qutip.spre(a)),
        (SPost(C), qutip.spost(c)),
        (SPre(A) + 2j * SPost(A), qutip.spre(a) + 2j * qutip.spost(a)),
        (SPre(A) + SPost(C), qutip.spre(a) + qutip.spost(c)),
        (SPre(A) * SPost(A), qutip.spre(a) * qutip.spost(a)),
        (SPre(A) * SPost(C), qutip.spre(a) * qutip.spost(c)),
        (SPre(A * C), qutip.spre(a * c)),
    ]:
        assert convert_to_qutip(expr, full_space=full_space) == expected

    # the full space is implied if the factors act on different spaces
    a = qutip.tensor(qutip.destroy(3), qutip.qeye(4))
    c = qutip.tensor(qutip.qeye(3), qutip.create(4))
    res = convert_to_qutip(SPre(A) + SPost(C))
    assert res == qutip.spre(a) + qutip.spost(c)
    B = LocalSigma(1, 2, hs=hs3)
    b = qutip.tensor(
        qutip.qeye(3), qutip.basis(4, 1) * qutip.basis(4, 2).dag()
    )
    expr = SuperOperatorTimesOperator(SPre(A) + SPost(C), B)
    assert convert_to_qutip(expr) == a * b + b * c


def _assert_close(res, expected):
    assert res.dims == expected.dims
    assert np.allclose(res.full(), expected.full())


@pytest.mark.parametrize(
    "scalar, number",
    [
        (Zero, 0),
        (One, 1),
        (ScalarValue(2), 2),
        (ScalarValue(0.5 - 2j), 0.5 - 2j),
        (ScalarValue(I / 2), 0.5j),
    ],
)
def test_scalar(scalar, number):
    """Test that a number is converted to a multiple of the identity"""
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    for space, identity in [
        (hs1, qutip.qeye(3)),
        (hs1 * hs2, qutip.tensor(qutip.qeye(3), qutip.qeye(2))),
    ]:
        res = convert_to_qutip(scalar, full_space=space)
        _assert_close(res, number * identity)
        # a scalar must be equivalent to the scalar times `IdentityOperator`
        _assert_close(
            res, convert_to_qutip(scalar * IdentityOperator, full_space=space)
        )
    with pytest.raises(AlgebraError) as exc_info:
        convert_to_qutip(scalar)
    assert "Cannot convert object in TrivialSpace" in str(exc_info.value)


def test_scalar_expressions():
    """Test the conversion of scalars that contain a `BraKet`, both on their
    own and as a coefficient.

    The states are in different Hilbert spaces, which are all smaller than the
    full space.
    """
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    hs3 = LocalSpace('3', dimension=4)
    i = IdxSym('i')
    psi, phi = (KetSymbol(label, hs=hs1) for label in ('Psi', 'Phi'))
    chi, xi = (KetSymbol(label, hs=hs1 * hs3) for label in ('Chi', 'Xi'))
    ket_i = KetSymbol('Psi', i, hs=hs2)
    psi_q, phi_q = (qutip.rand_ket(3, seed=n) for n in (1, 2))
    chi_q, xi_q = (qutip.rand_ket([3, 4], seed=n) for n in (3, 4))
    kets_q = [qutip.rand_ket(2, seed=n) for n in (5, 6, 7)]
    a = Destroy(hs=hs1)
    mapping = {psi: psi_q, phi: lambda expr: phi_q, chi: chi_q, xi: xi_q}
    mapping.update(
        {KetSymbol('Psi', n, hs=hs2): ket for n, ket in enumerate(kets_q)}
    )

    def inner(bra, ket):
        return np.vdot(bra.full(), ket.full())

    p, p_val = psi.dag() * phi, inner(psi_q, phi_q)
    q, q_val = chi.dag() * xi, inner(chi_q, xi_q)
    ket = (1 + 2j) * psi + 1j * a * phi
    ket_q = (1 + 2j) * psi_q + 1j * qutip.destroy(3) * phi_q
    overlap = BasisKet(1, hs=hs2).dag() * ket_i
    for scalar, number in [
        (p, p_val),
        (p.dag(), np.conj(p_val)),
        (q, q_val),
        (ket.dag() * phi, inner(ket_q, phi_q)),
        (phi.dag() * ket, inner(phi_q, ket_q)),
        (ket.dag() * ket, inner(ket_q, ket_q)),
        (p + q + 2j, p_val + q_val + 2j),
        (3j * p * q, 3j * p_val * q_val),
        (p**2 / q, p_val**2 / q_val),
        (scalar_sqrt(p), np.sqrt(p_val)),
        (
            scalar_sqrt((psi.dag() * ket) ** 2 + q),
            np.sqrt(inner(psi_q, ket_q) ** 2 + q_val),
        ),
        (p.real + 1j * p.imag, p_val),
        (
            Sum(i, 0, 2)((i + 1) * overlap),
            sum((n + 1) * k.full()[1, 0] for n, k in enumerate(kets_q)),
        ),
    ]:
        for space, dims in [
            (hs2, [2]),
            (hs1 * hs3, [3, 4]),
            (hs1 * hs2 * hs3, [3, 2, 4]),
        ]:
            _assert_close(
                convert_to_qutip(scalar, full_space=space, mapping=mapping),
                number * qutip.qeye(dims),
            )
        a_q = qutip.destroy(3)
        for expr, expected in [
            (a * scalar, number * a_q),
            (scalar * a, number * a_q),
            (psi * scalar, number * psi_q),
            (scalar * psi, number * psi_q),
            ((psi * scalar).dag(), (number * psi_q).dag()),
            (scalar * SPre(a), number * qutip.spre(a_q)),
        ]:
            res = convert_to_qutip(expr, mapping=mapping)
            _assert_close(res, expected)
        b = Destroy(hs=hs2)
        _assert_close(
            convert_to_qutip((a * scalar + b.dag()) * b, mapping=mapping),
            (
                number * qutip.tensor(a_q, qutip.qeye(2))
                + qutip.tensor(qutip.qeye(3), qutip.create(2))
            )
            * qutip.tensor(qutip.qeye(3), qutip.destroy(2)),
        )


def test_indexed_sum():
    """Test indexed sums of operators and states"""
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    i = IdxSym('i')
    ket = BasisKet(FockIndex(i), hs=hs1)
    N = Sum(i, hs1)(i * ket * ket.dag())
    _assert_close(
        convert_to_qutip(N, full_space=hs1 * hs2),
        qutip.tensor(qutip.num(3), qutip.qeye(2)),
    )
    psi = Sum(i, hs1)((i + 1) * ket)
    psi_q = qutip.Qobj([[1], [2], [3]])
    _assert_close(convert_to_qutip(psi), psi_q)
    _assert_close(convert_to_qutip(psi.dag()), psi_q.dag())
    _assert_close(
        convert_to_qutip(psi.dag() * N * psi, full_space=hs2),
        (4 + 2 * 9) * qutip.qeye(2),
    )
    infinite = Sum(i, LocalSpace('0'))(1 / (i + 1) * Destroy(hs=hs1))
    with pytest.raises(InfiniteSumError):
        convert_to_qutip(infinite)


def test_braket_spin_and_coherent_states():
    """Test a `BraKet` of states that are not symbols"""
    hs = SpinSpace('s', spin=1)
    psi = KetSymbol('Psi', hs=hs)
    ket = (BasisKet('-1', hs=hs) + 1j * BasisKet('+1', hs=hs)) / 2
    scalar = ket.dag() * Jz(hs=hs) * psi
    res = convert_to_qutip(
        scalar,
        full_space=LocalSpace('1', dimension=2),
        mapping={psi: qutip.Qobj([[1], [2], [3j]])},
    )
    _assert_close(res, (-1 / 2 + 3 / 2) * qutip.qeye(2))

    # coherent states are evaluated in the truncated Hilbert space
    for dimension in (3, 40):
        hs = LocalSpace('1', dimension=dimension)
        alpha, beta = 0.5 + 0.2j, -0.3j
        ket1, ket2 = (CoherentStateKet(z, hs=hs) for z in (alpha, beta))
        scalar = BraKet(ket1, ket2)
        number = np.vdot(
            convert_to_qutip(ket1).full(), convert_to_qutip(ket2).full()
        )
        res = convert_to_qutip(scalar * IdentityOperator, full_space=hs)
        _assert_close(res, number * qutip.qeye(dimension))
    exact = np.exp(
        -(abs(alpha) ** 2) / 2 - abs(beta) ** 2 / 2 + np.conj(alpha) * beta
    )
    assert abs(number - exact) < 1e-12


def test_braket_amplitude():
    """Test operators and states with an amplitude that is not a number"""
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    x = symbols('x')
    psi, phi = (KetSymbol(label, hs=hs2) for label in ('Psi', 'Phi'))
    mapping = {psi: qutip.basis(2, 0), phi: qutip.Qobj([[0.3j], [1]])}
    for cls in (Displace, Squeeze, Phase, CoherentStateKet):
        expected = convert_to_qutip(cls(0.3j, hs=hs1))
        res = convert_to_qutip(cls(psi.dag() * phi, hs=hs1), mapping=mapping)
        _assert_close(res, expected)
        res = convert_to_qutip(cls(3 * x, hs=hs1), mapping={x: 0.1j})
        _assert_close(res, expected)
    # Without truncation, the expansion in Fock states gives the same state
    hs = LocalSpace('1', dimension=20)
    ket = CoherentStateKet(psi.dag() * phi, hs=hs)
    expected = convert_to_qutip(CoherentStateKet(0.3j, hs=hs))
    expr = ket.to_fock_representation()
    for res in (expr, expr.doit([IndexedSum])):
        _assert_close(convert_to_qutip(res, mapping=mapping), expected)


def test_scalar_mapping():
    """Test the conversion with a `mapping` for scalars and symbols"""
    hs = LocalSpace('1', dimension=3)
    a, a_q = Destroy(hs=hs), qutip.destroy(3)
    x, y = symbols('x, y')
    i = IdxSym('i')
    psi, phi = (KetSymbol(label, hs=hs) for label in ('Psi', 'Phi'))
    p = psi.dag() * phi
    psi_q, phi_q = qutip.Qobj([[1], [2], [0]]), qutip.Qobj([[0], [1j], [1]])
    mapping = {x: 0.5j, y: lambda expr: 2, p: 3}
    for scalar, number in [
        (ScalarValue(x), 0.5j),
        (ScalarValue(x * y + 1), 1 + 1j),
        (ScalarValue(conjugate(x) * exp(y)), -0.5j * np.exp(2)),
        (p, 3),
        (x * p + y, 2 + 1.5j),
        # the index symbol is not affected by a `mapping`
        (
            ScalarIndexedSum(x**i, ranges=IndexOverFockSpace(i, hs)),
            0.75 + 0.5j,
        ),
    ]:
        for m in (mapping, {**mapping, i: 7}):
            res = convert_to_qutip(scalar, full_space=hs, mapping=m)
            _assert_close(res, number * qutip.qeye(3))
            res = convert_to_qutip(a * scalar, mapping=m)
            _assert_close(res, number * a_q)

    # the scalar is not affected by expanding a product
    b, b_q = Destroy(hs=LocalSpace('2', dimension=2)), qutip.destroy(2)
    scalar = BraKet(psi + phi, psi)
    _assert_close(
        convert_to_qutip((scalar * a + b.dag()) * b, mapping={scalar: 3}),
        3 * qutip.tensor(a_q, b_q)
        + qutip.tensor(qutip.qeye(3), b_q.dag() * b_q),
    )

    # the `mapping` applies to the bra separately from the ket
    res = convert_to_qutip(p * a, mapping={psi.dag(): psi_q.dag(), phi: phi_q})
    _assert_close(res, 2j * a_q)

    # principal value of the root of a negative number
    for number in (-4, complex(-4, -0.0), np.float64(-4)):
        res = convert_to_qutip(a * scalar_sqrt(p), mapping={p: number})
        _assert_close(res, 2j * a_q)

    # an object for a scalar on its own
    res = convert_to_qutip(p, full_space=hs, mapping={p: a_q})
    assert res == a_q
    with pytest.raises(TypeError) as exc_info:
        convert_to_qutip(p * a, mapping={p: a_q})
    assert "must be mapped to a number" in str(exc_info.value)


def test_scalar_exceptions():
    """Test scalars that cannot be converted to a number"""
    hs = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    a = Destroy(hs=hs)
    x = symbols('x')
    i = IdxSym('i')
    psi, phi = (KetSymbol(label, hs=hs) for label in ('Psi', 'Phi'))
    p = psi.dag() * phi
    mapping = {psi: qutip.basis(3, 0), phi: qutip.basis(3, 1)}
    derivative = ScalarDerivative(ScalarValue(x), derivs={x: 1})
    overlap = BasisKet(FockIndex(i), hs=0).dag() * KetSymbol('Psi', hs=0)
    infinite_sum = Sum(i, LocalSpace('0'))(overlap)
    for scalar, exc, msg in [
        (ScalarValue(x), TypeError, "Scalar 'x' is not numerical"),
        (p + x, TypeError, "Scalar 'x' is not numerical"),
        (p * KetSymbol('Chi', hs=hs).dag() * phi, ValueError, "Cannot conv"),
        (derivative, ValueError, "Cannot convert"),
        (infinite_sum, InfiniteSumError, "non-finite"),
    ]:
        for expr in (scalar, a * scalar, psi * scalar, scalar * SPre(a)):
            with pytest.raises(exc) as exc_info:
                convert_to_qutip(expr, full_space=hs, mapping=mapping)
            assert msg in str(exc_info.value)

    # the states have to be in their own space
    one = qutip.qeye(2)
    mapping = {k: qutip.tensor(v, one) for (k, v) in mapping.items()}
    with pytest.raises(ValueError) as exc_info:
        convert_to_qutip(p, full_space=hs * hs2, mapping=mapping)
    assert "must be in space" in str(exc_info.value)
    mapping = {psi: qutip.qeye(3), phi: qutip.qeye(3)}
    with pytest.raises(ValueError) as exc_info:
        convert_to_qutip(p, full_space=hs, mapping=mapping)
    assert "Cannot evaluate" in str(exc_info.value)


def test_derivatives():
    """Test that symbolic derivatives are converted only via the `mapping`"""
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=2)
    x = symbols('x', real=True)
    A = OperatorSymbol('A', x, hs=hs1)
    N = OperatorSymbol('N', x, hs=hs1 * hs2)
    psi = KetSymbol('Psi', x, hs=hs1)
    S = SuperOperatorSymbol('S', x, hs=hs1)
    b = Destroy(hs=hs2)
    dA, dN, dpsi, dS = (expr.diff(x) for expr in (A, N, psi, S))
    dA0 = dA.evaluate_at({x: 0})
    ds = ScalarDerivative(ScalarValue(x * symbols('z')), derivs={x: 1})

    A_q, dA_q, dA0_q = (qutip.rand_dm(3, seed=n) * 1j**n for n in (1, 2, 3))
    dN_q = 1j * qutip.rand_dm([3, 2], seed=4)
    psi_q, dpsi_q = (qutip.rand_ket(3, seed=n) for n in (5, 6))
    dS_q = qutip.spre(dA_q) * qutip.spost(A_q)
    b_q, one = qutip.destroy(2), qutip.qeye(2)
    operands = {A: A_q, psi: psi_q}
    mapping = {
        **operands,
        dA: dA_q,
        dA0: lambda expr: dA0_q,
        dN: dN_q,
        dpsi: dpsi_q,
        dS: dS_q,
        ds: 2j,
    }
    for expr, expected in [
        (dA, dA_q),
        (dA0, dA0_q),
        (dN, dN_q),
        (dpsi, dpsi_q),
        (dS, dS_q),
        (ds * A, 2j * A_q),
        (2 * dA + A, 2 * dA_q + A_q),
        (dA * b, qutip.tensor(dA_q, b_q)),
        (dN * b, dN_q * qutip.tensor(qutip.qeye(3), b_q)),
        ((A * psi).diff(x), dA_q * psi_q + A_q * dpsi_q),
        (dpsi * psi.dag(), dpsi_q * psi_q.dag()),
        (SPre(A).diff(x), qutip.spre(dA_q)),
        (dS * A, dS_q(A_q)),
    ]:
        _assert_close(convert_to_qutip(expr, mapping=mapping), expected)
        _assert_close(
            convert_to_qutip(expr.dag(), mapping=mapping), expected.dag()
        )
    _assert_close(
        convert_to_qutip(dA.dag(), full_space=hs1 * hs2, mapping=mapping),
        qutip.tensor(dA_q.dag(), one),
    )
    ket = BasisKet(1, hs=hs1)
    _assert_close(
        convert_to_qutip(
            (ket.dag() * psi).diff(x), full_space=hs2, mapping=mapping
        ),
        dpsi_q.full()[1, 0] * one,
    )

    for deriv in (dA, dA.dag(), dA0, dN, dpsi, dS, dS.dag(), ds):
        for expr in (deriv, 2 * deriv, deriv + deriv.diff(x)):
            for incomplete in (None, operands):
                with pytest.raises(ValueError) as exc_info:
                    convert_to_qutip(
                        expr, full_space=hs1 * hs2, mapping=incomplete
                    )
                msg = str(exc_info.value)
                assert "Cannot convert the derivative" in msg
                assert str(deriv) in msg
                assert "`mapping`" in msg


def test_zero_ket():
    """Test the conversion of states that are zero"""
    hs1 = LocalSpace('1', dimension=2)
    hs2 = LocalSpace('2', dimension=3)
    hs = hs1 * hs2
    i = IdxSym('i')
    a = Destroy(hs=hs1)
    assert convert_to_qutip(ZeroKet, hs1) == qutip.zero_ket([2])
    empty_sum = Sum(i, 1, 0)(KetSymbol('Psi', i, hs=hs1))
    product = (a * a * BasisKet(1, hs=hs1)) * BasisKet(2, hs=hs2)
    for ket in (ZeroKet, empty_sum, product):
        converted = convert_to_qutip(ket, hs)
        assert converted.isket
        assert converted == qutip.zero_ket([2, 3])
        assert convert_to_qutip(Bra(ket), hs) == converted.dag()
    with pytest.raises(BasisNotSetError):
        # The Hilbert space must be given
        convert_to_qutip(ZeroKet)


def test_product_with_sum_of_identities():
    """Test the conversion of a product with an indexed sum of multiples of the
    identity, which is in the trivial space"""
    hs = LocalSpace('1', dimension=3)
    i = IdxSym('i')
    a = Destroy(hs=hs)
    id_sum = Sum(i, 1, 2)(i * IdentityOperator)
    for expr, expected in (((1 + a) * id_sum, 3 + 3 * a), (a * id_sum, 3 * a)):
        res = convert_to_qutip(expr, hs)
        assert (res - convert_to_qutip(expected, hs)).norm() < 1e-12
