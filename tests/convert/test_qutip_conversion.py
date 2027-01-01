import numpy as np
import pytest
import qutip
from numpy import sqrt
from scipy.linalg import expm
from sympy import symbols

from qalgebra.convert.to_qutip import (
    _time_dependent_to_qutip,
    convert_to_qutip,
)
from qalgebra.core.exceptions import AlgebraError
from qalgebra.core.hilbert_space_algebra import LocalSpace
from qalgebra.core.operator_algebra import (
    LocalProjector,
    LocalSigma,
    OperatorSymbol,
    ScalarTimesOperator,
    ZeroOperator,
)
from qalgebra.core.super_operator_algebra import (
    IdentitySuperOperator,
    SPost,
    SPre,
)
from qalgebra.library.fock_operators import (
    Create,
    Destroy,
    Displace,
    Phase,
    Squeeze,
)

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
