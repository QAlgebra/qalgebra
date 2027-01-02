import pytest
from sympy import Rational, symbols

from qalgebra.core import hilbert_space_algebra
from qalgebra.core.exceptions import BasisNotSetError
from qalgebra.core.hilbert_space_algebra import (
    FullSpace,
    LocalSpace,
    ProductSpace,
    TrivialSpace,
)
from qalgebra.core.state_algebra import (
    BasisKet,
    KetSymbol,
    TensorKet,
    TrivialKet,
)
from qalgebra.library.fock_operators import Destroy
from qalgebra.library.spin_algebra import SpinBasisKet, SpinSpace
from qalgebra.utils.indices import FockIndex, IdxSym, StrLabel


def test_instantiate_with_basis():
    """Test that a local space can be instantiated with an explicit basis"""
    hs1 = LocalSpace('1', basis=(0, 1))
    assert hs1.dimension == 2
    assert hs1.basis_labels == ('0', '1')
    hs1 = LocalSpace('1', basis=['g', 'e'])
    assert hs1.dimension == 2
    assert hs1.basis_labels == ('g', 'e')


def test_basis_change():
    """Test that we can change the basis of an Expression's Hilbert space
    through substitution"""
    a = Destroy(hs=1)
    assert a.space == LocalSpace('1')
    assert not a.space.has_basis
    subs = {LocalSpace('1'): LocalSpace('1', basis=(-1, 0, 1))}
    b = a.substitute(subs)
    assert str(a) == str(b)
    assert a != b
    assert b.space.dimension == 3
    assert b.space.basis_labels == ('-1', '0', '1')


def test_op_product_space():
    """Test that a product of operators has the correct Hilbert space"""
    a = Destroy(hs=1)
    b = Destroy(hs=2)
    p = a * b
    assert p.space == ProductSpace(LocalSpace(1), LocalSpace(2))
    assert not p.space.has_basis

    hs1 = LocalSpace(1, dimension=3)
    a = a.substitute({LocalSpace(1): hs1})
    p = a * b
    assert p.space == ProductSpace(hs1, LocalSpace(2))
    assert not p.space.has_basis

    hs2 = LocalSpace(2, dimension=2)
    b = b.substitute({LocalSpace(2): hs2})
    p = a * b
    ps = ProductSpace(hs1, hs2)
    assert p.space == ps
    assert p.space.dimension == 6
    assert p.space.basis_labels == ('0,0', '0,1', '1,0', '1,1', '2,0', '2,1')

    hs1_2 = LocalSpace(1, basis=('g', 'e'))
    hs2_2 = LocalSpace(2, basis=('g', 'e'))
    p = p.substitute({hs1: hs1_2, hs2: hs2_2})
    assert p.space.dimension == 4
    assert p.space.basis_labels == ('g,g', 'g,e', 'e,g', 'e,e')

    b = b.substitute({hs2: hs1})
    p = a * b
    assert p.space == hs1
    assert p.space.dimension == 3
    assert p.space.basis_labels == ('0', '1', '2')


def test_ket_product_space():
    """Test that the product of two kets has the correct Hilbert space"""
    a = KetSymbol('0', hs=1)
    b = KetSymbol('0', hs=2)
    p = a * b
    assert p.space == ProductSpace(LocalSpace(1), LocalSpace(2))
    assert not p.space.has_basis

    hs1 = LocalSpace(1, dimension=3)
    a = a.substitute({LocalSpace(1): hs1})
    p = a * b
    assert p.space == ProductSpace(hs1, LocalSpace(2))
    assert not p.space.has_basis

    hs2 = LocalSpace(2, dimension=2)
    b = b.substitute({LocalSpace(2): hs2})
    p = a * b
    ps = ProductSpace(hs1, hs2)
    assert p.space == ps
    assert p.space.dimension == 6
    assert p.space.basis_labels == ('0,0', '0,1', '1,0', '1,1', '2,0', '2,1')


def test_product_space():

    # create HilbertSpaces
    h1 = LocalSpace("h1")
    h2 = LocalSpace("h2")
    h3 = LocalSpace("h3")

    # productspace
    assert h1 * h2 == ProductSpace(h1, h2)
    assert h3 * h1 * h2 == ProductSpace(h1, h2, h3)

    # space "subtraction/division/cancellation"
    assert (h1 * h2) / h1 == h2
    assert (h1 * h2 * h3) / h1 == h2 * h3
    assert (h1 * h2 * h3) / (h1 * h3) == h2

    # space "intersection"
    assert (h1 * h2) & h1 == h1
    assert (h1 * h2 * h3) & h1 == h1
    assert h1 * h1 == h1


def test_dimension():
    h1 = LocalSpace("h1", dimension=10)
    h2 = LocalSpace("h2", dimension=20)
    h3 = LocalSpace("h3")
    h4 = LocalSpace("h4", dimension=100)

    assert (h1 * h2).dimension == h1.dimension * h2.dimension
    with pytest.raises(BasisNotSetError):
        h3.dimension
    assert h4.dimension == 100


def test_space_ordering():
    h1 = LocalSpace("h1")
    h2 = LocalSpace("h2")
    h3 = LocalSpace("h3")

    assert h1 <= h1
    assert h1 <= (h1 * h2)
    assert not (h1 <= h2)
    assert not (h1 < h1)
    assert TrivialSpace < h1 < FullSpace
    assert h1 >= h1
    assert h1 * h2 > h2
    assert not (h1 * h2 > h3)


def test_operations():
    h1 = LocalSpace("h1")
    h2 = LocalSpace("h2")
    h3 = LocalSpace("h3")

    h123 = h1 * h2 * h3
    h12 = h1 * h2
    h23 = h2 * h3
    h13 = h1 * h3
    assert h12 * h13 == h123
    assert h12 / h13 == h2
    assert h12 & h13 == h1
    assert (h12 / h13) * (h13 & h12) == h12
    assert h1 & h12 == h1


def test_remove_larger_space():
    """Test removing a space that contains more than the original space"""
    h1 = LocalSpace("h1")
    h2 = LocalSpace("h2")
    h3 = LocalSpace("h3")
    assert h1 / (h1 * h2) == TrivialSpace
    assert h1 / (h2 * h3) == h1
    assert (h1 * h2) / (h1 * h2 * h3) == TrivialSpace
    for hs in (TrivialSpace, h1, h1 * h2):
        assert hs / TrivialSpace == hs
        assert hs / FullSpace == TrivialSpace


def test_full_space_intersection():
    """Test the overlap of `FullSpace` with any space, in both orders"""
    h1 = LocalSpace("h1")
    h2 = LocalSpace("h2")
    for hs in (TrivialSpace, h1, h1 * h2, FullSpace):
        assert hs & FullSpace == hs
        assert FullSpace & hs == hs


def test_isdisjoint():
    """Test `isdisjoint` for all pairs of spaces, in both orders"""
    h1 = LocalSpace("h1")
    h2 = LocalSpace("h2")
    h3 = LocalSpace("h3")
    h_sym = LocalSpace(StrLabel(IdxSym('i')))
    spaces = (TrivialSpace, h1, h2, h1 * h2, h1 * h3, h_sym, FullSpace)
    for hs in spaces:
        assert hs.isdisjoint(TrivialSpace)
        assert TrivialSpace.isdisjoint(hs)
        if hs is not TrivialSpace:
            assert not hs.isdisjoint(hs)
            assert not hs.isdisjoint(FullSpace)
            assert not FullSpace.isdisjoint(hs)
    assert h1.isdisjoint(h2) and h2.isdisjoint(h1)
    assert h2.isdisjoint(h1 * h3) and (h1 * h3).isdisjoint(h2)
    assert not h1.isdisjoint(h1 * h2)
    assert not (h1 * h2).isdisjoint(h1)
    assert not (h1 * h2).isdisjoint(h1 * h3)


def test_hs_basis_states():
    """Test that we can obtain the basis states of a Hilbert space"""
    hs0 = LocalSpace('0')
    hs1 = LocalSpace('1', basis=['g', 'e'])
    hs2 = LocalSpace('2', dimension=2)
    hs3 = LocalSpace('3', dimension=2)
    hs4 = LocalSpace('4', dimension=2)
    spin = SpinSpace('s', spin=Rational(3 / 2))

    assert isinstance(hs0.basis_state(0), BasisKet)
    assert isinstance(hs0.basis_state(1), BasisKet)
    with pytest.raises(BasisNotSetError):
        _ = hs0.basis_state('0')
    with pytest.raises(BasisNotSetError):
        _ = hs0.dimension

    g_1, e_1 = hs1.basis_states
    assert hs1.dimension == 2
    assert hs1.basis_labels == ('g', 'e')
    assert g_1 == BasisKet('g', hs=hs1)
    assert e_1 == BasisKet('e', hs=hs1)
    assert g_1 == hs1.basis_state('g')
    assert g_1 == hs1.basis_state(0)
    assert e_1 == hs1.basis_state(1)
    with pytest.raises(IndexError):
        hs1.basis_state(2)
    with pytest.raises(KeyError):
        hs1.basis_state('r')

    zero_2, one_2 = hs2.basis_states
    assert zero_2 == BasisKet(0, hs=hs2)
    assert one_2 == BasisKet(1, hs=hs2)

    hs_prod = hs1 * hs2
    g0, g1, e0, e1 = list(hs_prod.basis_states)
    assert g0 == g_1 * zero_2
    assert g1 == g_1 * one_2
    assert e0 == e_1 * zero_2
    assert e1 == e_1 * one_2
    assert g0 == hs_prod.basis_state(0)
    assert e1 == hs_prod.basis_state(3)
    assert e1 == hs_prod.basis_state('e,1')
    assert hs_prod.basis_labels == ('g,0', 'g,1', 'e,0', 'e,1')
    with pytest.raises(IndexError):
        hs_prod.basis_state(4)
    with pytest.raises(KeyError):
        hs_prod.basis_state('g0')

    hs_prod4 = hs1 * hs2 * hs3 * hs4
    basis = hs_prod4.basis_states
    assert next(basis) == (
        BasisKet('g', hs=hs1)
        * BasisKet(0, hs=hs2)
        * BasisKet(0, hs=hs3)
        * BasisKet(0, hs=hs4)
    )
    assert next(basis) == (
        BasisKet('g', hs=hs1)
        * BasisKet(0, hs=hs2)
        * BasisKet(0, hs=hs3)
        * BasisKet(1, hs=hs4)
    )
    assert next(basis) == (
        BasisKet('g', hs=hs1)
        * BasisKet(0, hs=hs2)
        * BasisKet(1, hs=hs3)
        * BasisKet(0, hs=hs4)
    )

    assert TrivialSpace.dimension == 1
    assert list(TrivialSpace.basis_states) == [
        TrivialKet,
    ]
    assert TrivialSpace.basis_state(0) == TrivialKet
    assert TrivialSpace.basis_state('0') == TrivialKet
    with pytest.raises(IndexError, match="No index 1 in basis"):
        TrivialSpace.basis_state(1)
    with pytest.raises(KeyError, match="No label 'g' in basis"):
        TrivialSpace.basis_state('g')
    for invalid in (None, 0.0, 1.5, (0, 1)):
        with pytest.raises(TypeError, match="must be an int or str"):
            TrivialSpace.basis_state(invalid)

    basis = spin.basis_states
    ket = next(basis)
    assert ket == BasisKet('-3/2', hs=spin)
    with pytest.raises(TypeError):
        ket == BasisKet(0, hs=spin)
    assert next(basis) == SpinBasisKet(-1, 2, hs=spin)
    assert next(basis) == SpinBasisKet(+1, 2, hs=spin)
    assert next(basis) == SpinBasisKet(+3, 2, hs=spin)

    with pytest.raises(BasisNotSetError):
        FullSpace.dimension
    with pytest.raises(BasisNotSetError):
        FullSpace.basis_states


def test_product_space_invalid_basis_state():
    """Test that requesting an invalid basis state of a product space raises
    the same exceptions as for a local space"""
    hs1 = LocalSpace('1', basis=['g', 'e'])
    hs2 = LocalSpace('2', dimension=2)
    for hs in (hs1, hs1 * hs2):
        for index in (-1, -hs.dimension, hs.dimension):
            with pytest.raises(IndexError, match="Index %d must be" % index):
                hs.basis_state(index)
        with pytest.raises(KeyError):
            hs.basis_state('x,0')
        for invalid in (None, 1.5, (0, 1)):
            with pytest.raises(TypeError, match="must be an"):
                hs.basis_state(invalid)
    i = symbols('i', cls=IdxSym)
    with pytest.raises(TypeError, match="not FockIndex"):
        (hs1 * hs2).basis_state(FockIndex(i))
    for hs in (hs1 * LocalSpace('3'), LocalSpace('3') * LocalSpace('4')):
        for index_or_label in (0, -1, 'g,0', 'x,0', 'g'):
            with pytest.raises(BasisNotSetError):
                hs.basis_state(index_or_label)


def test_product_space_label_with_comma():
    """Test finding the basis states of a product space by label if the labels
    of the local factors contain commas"""
    hs1 = LocalSpace('1', basis=('0,0', '0,1', 'x', 'x,y'))
    hs2 = LocalSpace('2', dimension=2)
    hs = hs1 * hs2
    for label, state in zip(hs.basis_labels, hs.basis_states):
        assert hs.basis_state(label) == state
    for label in ('0,0', '0', '', ',', '0,0,2', 'x,0,0'):
        with pytest.raises(KeyError, match="must be comma-separated"):
            hs.basis_state(label)

    hs3 = LocalSpace('3', basis=('z', 'y,z'))
    hs = hs1 * hs3
    assert hs.basis_labels.count('x,y,z') == 2
    with pytest.raises(KeyError, match="ambiguous"):
        hs.basis_state('x,y,z')
    assert hs.basis_state('x,z') == hs.basis_state(4)


def test_product_space_basis_state_order():
    """Test that the index of a basis state of a product space is the position
    in `basis_labels` and `basis_states`"""
    hs = (
        LocalSpace('1', basis=('g', 'e'))
        * LocalSpace('2', dimension=3)
        * SpinSpace('3', spin='3/2')
    )
    states = list(hs.basis_states)
    assert len(states) == len(hs.basis_labels) == hs.dimension == 24
    for index, label in enumerate(hs.basis_labels):
        assert hs.basis_state(index) == states[index]
        assert hs.basis_state(label) == states[index]


def test_product_space_large_dimension(monkeypatch):
    """Test that the states of a product space are available if the dimension
    is too large to enumerate all basis states"""

    def _enumerate(*args):
        # without this, the test would run out of memory instead of failing
        raise AssertionError("must not enumerate all basis states")

    monkeypatch.setattr(hilbert_space_algebra, 'cartesian_product', _enumerate)
    n = 30
    spaces = [LocalSpace(i, dimension=10) for i in range(10, 10 + n)]
    ket = TensorKet(*[BasisKet(3, hs=hs) for hs in spaces])
    hs = ket.space
    assert hs == ProductSpace(*spaces)
    assert hs.has_basis
    assert hs.dimension == 10**n
    assert hs.basis_state(int('3' * n)) == ket
    assert hs.basis_state(','.join('3' * n)) == ket
    assert ket.dag() * ket == 1
    last = hs.basis_state(10**n - 1)
    assert all(op.label == '9' for op in last.operands)
    with pytest.raises(IndexError):
        hs.basis_state(10**n)


def test_next_basis_index():
    """Test incrementing the index of a basis state, where neither the given
    nor the resulting index may be outside of the Hilbert space"""
    hs = LocalSpace('1')
    hs3 = LocalSpace('3', dimension=3)
    spin = SpinSpace('s', spin=1)
    assert hs.next_basis_label_or_index(5, 2) == 7
    assert hs3.next_basis_label_or_index(0, 2) == 2
    assert spin.next_basis_label_or_index(0, 2) == '+1'
    for space in (hs, hs3, spin):
        for index, n in [(-1, 1), (-1, 3), (-1, 0), (0, -1)]:
            with pytest.raises(IndexError, match="index -1 < 0"):
                space.next_basis_label_or_index(index, n)
    for space in (hs3, spin):
        for index, n in [(3, -1), (3, 0), (2, 1)]:
            with pytest.raises(IndexError, match="index 3 out of range"):
                space.next_basis_label_or_index(index, n)


def test_hilbertspace_free_symbols():
    """Test that Hilbert spaces with an indexed name return the index symbol in
    free_symbols"""
    i, j = symbols('i, j', cls=IdxSym)
    assert LocalSpace(1).free_symbols == set()
    hs_i = LocalSpace(StrLabel(i))
    hs_j = LocalSpace(StrLabel(j))
    assert hs_i.free_symbols == {i}
    assert hs_j.free_symbols == {j}
    assert (hs_i * hs_j).free_symbols == {i, j}
