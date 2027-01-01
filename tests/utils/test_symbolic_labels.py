"""Test properties of SymbolicLabelBase and its subclasses"""

import pytest
from sympy import IndexedBase

from qalgebra import (
    BasisKet,
    FockIndex,
    IdxSym,
    LocalSigma,
    SpinIndex,
    SpinSpace,
    StrLabel,
    symbols,
)


def test_evaluate_symbolic_labels():
    """Test the behavior of the `substitute` method for evaluation of symbolic
    labels"""
    i, j = symbols('i j', cls=IdxSym)
    A = IndexedBase('A')

    lbl = FockIndex(i + j)
    assert lbl.substitute({i: 1, j: 2}) == 3
    assert lbl.substitute({i: 1}) == FockIndex(1 + j)
    assert lbl.substitute({j: 2}) == FockIndex(i + 2)
    assert lbl.substitute({i: 1}).substitute({j: 2}) == 3
    assert lbl.substitute({}) == lbl

    lbl = StrLabel(A[i, j])
    assert lbl.substitute({i: 1, j: 2}) == 'A_12'
    assert lbl.substitute({i: 1}) == StrLabel(A[1, j])
    assert lbl.substitute({j: 2}) == StrLabel(A[i, 2])
    assert lbl.substitute({i: 1}).substitute({j: 2}) == 'A_12'
    assert lbl.substitute({}) == lbl

    hs = SpinSpace('s', spin=3)
    lbl = SpinIndex(i + j, hs)
    assert lbl.substitute({i: 1, j: 2}) == '+3'
    assert lbl.substitute({i: 1}) == SpinIndex(1 + j, hs)
    assert lbl.substitute({j: 2}) == SpinIndex(i + 2, hs)
    assert lbl.substitute({i: 1}).substitute({j: 2}) == '+3'
    assert lbl.substitute({}) == lbl

    hs = SpinSpace('s', spin='3/2')
    lbl = SpinIndex((i + j) / 2, hs=hs)
    assert lbl.substitute({i: 1, j: 2}) == '+3/2'
    assert lbl.substitute({i: 1}) == SpinIndex((1 + j) / 2, hs)
    assert lbl.substitute({j: 2}) == SpinIndex((i + 2) / 2, hs)
    assert lbl.substitute({i: 1}).substitute({j: 2}) == '+3/2'
    assert lbl.substitute({}) == lbl


@pytest.mark.parametrize(
    'spin, basis',
    [
        ('1/2', None),
        ('1/2', ('down', 'up')),
        (1, None),
        (1, ('a', 'b', 'c')),
        ('3/2', ('a', 'b', 'c', 'd')),
    ],
)
def test_spin_index_basis_labels(spin, basis):
    """Test that a `SpinIndex` evaluates to the label of the basis state, also
    for a custom basis"""
    hs = SpinSpace('s', spin=spin, basis=basis)
    i = symbols('i', cls=IdxSym)
    lbl = SpinIndex(i / 2, hs)
    for index, label in enumerate(hs.basis_labels):
        vals = {i: 2 * (index - hs.spin)}
        assert lbl.substitute(vals) == label
        ket = BasisKet(lbl, hs=hs).substitute(vals)
        assert ket == BasisKet(label, hs=hs)
        assert ket.index == index
        sig = LocalSigma(lbl, hs.basis_labels[0], hs=hs).substitute(vals)
        assert sig == LocalSigma(label, hs.basis_labels[0], hs=hs)
    with pytest.raises(ValueError, match="half-integer"):
        SpinIndex(i / 3, hs).substitute({i: 1})


def test_spin_index_substitute_hs():
    """Test that substituting both the index and the Hilbert space gives the
    label of the basis state in the new Hilbert space"""
    hs = SpinSpace('s', spin='1/2')
    hs_custom = SpinSpace('s', spin='1/2', basis=('down', 'up'))
    i = symbols('i', cls=IdxSym)
    ket = BasisKet(SpinIndex(i / 2, hs), hs=hs)
    expected = BasisKet('up', hs=hs_custom)
    assert ket.substitute({hs: hs_custom, i: 1}) == expected
    assert ket.substitute({hs: hs_custom}).substitute({i: 1}) == expected
