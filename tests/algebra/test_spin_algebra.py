"""Test the spin algebra"""

import pytest
from sympy import Integer, Rational, symbols

from qalgebra import BasisKet, LocalSpace, SpinBasisKet, SpinSpace, srepr


def test_spin_basis_ket():
    """Test the properties of BasisKet for the example of a spin system"""
    hs = SpinSpace('s', spin=(3, 2))
    ket_lowest = SpinBasisKet(-3, 2, hs=hs)
    assert ket_lowest.index == 0
    assert ket_lowest.next() == SpinBasisKet(-1, 2, hs=hs)
    assert ket_lowest.next().prev() == ket_lowest
    assert ket_lowest.next(n=2).prev(n=2) == ket_lowest
    assert ket_lowest.prev().is_zero
    assert SpinBasisKet(3, 2, hs=hs).next().is_zero
    assert SpinBasisKet(3, 2, hs=hs).index == 3


def test_tls_invalid_basis():
    """Test that trying to instantiate a TLS with canonical basis labes in the
    wrong order raises a ValueError"""
    with pytest.raises(ValueError) as exc_info:
        SpinSpace('tls', spin='1/2', basis=('up', 'down'))
    assert "Invalid basis" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        SpinSpace('tls', spin='1/2', basis=('+', '-'))
    assert "Invalid basis" in str(exc_info.value)


def test_invalid_spin_basis_ket():
    """Test that trying to instantiate invalid :func:`SpinBasisKet` raises the
    appropriate exceptions"""
    hs1 = SpinSpace('s', spin='3/2')
    hs2 = SpinSpace('s', spin=1)
    with pytest.raises(TypeError) as exc_info:
        SpinBasisKet(1, 2, hs=LocalSpace(1))
    assert "must be a SpinSpace" in str(exc_info.value)
    with pytest.raises(TypeError) as exc_info:
        SpinBasisKet(1, hs=hs1)
    assert "exactly two positional arguments" in str(exc_info.value)
    with pytest.raises(TypeError) as exc_info:
        SpinBasisKet(1, 2, hs=hs2)
    assert "exactly one positional argument" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        SpinBasisKet(1, 3, hs=hs1)
    assert "must be 2" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        SpinBasisKet(-5, 2, hs=hs1)
    assert "must be in range" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        SpinBasisKet(5, 2, hs=hs1)
    assert "must be in range" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        SpinBasisKet(-5, hs=hs2)
    assert "must be in range" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        SpinBasisKet(5, hs=hs2)
    assert "must be in range" in str(exc_info.value)


@pytest.mark.parametrize(
    'kwargs, expected',
    [
        (
            dict(spin='1/2', basis=('dn', 'up')),
            "SpinSpace('q', spin=Rational(1, 2), basis=('dn', 'up'))",
        ),
        (dict(spin='1/2'), "SpinSpace('q', spin=Rational(1, 2))"),
        (
            dict(spin='1/2', basis=('-1/2', '+1/2')),
            "SpinSpace('q', spin=Rational(1, 2))",
        ),
        (
            dict(
                spin=1,
                basis=('-', '0', '+'),
                local_identifiers={'Jz': 'Z'},
                order_index=2,
            ),
            "SpinSpace('q', spin=Integer(1), basis=('-', '0', '+'), "
            "local_identifiers=(('Jz', 'Z'),), order_index=2)",
        ),
    ],
)
def test_spin_space_rebuild(kwargs, expected):
    """Test that a SpinSpace can be rebuilt from its srepr, and from its args
    and kwargs, without losing any of its properties"""
    hs = SpinSpace('q', **kwargs)
    assert srepr(hs) == expected
    namespace = dict(SpinSpace=SpinSpace, Integer=Integer, Rational=Rational)
    for rebuilt in [
        eval(srepr(hs), namespace),
        eval(srepr(hs, indented=True), namespace),
        SpinSpace(*hs.args, **hs.kwargs),
        SpinSpace(*hs.args, **hs.minimal_kwargs),
        hs.substitute({symbols('a'): 1}),
    ]:
        assert rebuilt == hs
        assert hash(rebuilt) == hash(hs)
        assert rebuilt.basis_labels == hs.basis_labels
        assert srepr(rebuilt) == expected


def test_substitute_keeps_spin_basis():
    """Test that a substitution inside of an expression preserves the custom
    basis of a SpinSpace"""
    a, b = symbols('a, b')
    hs = SpinSpace('q', spin='1/2', basis=('down', 'up'))
    ket = BasisKet('up', hs=hs)
    assert (a * ket).substitute({a: b}) == b * ket
