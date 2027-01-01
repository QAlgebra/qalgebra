"""Test the spin algebra"""

import pytest
from sympy import Integer, Rational, sqrt, symbols

from qalgebra import (
    BasisKet,
    FockIndex,
    FockLabel,
    IdxSym,
    IndexOverRange,
    Jminus,
    Jplus,
    Jz,
    KetIndexedSum,
    KetPlus,
    LocalSigma,
    LocalSpace,
    OperatorIndexedSum,
    OperatorPlus,
    SpinBasisKet,
    SpinIndex,
    SpinSpace,
    srepr,
)
from qalgebra.library.spin_algebra import Jmjmcoeff, Jpjmcoeff, Jzjmcoeff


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


@pytest.mark.parametrize(
    'spin, basis',
    [
        ('1/2', None),
        ('1/2', ('down', 'up')),
        (1, None),
        (1, ('a', 'b', 'c')),
        ('3/2', None),
        ('3/2', ('a', 'b', 'c', 'd')),
    ],
)
def test_spin_basis_ket_all_states(spin, basis):
    """Test that `SpinBasisKet` gives the state with the given quantum number,
    also for a custom basis"""
    hs = SpinSpace('s', spin=spin, basis=basis)
    for index, label in enumerate(hs.basis_labels):
        m = index - hs.spin
        args = (m,) if hs.spin.is_integer else (2 * m, 2)
        ket = SpinBasisKet(*args, hs=hs)
        assert ket == BasisKet(label, hs=hs)
        assert Jz(hs=hs) * ket == m * ket
    # numbers in the range of the spin that are not a valid quantum number
    args = (Rational(1, 2),) if hs.spin.is_integer else (0, 2)
    with pytest.raises(ValueError, match="not the quantum number"):
        SpinBasisKet(*args, hs=hs)


def test_tls_invalid_basis():
    """Test that trying to instantiate a TLS with canonical basis labes in the
    wrong order raises a ValueError"""
    with pytest.raises(ValueError) as exc_info:
        SpinSpace('tls', spin='1/2', basis=('up', 'down'))
    assert "Invalid basis" in str(exc_info.value)
    with pytest.raises(ValueError) as exc_info:
        SpinSpace('tls', spin='1/2', basis=('+', '-'))
    assert "Invalid basis" in str(exc_info.value)
    for basis in (['up', 'down'], ['+', '-'], iter(['up', 'down'])):
        with pytest.raises(ValueError, match="you've switched"):
            SpinSpace('tls', spin='1/2', basis=basis)
    hs = SpinSpace('tls', spin='1/2', basis=['down', 'up'])
    assert hs == SpinSpace('tls', spin='1/2', basis=('down', 'up'))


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


@pytest.mark.parametrize('spin', ['1/2', 1, '3/2', 2, '5/2'])
def test_spin_coefficients(spin):
    """Test the coefficients of Jz, Jplus, Jminus for every basis state, given
    by label, by index, or by quantum number"""
    hs = SpinSpace('s', spin=spin)
    s = hs.spin
    for index, label in enumerate(hs.basis_labels):
        m = index - s
        args = [(label, False), (label, True), (index, True), (m, False)]
        if m.is_integer:
            args.append((int(m), False))
        for arg, shift in args:
            assert Jzjmcoeff(hs, arg, shift=shift) == m
            assert Jpjmcoeff(hs, arg, shift=shift) == sqrt(
                s * (s + 1) - m * (m + 1)
            )
            assert Jmjmcoeff(hs, arg, shift=shift) == sqrt(
                s * (s + 1) - m * (m - 1)
            )


def test_spin_coefficients_custom_basis():
    """Test that the coefficients can be obtained for custom labels"""
    hs = SpinSpace('s', spin='1/2', basis=('down', 'up'))
    assert Jzjmcoeff(hs, 'down') == -Rational(1, 2)
    assert Jzjmcoeff(hs, 'up') == Rational(1, 2)
    assert Jpjmcoeff(hs, 'down') == Jmjmcoeff(hs, 'up') == 1
    assert Jpjmcoeff(hs, 'up') == Jmjmcoeff(hs, 'down') == 0


@pytest.mark.parametrize('coeff', [Jzjmcoeff, Jpjmcoeff, Jmjmcoeff])
def test_spin_coefficients_invalid(coeff):
    """Test the exceptions for an invalid basis state"""
    hs = SpinSpace('s', spin=1)
    with pytest.raises(ValueError):
        coeff(hs, 'up')
    for m in (None, ['0'], object()):
        with pytest.raises(TypeError, match="Invalid type for m"):
            coeff(hs, m)


def test_next_basis_label_invalid_type():
    """Test that only an index or label of a basis state can be incremented"""
    hs = SpinSpace('s', spin=1)
    i = symbols('i', cls=IdxSym)
    for label in (None, 1.5, i, FockIndex(i)):
        with pytest.raises(TypeError, match="Invalid type"):
            hs.next_basis_label_or_index(label)


@pytest.mark.parametrize(
    'spin, step', [(1, 1), ('3/2', Rational(1, 2)), (2, 1)]
)
def test_spin_operators_symbolic_label(spin, step):
    """Test applying spin operators to a state or transition operator with a
    symbolic label, by comparing with the result for explicit labels"""
    hs = SpinSpace('s', spin=spin)
    i = symbols('i', cls=IdxSym)
    m = step * i
    lbl = SpinIndex(m, hs)
    ket = BasisKet(lbl, hs=hs)
    sig = LocalSigma(lbl, lbl, hs=hs)
    assert ket.next(2) == BasisKet(SpinIndex(m + 2, hs), hs=hs)
    assert ket.next().prev() == ket
    assert Jz(hs=hs) * ket == m * ket
    assert Jz(hs=hs) * sig == m * sig
    assert sig * Jz(hs=hs) == m * sig
    for index in range(1, hs.dimension - 1):  # exclude the boundaries
        vals = {i: (index - hs.spin) / step}
        for J in (Jz(hs=hs), Jplus(hs=hs), Jminus(hs=hs)):
            for expr in (ket, sig):
                expected = J * expr.substitute(vals)
                assert (J * expr).substitute(vals) == expected
            assert (sig * J).substitute(vals) == sig.substitute(vals) * J


@pytest.mark.parametrize(
    'spin, basis',
    [
        ('1/2', None),
        ('1/2', ('down', 'up')),
        (1, None),
        ('3/2', None),
        (2, ('a', 'b', 'c', 'd', 'e')),
    ],
)
def test_spin_operators_indexed_sum(spin, basis):
    """Test applying spin operators to an indexed sum over all states, by
    comparing with the sum of the results for explicit labels"""
    hs = SpinSpace('s', spin=spin, basis=basis)
    n = int(2 * hs.spin)
    i = symbols('i', cls=IdxSym)
    lbl = SpinIndex(i / 2, hs)
    ranges = IndexOverRange(i, -n, n, step=2)
    kets = KetIndexedSum(BasisKet(lbl, hs=hs), ranges=ranges)
    sig = LocalSigma(lbl, lbl, hs=hs)
    basis_kets = list(hs.basis_states)
    basis_sigs = [LocalSigma(m, m, hs=hs) for m in hs.basis_labels]
    for J in (Jz(hs=hs), Jplus(hs=hs), Jminus(hs=hs)):
        expected = KetPlus.create(*[J * ket for ket in basis_kets])
        assert (J * kets).doit() == expected
        expected = OperatorPlus.create(*[J * s for s in basis_sigs])
        assert OperatorIndexedSum(J * sig, ranges=ranges).doit() == expected
        expected = OperatorPlus.create(*[s * J for s in basis_sigs])
        assert OperatorIndexedSum(sig * J, ranges=ranges).doit() == expected


def test_next_fock_label():
    """Test incrementing a symbolic label that refers to a Hilbert space"""
    hs = LocalSpace('tls', basis=('g', 'e'))
    i = symbols('i', cls=IdxSym)
    ket = BasisKet(FockLabel(i, hs=hs), hs=hs)
    assert ket.next() == BasisKet(FockLabel(i + 1, hs=hs), hs=hs)
    assert ket.next().substitute({i: 0}) == BasisKet('e', hs=hs)
