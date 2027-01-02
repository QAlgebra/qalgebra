"""Test properties of SymbolicLabelBase and its subclasses"""

import pytest
from sympy import Function, I, IndexedBase, Rational, cos, nan, oo, sin

from qalgebra import (
    BasisKet,
    FockIndex,
    FockLabel,
    IdxSym,
    IntIndex,
    KetSymbol,
    LocalSigma,
    LocalSpace,
    SpinIndex,
    SpinSpace,
    StrLabel,
    Sum,
    ZeroKet,
    ZeroOperator,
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


def test_substitute_scalar_expression_in_label():
    """Test a substitution with a scalar that SymPy does not support"""
    i, j = symbols('i j', cls=IdxSym)
    x = symbols('x')
    A = IndexedBase('A')
    hs = LocalSpace('1', basis=('g', 'e'))
    spin = SpinSpace('s', spin=3)
    p = KetSymbol('a', hs=0).dag() * KetSymbol('b', hs=0)

    for val in (p, 2 * p, 1 + p, p**2):
        # labels that do not contain `x`
        for lbl, rendered in (
            (IntIndex(i), 1),
            (FockIndex(i), 1),
            (StrLabel(A[i]), 'A_1'),
            (FockLabel(i, hs=hs), 'e'),
            (SpinIndex(i, hs=spin), '+1'),
        ):
            assert lbl.substitute({x: val}) == lbl
            assert lbl.substitute({x: val, i: 1}) == rendered
            assert lbl.substitute({x: val, i: j}) == lbl.substitute({i: j})
        ket = BasisKet(FockIndex(i), hs=hs)
        assert (x * ket).substitute({x: val}) == val * ket
        assert Sum(i, 0, 1)(x**i * ket).substitute({x: val}) == (
            Sum(i, 0, 1)(val**i * ket)
        )

        # labels that do contain `x`
        for lbl in (
            IntIndex(i + x),
            FockIndex(i + x),
            StrLabel(A[i, x]),
            FockLabel(i * x, hs=hs),
            SpinIndex(i + x, hs=spin),
        ):
            for var_map in ({x: val}, {x: val, i: 1}, {i: val}):
                with pytest.raises(ValueError, match='Cannot substitute'):
                    lbl.substitute(var_map)
        with pytest.raises(ValueError, match='Cannot substitute'):
            BasisKet(FockIndex(i + x), hs=hs).substitute({x: val})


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


def test_index_not_an_integer():
    """Test that an integer label raises an exception if the expression
    evaluates to a number that is not an integer"""
    hs = LocalSpace('ten', dimension=10)
    i = symbols('i', cls=IdxSym)
    for make_label, result_type in [
        (IntIndex, int),
        (FockIndex, int),
        (lambda expr: FockLabel(expr, hs=hs), str),
    ]:
        for expr, val, expected in [
            (i / 2, 6, 3),
            (i, 3.0, 3),
            (0.1 * i, 30, 3),
            (i, 3 - 1e-15, 3),
            (i, sin(1) ** 2 + cos(1) ** 2, 1),
        ]:
            res = make_label(expr).substitute({i: val})
            assert isinstance(res, result_type)
            assert res == result_type(expected)
        for expr, val in [
            (i / 2, 1),
            (i / 2, -1),
            (i, Rational(5, 3)),
            (i, 0.5),
            (i, cos(1)),
        ]:
            with pytest.raises(
                ValueError, match="must evaluate to an integer"
            ):
                make_label(expr).substitute({i: val})
    ket = BasisKet(FockIndex(i / 2), hs=hs)
    sig = LocalSigma(FockIndex(i / 2), 0, hs=hs)
    assert ket.substitute({i: 4}) == BasisKet(2, hs=hs)
    assert ket.substitute({i: -2}) == ZeroKet
    for val in (-1, 1, 21):
        for expr in (ket, sig):
            with pytest.raises(ValueError):
                expr.substitute({i: val})


@pytest.mark.parametrize(
    'val',
    [
        symbols('x'),
        symbols('x') + 1,
        symbols('n', integer=True),
        symbols('n', integer=True, positive=True),
        symbols('n', integer=True) + Rational(1, 2),
        IndexedBase('a')[1],
        Function('f')(1),
        Function('f', integer=True)(1),
        I,
        1 + I,
        oo,
        nan,
    ],
)
def test_index_without_integer_value(val):
    """Test that an integer or spin label raises a ValueError if the expression
    does not evaluate to a real number"""
    hs = LocalSpace('ten', dimension=10)
    i = symbols('i', cls=IdxSym)
    j = symbols('j', cls=IdxSym, integer=None)
    for idx in (i, j):
        for lbl in (
            IntIndex(idx),
            FockIndex(idx),
            FockLabel(idx, hs=hs),
            SpinIndex(idx, SpinSpace('s', spin=1)),
            SpinIndex(idx / 2, SpinSpace('s', spin='1/2')),
        ):
            with pytest.raises(ValueError, match="must evaluate to an int"):
                lbl.substitute({idx: val})
        for expr in (
            BasisKet(FockIndex(idx), hs=hs),
            LocalSigma(FockIndex(idx), 0, hs=hs),
        ):
            with pytest.raises(ValueError, match="must evaluate to an int"):
                expr.substitute({idx: val})
        # String labels may contain any symbol
        assert isinstance(StrLabel(idx).substitute({idx: val}), str)


def test_fock_label_index_out_of_range():
    """Test that a `FockLabel` raises an exception for an index without a
    state, including negative indices"""
    hs = LocalSpace('tls', basis=('g', 'e'))
    i = symbols('i', cls=IdxSym)
    lbl = FockLabel(i, hs=hs)
    assert [lbl.substitute({i: val}) for val in (0, 1)] == ['g', 'e']
    for val in (-3, -2, -1, 2):
        with pytest.raises(IndexError, match="index %d out of range" % val):
            lbl.substitute({i: val})


def test_fock_label_substitute_hs():
    """Test that substituting both the index and the Hilbert space gives the
    label of the basis state in the new Hilbert space"""
    hs1 = LocalSpace('tls', basis=('g', 'e'))
    hs2 = LocalSpace('tls', basis=('a', 'b', 'c'))
    i = symbols('i', cls=IdxSym)
    lbl = FockLabel(i, hs=hs1)
    ket = BasisKet(lbl, hs=hs1)
    sig = LocalSigma(lbl, lbl, hs=hs1)
    for index, label in enumerate(hs2.basis_labels):
        vals = {hs1: hs2, i: index}
        assert lbl.substitute(vals) == label
        assert ket.substitute(vals) == BasisKet(label, hs=hs2)
        assert sig.substitute(vals) == LocalSigma(label, label, hs=hs2)
        assert ket.substitute({hs1: hs2}).substitute(
            {i: index}
        ) == ket.substitute(vals)


def test_symbolic_label_outside_hs():
    """Test that substituting a value outside of the Hilbert space gives zero,
    for all types of symbolic labels"""
    i = symbols('i', cls=IdxSym)
    hs = LocalSpace('f', basis=('g', 'e', 'r'))
    hs_inf = LocalSpace('inf')
    spin1 = SpinSpace('s', spin=1)
    spin1_custom = SpinSpace('s', spin=1, basis=('a', 'b', 'c'))
    for lbl, hs, inside, outside in [
        (FockIndex(i), hs, (0, 2), (-1, 3)),
        (FockLabel(i, hs), hs, (0, 2), (-1, 3)),
        (FockIndex(i), hs_inf, (0, 100), (-1,)),
        (SpinIndex(i, spin1), spin1, (-1, 1), (-2, 2)),
        (SpinIndex(i, spin1_custom), spin1_custom, (-1, 1), (-2, 2)),
    ]:
        ket = BasisKet(lbl, hs=hs)
        sig = LocalSigma(lbl, lbl.substitute({i: 0}), hs=hs)
        for val in inside:
            assert isinstance(ket.substitute({i: val}), BasisKet)
            assert isinstance(sig.substitute({i: val}), LocalSigma)
        for val in outside:
            assert ket.substitute({i: val}) == ZeroKet
            assert sig.substitute({i: val}) == ZeroOperator
            assert sig.dag().substitute({i: val}) == ZeroOperator
    # a half-integer is not a valid quantum number for an integer spin
    with pytest.raises(ValueError):
        BasisKet(SpinIndex(i / 2, spin1), hs=spin1).substitute({i: 1})


def test_symbolic_label_outside_substituted_hs():
    """Test that the substituted Hilbert space determines whether a label is
    outside of the Hilbert space"""
    i = symbols('i', cls=IdxSym)
    hs1 = SpinSpace('s', spin=1)
    hs2 = SpinSpace('s', spin=2)
    ket = BasisKet(SpinIndex(i, hs1), hs=hs1)
    assert ket.substitute({hs1: hs2, i: -2}) == BasisKet('-2', hs=hs2)
    assert ket.substitute({hs1: hs2, i: 2}) == BasisKet('+2', hs=hs2)
    assert ket.substitute({hs1: hs2, i: 3}) == ZeroKet
