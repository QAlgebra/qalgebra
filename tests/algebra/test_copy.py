"""Test copying and pickling of expressions."""

import copy
import os
import pickle
import subprocess
import sys

import numpy as np
import pytest
import sympy

from qalgebra import (
    Adjoint,
    BasisKet,
    Bra,
    CoherentStateKet,
    Commutator,
    Create,
    Destroy,
    Displace,
    FockIndex,
    FullSpace,
    IdentityOperator,
    IdentitySuperOperator,
    IdxSym,
    Jz,
    KetBra,
    KetSymbol,
    LocalSigma,
    LocalSpace,
    Matrix,
    NullSpaceProjector,
    One,
    OperatorPlusMinusCC,
    OperatorSymbol,
    OperatorTrace,
    SpinSpace,
    SPost,
    SPre,
    StrLabel,
    Sum,
    SuperOperatorSymbol,
    TrivialKet,
    TrivialSpace,
    Zero,
    ZeroKet,
    ZeroOperator,
    ZeroSuperOperator,
    sqrt,
    srepr,
)
from qalgebra.core.abstract_algebra import type_signature
from qalgebra.core.scalar_algebra import ScalarValue

SINGLETONS = [
    FullSpace,
    IdentityOperator,
    IdentitySuperOperator,
    One,
    TrivialKet,
    TrivialSpace,
    Zero,
    ZeroKet,
    ZeroOperator,
    ZeroSuperOperator,
]


def _expressions():
    """A list with all kinds of expressions"""
    x, t = sympy.symbols('x, t', real=True)
    i = IdxSym('i')
    hs1 = LocalSpace(1, dimension=3)
    hs2 = LocalSpace('tls', basis=('g', 'e'))
    spin = SpinSpace('s', spin='3/2')
    A = OperatorSymbol('A', hs=1)
    B = OperatorSymbol('B', hs=2)
    f = OperatorSymbol('f', x, t, hs=1)
    Psi = KetSymbol('Psi', hs=1)
    Phi = KetSymbol('Phi', hs=1)
    braket = Psi.dag() * Phi
    indexed_state = Sum(i, 0, 2)(
        sympy.IndexedBase('c')[i] * BasisKet(FockIndex(i), hs=hs1)
    )
    res = [hs1, hs2, spin, hs1 * hs2, A, A * B, A + B, f, Psi, braket]
    res += [ScalarValue(v) for v in (3, 2.5, 1 + 2j, x, sympy.pi / 2)]
    res += [v * A for v in (3, 2.5, 1 + 2j, x, sympy.sqrt(2), braket)]
    res += [np.float64(2.5) * A, A * np.complex128(1 + 2j)]
    res += [sqrt(braket), 2 * braket + 1, braket * (Phi.dag() * Psi)]
    res += [
        Commutator(A, Create(hs=1)),
        Adjoint(A),
        OperatorTrace(A, over_space=1),
    ]
    res += [OperatorPlusMinusCC(A), NullSpaceProjector(A)]
    res += [f.diff(x), f.diff(x, n=2).evaluate_at({x: 0.5})]
    res += [Displace(0.5j, hs=1), LocalSigma('e', 'g', hs=hs2), Jz(hs=spin)]
    res += [Destroy(hs=1) * Create(hs=1), 2 * Psi + Phi, Bra(2 * Psi)]
    res += [Psi * KetSymbol('Chi', hs=2), A * Phi, KetBra(Psi, Phi)]
    res += [CoherentStateKet(x, hs=1), BasisKet('g', hs=hs2)]
    res += [indexed_state, 2 * indexed_state.dag() * indexed_state]
    res += [Sum(i, (1, 2, 5))(OperatorSymbol(StrLabel(i), hs=1))]
    L = SuperOperatorSymbol('L', hs=1)
    res += [L, 3 * L, L + SPre(A), SPost(A) * L, L * A]
    return res


def _assert_same(res, expr):
    """Check that `res` cannot be distinguished from `expr`"""
    assert type(res) is type(expr)
    assert res == expr
    assert not res != expr
    assert hash(res) == hash(expr)
    assert type_signature(res) is type_signature(expr)
    assert srepr(res) == srepr(expr)


@pytest.mark.parametrize('expr', _expressions(), ids=srepr)
def test_copy_expression(expr):
    """Test that a copied or unpickled expression is the same"""
    # These values are stored in the expression
    hash(expr), type_signature(expr), expr.all_symbols
    _assert_same(copy.copy(expr), expr)
    _assert_same(copy.deepcopy(expr), expr)
    for protocol in range(2, pickle.HIGHEST_PROTOCOL + 1):
        # SymPy does not support the protocols 0 and 1
        _assert_same(pickle.loads(pickle.dumps(expr, protocol)), expr)


@pytest.mark.parametrize('obj', SINGLETONS, ids=srepr)
def test_copy_singleton(obj):
    """Test that a singleton is never duplicated"""
    assert copy.copy(obj) is obj
    assert copy.deepcopy(obj) is obj
    assert copy.deepcopy([obj])[0] is obj
    assert pickle.loads(pickle.dumps(obj)) is obj


def test_copy_matrix():
    """Test copying a matrix"""
    M = Matrix([[3 * OperatorSymbol('A', hs=0), 1], [Zero, 2.5]])
    hash(M)
    for res in (copy.copy(M), copy.deepcopy(M), pickle.loads(pickle.dumps(M))):
        assert isinstance(res, Matrix)
        assert res == M
        assert hash(res) == hash(M)
        assert res[1, 0] is Zero


def test_unpickle_in_other_process():
    """Test that hashes are not carried over to a process where strings have
    different hash values"""
    exprs = _expressions()
    exprs.append(Matrix([[3 * OperatorSymbol('A', hs=0), 1]]))
    for expr in exprs:
        hash(expr), type_signature(expr)
    script = '''
import pickle, sys
from sympy import *
from qalgebra import *
from qalgebra.core.scalar_algebra import *
from qalgebra.core.abstract_algebra import type_signature
data = sys.stdin.buffer.read()
other_hash, reprs, exprs = pickle.loads(data)
assert hash('QAlgebra') != other_hash
for expr, string in zip(exprs, reprs):
    expected = eval(string)
    assert expr == expected and hash(expr) == hash(expected), string
    assert type_signature(expr) == type_signature(expected), string
    assert srepr(expr) == string
print(len(exprs), "expressions")
'''
    data = (hash('QAlgebra'), [srepr(expr) for expr in exprs], exprs)
    proc = subprocess.run(
        [sys.executable, '-c', script],
        input=pickle.dumps(data),
        env={**os.environ, 'PYTHONHASHSEED': '12345'},
        capture_output=True,
    )
    assert proc.stdout.decode().strip() == '%d expressions' % len(
        exprs
    ), proc.stderr.decode()
