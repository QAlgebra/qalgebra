from itertools import permutations

import pytest
import sympy

from qalgebra.core.hilbert_space_algebra import (
    FullSpace,
    LocalSpace,
    TrivialSpace,
)
from qalgebra.core.operator_algebra import (
    IdentityOperator,
    OperatorSymbol,
    OperatorTimes,
    tr,
)
from qalgebra.core.scalar_algebra import One, ScalarValue, Zero
from qalgebra.core.state_algebra import BasisKet, BraKet, KetBra
from qalgebra.core.super_operator_algebra import (
    SPost,
    SPre,
    SuperOperatorSymbol,
    SuperOperatorTimes,
)
from qalgebra.library.fock_operators import Displace, Phase
from qalgebra.utils.indices import IdxSym, StrLabel
from qalgebra.utils.ordering import (
    DisjunctCommutativeHSOrder,
    FullCommutativeHSOrder,
    expr_order_key,
    sort_commuting,
)


def test_scalar_expr_order_key():
    """Test that expr_order_key for ScalarValue instances compares just like
    the wrapped values, in particular for Zero and One"""

    half = ScalarValue(0.5)
    two = ScalarValue(2.0)
    alpha = ScalarValue(sympy.symbols('alpha'))
    neg_two = ScalarValue(-2.0)
    neg_alpha = ScalarValue(-sympy.symbols('alpha'))

    key_half = expr_order_key(half)
    key_two = expr_order_key(two)
    key_one = expr_order_key(One)
    key_zero = expr_order_key(Zero)
    key_alpha = expr_order_key(alpha)
    key_neg_two = expr_order_key(neg_two)
    key_neg_alpha = expr_order_key(neg_alpha)

    assert key_half < key_two
    assert key_half < key_one
    assert key_zero < key_half
    assert key_zero < key_one
    assert key_neg_two < key_zero

    # comparison with symbolic should go by string representation, with the
    # nice side-effect that negative symbols are smaller than positive numbers
    assert key_one < key_alpha
    assert key_neg_alpha < key_one
    assert key_zero < key_alpha
    assert key_neg_alpha < key_zero
    assert key_two < key_alpha
    assert key_neg_alpha < key_two
    assert str(-2.0) < "alpha"
    assert key_neg_two < key_alpha
    assert str(-2.0) < "-alpha"
    assert key_neg_two < key_neg_alpha


def disjunct_commutative_test_data():
    A1 = OperatorSymbol("A", hs=1)
    B1 = OperatorSymbol("B", hs=1)
    C1 = OperatorSymbol("C", hs=1)
    A2 = OperatorSymbol("A", hs=2)
    B2 = OperatorSymbol("B", hs=2)
    A3 = OperatorSymbol("A", hs=3)
    B4 = OperatorSymbol("B", hs=4)
    tr_A1 = tr(A1, over_space=1)
    tr_A2 = tr(A2, over_space=2)
    A1_m = OperatorSymbol("A", hs=LocalSpace(1, order_index=2))
    B1_m = OperatorSymbol("B", hs=LocalSpace(1, order_index=2))
    B2_m = OperatorSymbol("B", hs=LocalSpace(2, order_index=1))
    ket_0 = BasisKet(0, hs=1)
    ket_1 = BasisKet(1, hs=1)
    ketbra = KetBra(ket_0, ket_1)
    braket = BraKet(ket_1, ket_1)
    # fmt: off
    return [
      ([B2, B1, A1],        [B1, A1, B2]),
      ([B2_m, B1_m, A1_m],  [B2_m, B1_m, A1_m]),
      ([B1_m, A1_m, B2_m],  [B2_m, B1_m, A1_m]),
      ([B1, A2, C1, tr_A2], [tr_A2, B1, C1, A2]),
      ([A1, B1+B2],         [A1, B1+B2]),
      ([B1+B2, A1],         [B1+B2, A1]),
      ([A3+B4, A1+A2],      [A1+A2, A3+B4]),
      ([A1+A2, A3+B4],      [A1+A2, A3+B4]),
      ([B4+A3, A2+A1],      [A1+A2, A3+B4]),
      ([tr_A2, tr_A1],      [tr_A1, tr_A2]),
      ([A2, ketbra, A1],    [ketbra, A1, A2]),
      ([A2, braket, A1],    [braket, A1, A2]),
    ]
    # fmt: on


def full_commutative_test_data():
    A1 = OperatorSymbol("A", hs=1)
    B1 = OperatorSymbol("B", hs=1)
    C1 = OperatorSymbol("C", hs=1)
    A2 = OperatorSymbol("A", hs=2)
    B2 = OperatorSymbol("B", hs=2)
    A3 = OperatorSymbol("A", hs=3)
    B4 = OperatorSymbol("B", hs=3)
    B4 = OperatorSymbol("B", hs=4)
    tr_A1 = tr(A1, over_space=1)
    tr_A2 = tr(A2, over_space=2)
    A1_m = OperatorSymbol("A", hs=LocalSpace(1, order_index=2))
    B1_m = OperatorSymbol("B", hs=LocalSpace(1, order_index=2))
    B2_m = OperatorSymbol("B", hs=LocalSpace(2, order_index=1))
    ket_0 = BasisKet(0, hs=1)
    ket_1 = BasisKet(1, hs=1)
    ketbra = KetBra(ket_0, ket_1)
    braket = BraKet(ket_1, ket_1)
    a = sympy.symbols('a')
    Ph = lambda phi: Phase(phi, hs=1)
    Ph2 = lambda phi: Phase(phi, hs=2)
    D = lambda alpha: Displace(alpha, hs=1)
    # fmt: off
    return [
      ([B2, B1, A1],             [A1, B1, B2]),
      ([B2_m, B1_m, A1_m],       [B2_m, A1_m, B1_m]),
      ([B1_m, A1_m, B2_m],       [B2_m, A1_m, B1_m]),
      ([B1, A2, C1, tr_A2],      [tr_A2, B1, C1, A2]),
      ([A1, B1+B2],              [A1, B1+B2]),
      ([B1+B2, A1],              [A1, B1+B2]),
      ([A3+B4, A1+A2],           [A1+A2, A3+B4]),
      ([A1+A2, A3+B4],           [A1+A2, A3+B4]),
      ([B4+A3, A2+A1],           [A1+A2, A3+B4]),
      ([tr_A2, tr_A1],           [tr_A1, tr_A2]),
      ([A2, ketbra, A1],         [ketbra, A1, A2]),
      ([A2, braket, A1],         [braket, A1, A2]),
      ([A2, 0.5*A1, 2*A1, A1, a*A1, -3*A1],
                                 [0.5*A1, A1, 2*A1, -3*A1, a*A1, A2]),
      ([Ph(1), Ph(0.5), D(2), D(0.1)],
                                 [D(0.1), D(2), Ph(0.5), Ph(1)]),
      ([Ph(1), Ph2(1), Ph(0.5)], [Ph(0.5), Ph(1), Ph2(1)]),
      ([Ph(a), Ph(1)],           [Ph(1), Ph(a)]),
    ]
    # fmt: on


@pytest.mark.parametrize(
    'unsorted_args, sorted_args', disjunct_commutative_test_data()
)
def test_disjunct_commutative_hs_order(unsorted_args, sorted_args):
    res = sorted(unsorted_args, key=DisjunctCommutativeHSOrder)
    assert res == sorted_args
    res = sort_commuting(unsorted_args, key=DisjunctCommutativeHSOrder)
    assert res == sorted_args


@pytest.mark.parametrize(
    'unsorted_args, sorted_args', full_commutative_test_data()
)
def test_full_commutative_hs_order(unsorted_args, sorted_args):
    res = sorted(unsorted_args, key=FullCommutativeHSOrder)
    assert res == sorted_args
    res = sort_commuting(unsorted_args, key=FullCommutativeHSOrder)
    assert res == sorted_args


def partially_commuting_factors():
    """Factors of products, in their canonical order."""
    h1, h2, h3, h4 = [LocalSpace(label) for label in (1, 2, 3, 4)]
    hn = LocalSpace('n', order_index=-5)
    hs_i = LocalSpace(StrLabel(IdxSym('i')))

    def ops(*spaces):
        return [
            OperatorSymbol(name, hs=hs) for (name, hs) in zip('ABCDE', spaces)
        ]

    A1, B1, C2, D2, E3 = ops(h1, h1, h2, h2, h3)
    S1 = SuperOperatorSymbol('S', hs=h1)
    T2 = SuperOperatorSymbol('T', hs=h2)
    # fmt: off
    return [
      ops(h1, h1, h2, h3, h3),
      ops(h1 * h3, h1, h3),
      ops(h1 * h3, h2, h3, h3 * h4),
      ops(h2, h3, h1 * h3, h4),
      ops(hn, hn * h2, h1, h2, h3),
      ops(TrivialSpace, TrivialSpace, FullSpace, h1, FullSpace),
      ops(hn, TrivialSpace, FullSpace, hn),
      ops(hn, TrivialSpace, hs_i, h1, hs_i),
      [SPre(A1), SPre(C2), SPost(D2), SPost(E3)],
      [SPre(A1), S1, T2, SPost(B1)],
      [S1, SPre(A1), SPre(C2), SPost(B1), SPost(E3)],
      [SPre(A1), S1, SPre(E3), SPost(B1), SPost(D2)],
    ]
    # fmt: on


@pytest.mark.parametrize('factors', partially_commuting_factors())
def test_partially_commuting_factors(factors):
    """Test that the order of a product respects commutativity, and doesn't
    depend on the original order or grouping of the factors."""
    if isinstance(factors[0], OperatorSymbol):
        cls = OperatorTimes
    else:
        cls = SuperOperatorTimes

    def commute(a, b):
        return a.space.isdisjoint(b.space) or {type(a), type(b)} == {
            SPre,
            SPost,
        }

    def groupings(ops):
        if len(ops) == 1:
            yield ops[0]
        for i in range(1, len(ops)):
            for left in groupings(ops[:i]):
                for right in groupings(ops[i:]):
                    yield cls.create(left, right)

    n = len(factors)
    n_same = 0
    for perm in permutations(range(n)):
        # Is the permutation the same operator as the original product?
        same = all(
            perm.index(i) < perm.index(j) or commute(factors[i], factors[j])
            for j in range(n)
            for i in range(j)
        )
        ops = [factors[i] for i in perm]
        res = sort_commuting(ops, key=cls.order_key)
        assert (res == factors) == same
        if same:
            n_same += 1
            if cls is OperatorTimes:
                # the rules for `SPre` and `SPost` combine factors
                for prod in groupings(ops):
                    assert prod.operands == tuple(factors)
    assert n_same > 1


def test_product_keeps_noncommuting_factors():
    """Test that factors aren't moved across others, due to a third factor."""
    hs1 = LocalSpace(1)
    hs3 = LocalSpace(3)
    A = OperatorSymbol('A', hs=hs1 * hs3)
    B = OperatorSymbol('B', hs=hs3)
    C = OperatorSymbol('C', hs=hs1)
    assert ((A * B) * C).operands == (A, C, B)
    assert (A * (B * C)).operands == (A, C, B)

    F = OperatorSymbol('F', hs=FullSpace)
    G = OperatorSymbol('G', hs=FullSpace)
    T = OperatorSymbol('T', hs=TrivialSpace)
    N = OperatorSymbol('N', hs=LocalSpace('n', order_index=-5))
    assert (F * ((N * G) * T)).operands == (T, F, N, G)

    S = SuperOperatorSymbol('S', hs=hs1)
    pre, post = SPre(C), SPost(OperatorSymbol('B', hs=hs1))
    assert ((S * post) * pre).operands == (S, pre, post)
    assert ((post * S) * pre).operands == (post, S, pre)
    assert ((S * pre) * post).operands == (S, pre, post)


def test_superoperator_symbol_order():
    """Test that an `SPost` goes after any super-operator it commutes with."""
    pre = SPre(OperatorSymbol('A', hs=3))
    post = SPost(OperatorSymbol('B', hs=1))
    S = SuperOperatorSymbol('S', hs=2)
    for a, b, c in permutations([pre, post, S]):
        assert ((a * b) * c).operands == (S, pre, post)
        assert (a * (b * c)).operands == (S, pre, post)


def test_sort_commuting_custom_key():
    """Test `sort_commuting` with user-defined keys."""
    assert sort_commuting((3, 1, 2), key=lambda val: -val) == [3, 2, 1]
    assert sort_commuting([], key=DisjunctCommutativeHSOrder) == []

    class ReverseOrder(DisjunctCommutativeHSOrder):
        def __lt__(self, other):
            return self._space_order > other._space_order

    A1 = OperatorSymbol('A', hs=1)
    B2 = OperatorSymbol('B', hs=2)
    C12 = OperatorSymbol('C', hs=LocalSpace(1) * LocalSpace(2))
    ops = (A1, B2, C12, A1, B2)
    assert sort_commuting(ops, key=ReverseOrder) == [B2, A1, C12, B2, A1]
    key = lambda op: ReverseOrder(op)
    assert sort_commuting(ops, key=key) == [B2, A1, C12, B2, A1]


def test_reorder_after_cancellation():
    """Test that the order is canonical after some of the factors cancel."""
    hs2 = LocalSpace(2)
    A = OperatorSymbol('A', hs=1)
    B = OperatorSymbol('B', hs=LocalSpace(0) * hs2)
    U, V = Phase(1, hs=hs2), Phase(-1, hs=hs2)
    assert U * V == IdentityOperator
    assert (A * B).operands == (B, A)
    for prod in [A * U * V * B, (A * U) * (V * B), U * (A * (V * B))]:
        assert prod == B * A
    assert OperatorTimes.create(A, U, V, B) == B * A

    for S in (SPre, SPost):
        factors = (S(A), SuperOperatorSymbol('S', hs=0), S(U), S(V))
        assert SuperOperatorTimes.create(*factors) == S(A) * factors[1]

    # Re-ordering may result in new neighbors that can be combined
    U3, V3 = Phase(1, hs=3), Phase(-1, hs=3)
    C, D = OperatorSymbol('C', hs=3), OperatorSymbol('D', hs=3)
    S = SuperOperatorSymbol('S', hs=LocalSpace(1) * hs2)
    factors = (SPre(C), SPre(U * U3), SPre(V * V3), S, SPre(D))
    assert SuperOperatorTimes.create(*factors) == S * SPre(C * D)
