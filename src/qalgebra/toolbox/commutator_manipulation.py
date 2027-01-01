"""Tools for manipulating commutators."""

from collections.__init__ import OrderedDict
from functools import partial

from ..core.abstract_algebra import _apply_rules
from ..core.operator_algebra import Commutator, Operator, OperatorTimes
from ..pattern_matching import pattern, wc

__all__ = ['expand_commutators_leibniz']


def expand_commutators_leibniz(expr, expand_expr=True):
    """Recursively expand commutators in `expr` according to the Leibniz rule.

    $$
    [A B, C] = A [B, C] + [A, C] B
    $$

    $$
    [A, B C] = [A, B] C + B [A, C]
    $$

    If `expand_expr` is True, expand products of sums in `expr`, as well as in
    the result.
    """
    recurse = partial(expand_commutators_leibniz, expand_expr=expand_expr)
    A = wc('A', head=Operator)
    C = wc('C', head=Operator)
    AB = wc('AB', head=OperatorTimes)
    BC = wc('BC', head=OperatorTimes)

    def leibniz_right(A, BC):
        """[A, BC] -> [A, B] C + B [A, C]"""
        B = BC.operands[0]
        C = OperatorTimes.create(*BC.operands[1:])
        return Commutator.create(A, B) * C + B * Commutator.create(A, C)

    def leibniz_left(AB, C):
        """[AB, C] -> A [B, C] + [A, C] B"""
        A = AB.operands[0]
        B = OperatorTimes(*AB.operands[1:])
        return A * Commutator.create(B, C) + Commutator.create(A, C) * B

    rules = OrderedDict(
        [
            (
                'leibniz1',
                (
                    pattern(Commutator, A, BC),
                    lambda A, BC: recurse(leibniz_right(A, BC).expand()),
                ),
            ),
            (
                'leibniz2',
                (
                    pattern(Commutator, AB, C),
                    lambda AB, C: recurse(leibniz_left(AB, C).expand()),
                ),
            ),
        ]
    )

    if expand_expr:
        res = _apply_rules(expr.expand(), rules).expand()
    else:
        res = _apply_rules(expr, rules)
    return res
