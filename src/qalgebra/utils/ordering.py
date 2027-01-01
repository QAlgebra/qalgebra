"""Default canonical ordering for sums and products of quantum objects.

The ordering applies to sums and products of operators, states, and
super-operators. To the extent that commutativity rules allow this, it groups
objects of the same Hilbert space together, and orders these groups in the same
order that the Hilbert spaces occur in a {class}`.ProductSpace`
(lexicographically, by `order_index`, or by complexity). Objects within the
same Hilbert space (again, assuming they commute) are ordered by the `KeyTuple`
value that `expr_order_key` returns for each object. Note that `expr_order_key`
defers to the object's `_order_key` property, if available. This property
should be defined for all QAlgebra expressions, generally ordering objects
according to their type, then their label (if any), then their prefactor, and
then any other properties.

We assume that quantum operations have either full commutativity (sums, or
products of states), or commutativity of objects only in different Hilbert
spaces (e.g., products of operators). The former is handled by
`FullCommutativeHSOrder`, the latter by `DisjunctCommutativeHSOrder`. These
classes serve as the `order_key` for sums and products (e.g.,
{class}`.OperatorPlus` and similar classes).

A user may implement a custom ordering by subclassing (or replacing)
`FullCommutativeHSOrder` and/or `DisjunctCommutativeHSOrder`, and assigning
their replacements to all the desired algebraic classes.
"""

from collections import OrderedDict
from numbers import Real

from sympy.core.basic import Basic as SympyBasic

__all__ = []

__private__ = [  # anything not in __all__ must be in __private__
    'KeyTuple',
    'expr_order_key',
    'DisjunctCommutativeHSOrder',
    'FullCommutativeHSOrder',
]


class KeyTuple(tuple):
    """A tuple that facilitates the default ordering of operations.

    It differs from a normal tuple in that its elements can be arbitrary
    objects, including symbolic expressions. Real numbers are compared
    numerically, and any other objects by their string representation. Strings
    with a leading minus sign go between the negative and the non-negative
    numbers, and all other strings go after the numbers.
    """

    def __lt__(self, other):
        for a, b in zip(self, other):
            a, b = _order_value(a), _order_value(b)
            try:
                if a < b:
                    return True
                elif b < a:
                    return False
            except (TypeError, ValueError):
                if str(a) < str(b):
                    return True
                elif str(a) > str(b):
                    return False
        if len(self) < len(other):
            return True
        elif len(self) > len(other):
            return False
        return None

    def __repr__(self):
        return self.__class__.__name__ + tuple.__repr__(self)


def _order_value(val):
    """Convert an element of a {class}`.KeyTuple` for a comparison.

    The comparison of the returned tuples is a total order, as required for
    sorting. In contrast, an inequality with a SymPy expression may or may not
    evaluate to a boolean.
    """
    if isinstance(val, tuple):
        return (4, val)
    if isinstance(val, SympyBasic):
        is_real = val.is_number and val.is_extended_real
    else:
        is_real = isinstance(val, Real)
    if is_real:
        return (0, val) if val < 0 else (2, val)
    val = str(val)
    return (1, val) if val.startswith('-') else (3, val)


def expr_order_key(expr):
    """A default order key for arbitrary expressions."""
    if hasattr(expr, '_order_key'):
        return expr._order_key
    try:
        if isinstance(expr.kwargs, OrderedDict):
            key_vals = expr.kwargs.values()
        else:
            key_vals = [expr.kwargs[key] for key in sorted(expr.kwargs)]
        return KeyTuple(
            (expr.__class__.__name__,)
            + tuple(map(expr_order_key, expr.args))
            + tuple(map(expr_order_key, key_vals))
        )
    except AttributeError:
        return str(expr)


class DisjunctCommutativeHSOrder:
    """Auxiliary class with the pseudo-order relation for operator products.

    Only operators acting on disjoint Hilbert spaces are commuted to reflect
    the order the local factors have in the total Hilbert space. That is,
    `sorted(factors, key=DisjunctCommutativeHSOrder)` achieves this ordering.
    """

    def __init__(self, op, space_order=None, op_order=None):
        from qalgebra.core.hilbert_space_algebra import TrivialSpace

        self.op = op
        self.space = op.space
        if space_order is None:
            self._space_order = op.space._order_key
        else:
            self._space_order = space_order
        if op_order is None:
            self._op_order = expr_order_key(op)
        else:
            self._op_order = op_order
        self.trivial = False
        if op.space is TrivialSpace:
            self.trivial = True

    def __repr__(self):
        from qalgebra.printing import srepr

        return "%s(%s, space_order=%r, op_order=%r)" % (
            self.__class__.__name__,
            srepr(self.op),
            self._space_order,
            self._op_order,
        )

    def __lt__(self, other):
        if self.trivial and other.trivial:
            return self._op_order < other._op_order
        else:
            if self.space.isdisjoint(other.space):
                return self._space_order < other._space_order
        return None  # no ordering


class FullCommutativeHSOrder:
    """Auxiliary class with the pseudo-order relation for operator sums.

    Operators are first ordered by their Hilbert space, then by their order
    key; `sorted(factors, key=FullCommutativeHSOrder)` achieves this ordering.
    """

    def __init__(self, op, space_order=None, op_order=None):
        self.op = op
        self.space = op.space
        if space_order is None:
            self._space_order = self.space._order_key
        else:
            self._space_order = space_order
        if op_order is None:
            self._op_order = expr_order_key(op)
        else:
            self._op_order = op_order

    def __repr__(self):
        from qalgebra.printing import srepr

        return "%s(%s, space_order=%r, op_order=%r)" % (
            self.__class__.__name__,
            srepr(self.op),
            self._space_order,
            self._op_order,
        )

    def __lt__(self, other):
        if self.space == other.space:
            return self._op_order < other._op_order
        else:
            return self._space_order < other._space_order
