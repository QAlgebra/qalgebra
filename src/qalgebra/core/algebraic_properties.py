"""Simplification rules that implement algebraic properties.

The functions in this module are used in the `simplifications` class attribute
of the {class}`.Expression` subclasses. Except for those that return a
simplification or are documented as auxiliary routines, they receive the class
`cls`, the positional arguments `ops`, and the keyword arguments `kwargs` of an
expression that is being created. They return either modified `ops` and
`kwargs`, or the simplified expression.
"""

import itertools
import logging
import math
from collections import OrderedDict
from functools import partial

import sympy
from sympy.concrete.delta import _has_simple_delta, _is_simple_delta
from sympy.core.assumptions import check_assumptions
from sympy.core.function import AppliedUndef

from ..pattern_matching import Pattern, ProtoExpr, match_pattern
from ..utils.indices import IdxSym, IndexOverList, SymbolicLabelBase
from ..utils.ordering import sort_commuting
from .abstract_algebra import LEVEL, LOG, LOG_NO_MATCH, Expression
from .exceptions import CannotSimplify

__all__ = []
__private__ = [
    'assoc',
    'assoc_indexed',
    'idem',
    'orderby',
    'filter_neutral',
    'collect_scalar_powers',
    'split_scalar_power',
    'distribute_minus_sign',
    'match_replace',
    'match_replace_binary',
    'reorder',
    'check_cdims',
    'convert_to_spaces',
    'empty_trivial',
    'implied_local_space',
    'delegate_to_method',
    'scalars_to_op',
    'zero_operand',
    'convert_to_scalars',
    'disjunct_hs_zero',
    'commutator_order',
    'accept_bras',
    'basis_ket_zero_outside_hs',
    'indexed_sum_over_const',
    'indexed_sum_over_kronecker',
    'derivative_via_diff',
    'collect_summands',
    'collect_scalar_summands',
]


_RESOLVE_KRONECKER_WITH_PIECEWISE = False
# Handling indexed sums over Kronecker deltas correctly in the most general
# cases requires substituting it with a Piecewise function (the delta is zero
# outside of the range covered by the summation index). This incurs
# considerable numerical overhead. In many cases, one gets correct results
# while ignoring the range of the summation, with less effort. In that case,
# you may speed up calculations by setting this flag to False, at your own
# risk.
#
# The flag does not affect a summation index that is replaced by a number: this
# always takes into account the range of the summation.
#
# It also does not affect a summation index in a label that would be replaced by
# an expression with a symbol that is not an `IdxSym`. The sum then remains
# unevaluated, see `_puts_symbol_in_label`.
#
# An example where one gets the wrong result by ignoring the summation range is
# this:
#
#   i, j = symbols('i, j', cls=IdxSym)
#   sum = Sum(i, (1, 2, 3))(Sum(j, (3, 4))(KroneckerDelta(i, j)))
#
#   The wrong result is 3, the correct result is 1


def assoc(cls, ops, kwargs):
    """Associatively expand out nested arguments of the flat class.

    For example:

    ```python
    >>> class Plus(Operation):
    ...     simplifications = [assoc, ]
    >>> Plus.create(1,Plus(2,3))
    Plus(1, 2, 3)

    ```
    """
    expanded = [(o,) if not isinstance(o, cls) else o.operands for o in ops]
    return sum(expanded, ()), kwargs


def assoc_indexed(cls, ops, kwargs):
    r"""Flatten nested indexed structures while pulling out prefactors.

    For example, for an {class}`.IndexedSum`:

    $$
    \sum_j \left( a \sum_i \dots \right) = a \sum_{j, i} \dots
    $$

    This does not apply if the values for the index of the inner structure
    depend on the index of the outer structure.
    """
    from qalgebra.core.abstract_quantum_algebra import (
        ScalarTimesQuantumExpression,
    )

    assert len(ops) == 1  # only 'term'
    assert len(kwargs) == 1  # only 'ranges'
    term = ops[0]
    ranges = kwargs['ranges']

    if isinstance(term, cls):
        coeff = 1
    elif isinstance(term, ScalarTimesQuantumExpression):
        coeff = term.coeff
        term = term.term
        if not isinstance(term, cls):
            return ops, kwargs
    else:
        return ops, kwargs

    outer_indices = {r.index_symbol for r in ranges}
    if any(not outer_indices.isdisjoint(r.free_symbols) for r in term.ranges):
        return ops, kwargs

    if coeff == 1:
        term = term.make_disjunct_indices(*ranges)
    else:
        term = term.make_disjunct_indices(*ranges, coeff)
    combined_ranges = tuple(ranges) + term.ranges

    if coeff == 1:
        return cls.create(term.term, ranges=combined_ranges)
    else:
        bound_symbols = set([r.index_symbol for r in combined_ranges])
        if len(coeff.free_symbols.intersection(bound_symbols)) == 0:
            return coeff * cls.create(term.term, ranges=combined_ranges)
        else:
            return cls.create(coeff * term.term, ranges=combined_ranges)


def idem(cls, ops, kwargs):
    """Remove duplicate arguments and order them via the `order_key` of `cls`.

    For example:

    ```python
    >>> class Set(Operation):
    ...     order_key = lambda val: val
    ...     simplifications = [idem, ]
    >>> Set.create(1,2,3,1,3)
    Set(1, 2, 3)

    ```
    """
    return sorted(set(ops), key=cls.order_key), kwargs


def orderby(cls, ops, kwargs):
    """Re-order arguments via the `order_key` of `cls`.

    Use this for commutative operations, or for operations where some of the
    operands commute, if the `order_key` defines which ones, see
    {mod}`qalgebra.utils.ordering`. For example:

    ```python
    >>> class Times(Operation):
    ...     order_key = lambda val: val
    ...     simplifications = [orderby, ]
    >>> Times.create(2,1)
    Times(1, 2)

    ```
    """
    return sort_commuting(ops, key=cls.order_key), kwargs


def filter_neutral(cls, ops, kwargs):
    """Remove occurrences of a neutral element from the operands.

    This only applies to a list of at least two operands. To use this, one must
    also specify a neutral element, which can be anything that allows for an
    equality check with each argument. For example:

    ```python
    >>> class X(Operation):
    ...     _neutral_element = 1
    ...     simplifications = [filter_neutral, ]
    >>> X.create(2,1,3,1)
    X(2, 3)

    ```
    """
    c_n = cls._neutral_element
    if len(ops) == 0:
        return c_n
    fops = [op for op in ops if c_n != op]  # op != c_n does NOT work
    if len(fops) > 1:
        return fops, kwargs
    elif len(fops) == 1:
        # the remaining operand is the single non-trivial one
        return fops[0]
    else:
        # the original list of operands consists only of neutral elements
        return ops[0]


def collect_summands(cls, ops, kwargs):
    """Collect summands that occur multiple times into a single summand.

    This also filters out zero-summands. For example:

    ```python
    >>> A, B, C = (OperatorSymbol(s, hs=0) for s in ('A', 'B', 'C'))
    >>> collect_summands(
    ...     OperatorPlus, (A, B, C, ZeroOperator, 2 * A, B, -C) , {})
    ((3 * A^(0), 2 * B^(0)), {})
    >>> collect_summands(OperatorPlus, (A, -A), {})
    ZeroOperator
    >>> collect_summands(OperatorPlus, (B, A, -B), {})
    A^(0)

    ```
    """
    from qalgebra.core.abstract_quantum_algebra import (
        ScalarTimesQuantumExpression,
    )

    coeff_map = OrderedDict()
    for op in ops:
        if isinstance(op, ScalarTimesQuantumExpression):
            coeff, term = op.coeff, op.term
        else:
            coeff, term = 1, op
        if term in coeff_map:
            coeff_map[term] += coeff
        else:
            coeff_map[term] = coeff
    fops = []
    for term, coeff in coeff_map.items():
        op = coeff * term
        if not op.is_zero:
            fops.append(op)
    if len(fops) == 0:
        return cls._zero
    elif len(fops) == 1:
        return fops[0]
    elif any(isinstance(op, cls._plus_cls) for op in fops):
        # The coefficients of a sum may add up to 1
        return cls._plus_cls.create(*fops, **kwargs)
    else:
        return tuple(fops), kwargs


def collect_scalar_summands(cls, ops, kwargs):
    """Collect {class}`.ScalarValue` and {class}`.ScalarExpression` summands.

    For example:

    ```python
    >>> srepr(collect_scalar_summands(Scalar, (1, 2, 3), {}))
    'ScalarValue(6)'
    >>> collect_scalar_summands(Scalar, (1, 1, -1), {})
    One
    >>> collect_scalar_summands(Scalar, (1, -1), {})
    Zero

    >>> Psi = KetSymbol("Psi", hs=0)
    >>> Phi = KetSymbol("Phi", hs=0)
    >>> braket = BraKet.create(Psi, Phi)

    >>> collect_scalar_summands(Scalar, (1, braket, -1), {})
    <Psi|Phi>^(0)
    >>> collect_scalar_summands(Scalar, (1, 2 * braket, 2, 2 * braket), {})
    ((3, 4 * <Psi|Phi>^(0)), {})
    >>> collect_scalar_summands(Scalar, (2 * braket, -braket, -braket), {})
    Zero

    ```
    """
    # This routine is required because there is no
    # "ScalarTimesQuantumExpression" for scalars: we have to extract
    # coefficients from ScalarTimes instead
    from qalgebra.core.scalar_algebra import (
        One,
        Scalar,
        ScalarIndexedSum,
        ScalarTimes,
        ScalarValue,
        Zero,
    )

    a_0 = 0  # the sum of the unwrapped numbers
    coeff_map = OrderedDict()
    for op in ops:
        if isinstance(op, Scalar._val_types):
            a_0 += op
            continue
        elif isinstance(op, ScalarValue) or op is One or op is Zero:
            # One and Zero are not instances of ScalarValue
            a_0 += op.val
            continue
        elif isinstance(op, ScalarTimes):
            if isinstance(op.operands[0], ScalarValue):
                coeff = op.operands[0]
                term = op.operands[1]
                for sub_op in op.operands[2:]:
                    term *= sub_op
            else:
                coeff, term = One, op
        else:
            coeff, term = One, op
        if term in coeff_map:
            coeff_map[term] += coeff
        elif (
            # a sum includes its minus sign in the term, not in `coeff`
            isinstance(term, ScalarIndexedSum)
            and coeff_map.get(-term, None) == coeff
        ):
            del coeff_map[-term]
        else:
            coeff_map[term] = coeff
    a_0 = ScalarValue.create(a_0)
    if a_0 == Zero:
        fops = []
    else:
        fops = [a_0]
    for term, coeff in coeff_map.items():
        op = coeff * term
        if not op.is_zero:
            fops.append(op)
    if len(fops) == 0:
        return cls._zero
    elif len(fops) == 1:
        return fops[0]
    elif any(isinstance(op, cls._plus_cls) for op in fops):
        # The coefficients of a sum may add up to 1
        return cls._plus_cls.create(*fops, **kwargs)
    else:
        return tuple(fops), kwargs


def collect_scalar_powers(cls, ops, kwargs):
    """Combine the powers of equal factors in a product of scalars.

    For example:

    ```python
    >>> Psi = KetSymbol("Psi", hs=0)
    >>> Phi = KetSymbol("Phi", hs=0)
    >>> p = BraKet.create(Psi, Phi)
    >>> q = p.conjugate()

    >>> collect_scalar_powers(ScalarTimes, (p, q, p), {}) == ((p**2, q), {})
    True
    >>> collect_scalar_powers(ScalarTimes, (p, q, 1 / p), {}) == ((q, ), {})
    True

    ```

    If the base of a power is itself a product or a power, its factors may also
    occur separately, e.g. in `p * q * sqrt(p * q) == (p * q)**(3/2)`. So that
    the result does not depend on the order in which the factors were
    multiplied, such a power always has an exponent between -1 and 1, and the
    integer part of the exponent applies to the separate factors. The exponent
    is negative only if this avoids a negative power of a separate factor for
    every factor in the base:

    ```python
    >>> root = sqrt(p * q)
    >>> (root**3).operands == (p * q * root).operands
    True
    >>> len((root**3).operands)
    3
    >>> (1 / root).exp
    -1/2

    ```
    """
    from qalgebra.core.scalar_algebra import (
        One,
        Scalar,
        ScalarIndexedSum,
        ScalarPower,
        ScalarTimes,
        ScalarValue,
        Zero,
        _has_integer_value,
    )

    numbers = []
    coeffs = OrderedDict()  # number in the base of a power => exponent
    powers = OrderedDict()  # base => exponent

    def factors(base):
        return base.operands if isinstance(base, ScalarTimes) else (base,)

    def multiply(factor, n=1):
        if _is_scalar_value(factor):
            coeffs[factor] = coeffs.get(factor, 0) + n
        else:
            base, exp = factor, One
            if isinstance(factor, ScalarPower):
                base, exp = factor.base, factor.exp
            powers[base] = powers.get(base, Zero) + n * exp

    def split(base, n):
        # Use `base**exp == base**n * base**(exp - n)` for an integer `n`
        powers[base] = powers[base] - n
        for factor in factors(base):
            multiply(factor, n)

    def nested_bases():
        # A factor in the base of one power may be the base of another one, so
        # the list must be updated after every `split`
        bases = [base for base in powers if _is_nested_base(base)]
        return sort_commuting(bases, key=cls.order_key) if bases else []

    def cancels(factor):
        """Whether `powers` contains a power that is the inverse of `factor`,
        or an even smaller power.
        """
        base, exp = factor, One
        if isinstance(factor, ScalarPower):
            base, exp = factor.base, factor.exp
        other = powers.get(base, Zero)
        if _is_real_number(exp) and _is_real_number(other):
            return other / exp <= -1
        return other + exp == 0

    for op in ops:
        if not isinstance(op, Scalar):
            op = ScalarValue.create(op)
        if op == 0:
            return Zero
        if _is_scalar_value(op):
            numbers.append(op)
        else:
            multiply(op)

    todo = nested_bases()
    while todo:
        base = todo.pop()
        n = _integer_part(powers[base])
        if n != 0:
            split(base, n)
            todo = nested_bases()

    todo = nested_bases()
    while todo:
        base = todo.pop()
        others = [f for f in factors(base) if not _is_scalar_value(f)]
        exp = powers[base]
        if _is_real_number(exp) and exp > 0 and all(map(cancels, others)):
            split(base, 1)
            todo = nested_bases()

    res = list(numbers)
    for val, n in coeffs.items():
        if n == 0:
            continue
        elif isinstance(n, int) and n < 0:
            res.append(1 / val ** (-n))  # preserves rational numbers
        else:
            res.append(val**n)
    for base, exp in powers.items():
        if exp == 0:
            continue
        elif exp == 1:
            res.append(base)
        elif _is_nested_base(base):
            res.append(ScalarPower(base, exp))
        elif (
            isinstance(base, ScalarIndexedSum)
            and _is_real_number(exp)
            and _has_integer_value(exp)
        ):
            res.append(base ** int(exp))
        else:
            res.append(ScalarPower.create(base, exp))
    return tuple(res), kwargs


def split_scalar_power(cls, ops, kwargs):
    """Split up the power of a product of scalars, or of another power.

    See `collect_scalar_powers`. In particular, this distributes an integer
    exponent over the factors of a product:

    ```python
    >>> Psi = KetSymbol("Psi", hs=0)
    >>> Phi = KetSymbol("Phi", hs=0)
    >>> p = BraKet.create(Psi, Phi)
    >>> expr = split_scalar_power(ScalarPower, (3 * p, ScalarValue(2)), {})
    >>> expr.operands == (9, p**2)
    True

    ```
    """
    from qalgebra.core.scalar_algebra import ScalarValue

    base, exp = ops
    if isinstance(getattr(exp, 'val', None), sympy.Float) and exp.val % 1 == 0:
        # Unlike other types of numbers, a SymPy float is not equal to the
        # corresponding integer
        return cls.create(base, ScalarValue.create(int(exp.val)))
    if not _is_nested_base(base):
        return ops, kwargs
    times_cls = cls._times_cls
    factors, _ = collect_scalar_powers(times_cls, (cls(*ops),), {})
    if len(factors) == 1 and factors[0] == cls(*ops):
        return ops, kwargs
    return times_cls.create(*factors)


def _is_scalar_value(scalar):
    """Check if `scalar` is not zero, and wraps a number or SymPy object."""
    from qalgebra.core.scalar_algebra import One, ScalarValue

    return isinstance(scalar, ScalarValue) or scalar is One


def _is_nested_base(base):
    """Check if `base` is a product, a power, or a number.

    The power of any of these may have factors in common with the remaining
    factors in a product.
    """
    from qalgebra.core.scalar_algebra import ScalarPower, ScalarTimes

    return _is_scalar_value(base) or isinstance(
        base, (ScalarTimes, ScalarPower)
    )


def _is_real_number(scalar):
    """Check if `scalar` is a number (not symbolic), and real."""
    val = getattr(scalar, 'val', None)
    if isinstance(val, sympy.Basic):
        return bool(val.is_number and val.is_extended_real)
    return val is not None and not isinstance(val, complex)


def _integer_part(scalar):
    """The sum of all integer terms in `scalar`.

    This includes the integer part of a number, and any symbolic term that is
    known to be an integer.
    """
    from qalgebra.core.scalar_algebra import ScalarPlus

    if isinstance(scalar, ScalarPlus):
        scalar = scalar.operands[0]
    val = getattr(scalar, 'val', 0)
    if not isinstance(val, sympy.Basic):
        return math.floor(val.real)
    res = 0
    for term in sympy.Add.make_args(val):
        if term.is_number and term.is_extended_real:
            res += int(sympy.floor(term))
        elif term.is_integer:
            res += term
    return res


def distribute_minus_sign(cls, ops, kwargs):
    """Distribute a factor of -1 over a sum.

    This only applies to a product of exactly two operands, -1 and the sum.
    For example:

    ```python
    >>> Psi = KetSymbol("Psi", hs=0)
    >>> Phi = KetSymbol("Phi", hs=0)
    >>> braket = BraKet.create(Psi, Phi)

    >>> distribute_minus_sign(ScalarTimes, (-1, braket + 1), {})
    -1 - <Psi|Phi>^(0)
    >>> distribute_minus_sign(ScalarTimes, (-2, braket + 1), {})
    ((-2, 1 + <Psi|Phi>^(0)), {})

    ```
    """
    # This is equivalent to the rule for -1 in the `_rules` of any
    # `ScalarTimesQuantumExpression`. It is not in `ScalarTimes._binary_rules`,
    # because in a product with more factors, -1 must remain a prefactor, so
    # that `collect_scalar_summands` recognizes the product.
    if len(ops) == 2 and ops[0] == -1 and isinstance(ops[1], cls._plus_cls):
        return cls._plus_cls.create(*[-1 * op for op in ops[1].operands])
    return ops, kwargs


def match_replace(cls, ops, kwargs):
    """Apply the first matching rule in `cls._rules` to the full operand
    specification.

    Each rule consists of a pattern and a function that provides a replacement
    for the whole expression or raises a {exc}`.CannotSimplify` exception.

    First, define an operation:

    ```python
    >>> class Invert(Operation):
    ...     _rules = OrderedDict()
    ...     simplifications = [match_replace, ]

    ```

    Then, define some rules:

    ```python
    >>> A = wc("A")
    >>> A_float = wc("A", head=float)
    >>> Invert_A = pattern(Invert, A)
    >>> Invert._rules.update([
    ...     ('r1', (pattern_head(Invert_A), lambda A: A)),
    ...     ('r2', (pattern_head(A_float), lambda A: 1./A)),
    ... ])

    ```

    Check the rule application:

    ```python
    >>> print(srepr(Invert.create("hallo")))  # matches no rule
    Invert('hallo')
    >>> Invert.create(Invert("hallo"))        # matches first rule
    'hallo'
    >>> Invert.create(.2)                     # matches second rule
    5.0

    ```

    A pattern can also have the same wildcard appear twice:

    ```python
    >>> class X(Operation):
    ...     _rules = {
    ...         'r1': (pattern_head(A, A), lambda A: A),
    ...     }
    ...     simplifications = [match_replace, ]
    >>> X.create(1,2)
    X(1, 2)
    >>> X.create(1,1)
    1

    ```
    """
    expr = ProtoExpr(ops, kwargs)
    if LOG:
        logger = logging.getLogger('QAlgebra.create')
    for key, rule in cls._rules.items():
        pat, replacement = rule
        match_dict = match_pattern(pat, expr)
        if match_dict:
            try:
                replaced = replacement(**match_dict)
                if LOG:
                    logger.debug(
                        "%sRule %s.%s: (%s, %s) -> %s",
                        ("  " * (LEVEL)),
                        cls.__name__,
                        key,
                        expr.args,
                        expr.kwargs,
                        replaced,
                    )
                return replaced
            except CannotSimplify:
                if LOG_NO_MATCH:
                    logger.debug(
                        "%sRule %s.%s: no match: CannotSimplify",
                        ("  " * (LEVEL)),
                        cls.__name__,
                        key,
                    )
                continue
        else:
            if LOG_NO_MATCH:
                logger.debug(
                    "%sRule %s.%s: no match: %s",
                    ("  " * (LEVEL)),
                    cls.__name__,
                    key,
                    match_dict.reason,
                )
    # No matching rules
    return ops, kwargs


def _get_binary_replacement(first, second, cls):
    """Helper function for `match_replace_binary`."""
    expr = ProtoExpr([first, second], {})
    if LOG:
        logger = logging.getLogger('QAlgebra.create')
    for key, rule in cls._binary_rules.items():
        pat, replacement = rule
        match_dict = match_pattern(pat, expr)
        if match_dict:
            try:
                replaced = replacement(**match_dict)
                if LOG:
                    logger.debug(
                        "%sRule %s.%s: (%s, %s) -> %s",
                        ("  " * (LEVEL)),
                        cls.__name__,
                        key,
                        expr.args,
                        expr.kwargs,
                        replaced,
                    )
                return replaced
            except CannotSimplify:
                if LOG_NO_MATCH:
                    logger.debug(
                        "%sRule %s.%s: no match: CannotSimplify",
                        ("  " * (LEVEL)),
                        cls.__name__,
                        key,
                    )
                continue
        else:
            if LOG_NO_MATCH:
                logger.debug(
                    "%sRule %s.%s: no match: %s",
                    ("  " * (LEVEL)),
                    cls.__name__,
                    key,
                    match_dict.reason,
                )
    return None


def match_replace_binary(cls, ops, kwargs):
    """Apply the rules in `cls._binary_rules` to pairs of subsequent operands.

    This is similar to `match_replace`, but for operations of arbitrary length,
    such that subsequent operands are matched pairwise. For example:

    ```python
    >>> A = wc("A")
    >>> class FilterDupes(Operation):
    ...     _binary_rules = {
    ...          'filter_dupes': (pattern_head(A,A), lambda A: A)}
    ...     simplifications = [match_replace_binary, assoc]
    ...     _neutral_element = 0
    >>> FilterDupes.create(1,2,3,4)         # No duplicates
    FilterDupes(1, 2, 3, 4)
    >>> FilterDupes.create(1,2,2,3,4)       # Some duplicates
    FilterDupes(1, 2, 3, 4)

    ```

    Note that this only works for *subsequent* duplicate entries:

    ```python
    >>> FilterDupes.create(1,2,3,2,4)       # No *subsequent* duplicates
    FilterDupes(1, 2, 3, 2, 4)

    ```

    Any operation that uses binary reduction must be associative and define a
    neutral element. The binary rules must be compatible with associativity,
    i.e., there is no specific order in which the rules are applied to pairs of
    operands.
    """
    assert assoc in cls.simplifications, (
        cls.__name__ + " must be associative to use match_replace_binary"
    )
    assert hasattr(cls, '_neutral_element'), (
        cls.__name__ + " must define a neutral element to use "
        "match_replace_binary"
    )
    fops = _match_replace_binary(cls, list(ops))
    if len(fops) == 1:
        return fops[0]
    elif len(fops) == 0:
        return cls._neutral_element
    else:
        return fops, kwargs


def _match_replace_binary(cls, ops: list) -> list:
    """Reduce the list of `ops`."""
    n = len(ops)
    if n <= 1:
        return ops
    ops_left = ops[: n // 2]
    ops_right = ops[n // 2 :]
    return _match_replace_binary_combine(
        cls,
        _match_replace_binary(cls, ops_left),
        _match_replace_binary(cls, ops_right),
    )


def _match_replace_binary_combine(cls, a: list, b: list) -> list:
    """Combine the two fully reduced lists `a` and `b`."""
    if len(a) == 0 or len(b) == 0:
        return a + b
    r = _get_binary_replacement(a[-1], b[0], cls)
    if r is None:
        return a + b
    if r == cls._neutral_element:
        return _match_replace_binary_combine(cls, a[:-1], b[1:])
    if isinstance(r, cls):
        r = list(r.args)
    else:
        r = [
            r,
        ]
    return _match_replace_binary_combine(
        cls, _match_replace_binary_combine(cls, a[:-1], r), b[1:]
    )


def reorder(cls, ops, kwargs):
    """Restore the order of `orderby` after a rule has removed operands.

    Use this after `match_replace_binary` if only some of the operands commute.
    If two operands cancel, others that did not commute with them may have to
    be exchanged:

    ```python
    >>> A = OperatorSymbol('A', hs=1)
    >>> B = OperatorSymbol('B', hs=LocalSpace(0) * LocalSpace(2))
    >>> reorder(OperatorTimes, (A, B), {})
    B^(0*2) * A^(1)
    >>> (A * Phase(1, hs=2)) * (Phase(-1, hs=2) * B)
    B^(0*2) * A^(1)

    ```

    As this may result in new pairs for `match_replace_binary`, the expression
    is then created from the re-ordered operands.
    """
    ordered_ops, _ = orderby(cls, ops, kwargs)
    if ordered_ops == list(ops):
        return ops, kwargs
    return cls.create(*ordered_ops, **kwargs)


def check_cdims(cls, ops, kwargs):
    """Check that all operands (`ops`) have equal channel dimension."""
    if not len({o.cdim for o in ops}) == 1:
        raise ValueError("Not all operands have the same cdim:" + str(ops))
    return ops, kwargs


def convert_to_spaces(cls, ops, kwargs):
    """Allow for `str` and `int` as {class}`.LocalSpace` shorthand.

    For all operands that are not a {class}`.HilbertSpace` (i.e., that are of
    type `str` or `int`), substitute {class}`.LocalSpace` objects with the
    corresponding labels: for a string, just itself; for an int, a string
    version of that int.
    """
    from qalgebra.core.hilbert_space_algebra import HilbertSpace, LocalSpace

    cops = [o if isinstance(o, HilbertSpace) else LocalSpace(o) for o in ops]
    return cops, kwargs


def empty_trivial(cls, ops, kwargs):
    """Convert a product of zero Hilbert spaces to the {obj}`.TrivialSpace`."""
    from qalgebra.core.hilbert_space_algebra import TrivialSpace

    if len(ops) == 0:
        return TrivialSpace
    else:
        return ops, kwargs


def implied_local_space(*, arg_index=None, keys=None):
    """Return a simplification that converts labels to Hilbert spaces.

    The simplification converts the positional argument `arg_index` from `str`
    or `int` to a subclass of {class}`.LocalSpace`, as well as any keyword
    argument with one of the given `keys`.

    The exact type of the resulting Hilbert space is determined by the
    `default_hs_cls` argument of {func}`.init_algebra`.

    In many cases, we have `implied_local_space` (in `create`) in addition to a
    conversion in `__init__`, so that `match_replace` etc. can rely on the
    relevant arguments being a {class}`.HilbertSpace` instance.
    """
    from qalgebra.core.hilbert_space_algebra import HilbertSpace, LocalSpace

    def args_to_local_space(cls, args, kwargs):
        """Convert `str`, `int` of selected args to {class}`.LocalSpace`."""
        if isinstance(args[arg_index], LocalSpace):
            new_args = args
        else:
            if isinstance(args[arg_index], (int, str)):
                try:
                    hs = cls._default_hs_cls(args[arg_index])
                except AttributeError:
                    hs = LocalSpace(args[arg_index])
            else:
                hs = args[arg_index]
                assert isinstance(hs, HilbertSpace)
            new_args = (
                tuple(args[:arg_index]) + (hs,) + tuple(args[arg_index + 1 :])
            )
        return new_args, kwargs

    def kwargs_to_local_space(cls, args, kwargs):
        """Convert `str`, `int` of selected kwargs to {class}`.LocalSpace`."""
        if all([isinstance(kwargs[key], LocalSpace) for key in keys]):
            new_kwargs = kwargs
        else:
            new_kwargs = {}
            for key, val in kwargs.items():
                if key in keys:
                    if isinstance(val, (int, str)):
                        try:
                            val = cls._default_hs_cls(val)
                        except AttributeError:
                            val = LocalSpace(val)
                    assert isinstance(val, HilbertSpace)
                new_kwargs[key] = val
        return args, new_kwargs

    def to_local_space(cls, args, kwargs):
        """Convert `str`, `int` of selected args and kwargs to
        {class}`.LocalSpace`.
        """
        new_args, __ = args_to_local_space(cls, args, kwargs)
        __, new_kwargs = kwargs_to_local_space(cls, args, kwargs)
        return new_args, new_kwargs

    if (arg_index is not None) and (keys is None):
        return args_to_local_space
    elif (arg_index is None) and (keys is not None):
        return kwargs_to_local_space
    elif (arg_index is not None) and (keys is not None):
        return to_local_space
    else:
        raise ValueError("must give at least one of arg_index and keys")


def delegate_to_method(mtd):
    """Return a simplification that delegates to the method `mtd` of the
    operand.

    The simplification leaves an operand that does not define the method
    unchanged.
    """

    def _delegate_to_method(cls, ops, kwargs):
        assert len(ops) == 1
        (op,) = ops
        if hasattr(op, mtd):
            return getattr(op, mtd)()
        else:
            return ops, kwargs

    return _delegate_to_method


def scalars_to_op(cls, ops, kwargs):
    r"""Convert any scalar $\alpha$ in `ops` into an operator
    $\alpha \identity$.
    """
    from qalgebra.core.scalar_algebra import is_scalar

    op_ops = []
    for op in ops:
        if is_scalar(op):
            op_ops.append(op * cls._one)
        else:
            op_ops.append(op)
    return op_ops, kwargs


def zero_operand(cls, ops, kwargs):
    """Simplify to zero if the single operand in `ops` is zero."""
    assert len(ops) == 1
    if ops[0].is_zero:
        return cls._zero
    else:
        return ops, kwargs


def convert_to_scalars(cls, ops, kwargs):
    """Convert all `ops` to {class}`.Scalar` instances.

    Any entry that is not a {class}`.Scalar` is wrapped in a
    {class}`.ScalarValue`.
    """
    from qalgebra.core.scalar_algebra import Scalar, ScalarValue

    scalar_ops = []
    for op in ops:
        if not isinstance(op, Scalar):
            scalar_ops.append(ScalarValue(op))
        else:
            scalar_ops.append(op)
    return scalar_ops, kwargs


def disjunct_hs_zero(cls, ops, kwargs):
    """Return {obj}`.ZeroOperator` if all `ops` have disjunct Hilbert spaces.

    Otherwise, return `ops` and `kwargs` unchanged.
    """
    from qalgebra.core.hilbert_space_algebra import TrivialSpace
    from qalgebra.core.operator_algebra import ZeroOperator

    hilbert_spaces = []
    for op in ops:
        try:
            hs = op.space
        except AttributeError:  # scalars
            hs = TrivialSpace
        for hs_prev in hilbert_spaces:
            if not hs.isdisjoint(hs_prev):
                return ops, kwargs
        hilbert_spaces.append(hs)
    return ZeroOperator


def commutator_order(cls, ops, kwargs):
    """Apply the anti-commutative property of the commutator.

    This establishes a standard ordering of the commutator arguments.
    """
    from qalgebra.core.operator_algebra import Commutator

    assert len(ops) == 2
    if cls.order_key(ops[1]) < cls.order_key(ops[0]):
        return -1 * Commutator.create(ops[1], ops[0])
    else:
        return ops, kwargs


def accept_bras(cls, ops, kwargs):
    """Accept operands that are all bras.

    These are turned into the bra of the operation applied to all corresponding
    kets. An empty list of operands is returned unchanged.
    """
    from qalgebra.core.state_algebra import Bra

    if len(ops) == 0:
        return ops, kwargs
    kets = []
    for bra in ops:
        if isinstance(bra, Bra):
            kets.append(bra.ket)
        else:
            return ops, kwargs
    return Bra.create(cls.create(*kets, **kwargs))


def basis_ket_zero_outside_hs(cls, ops, kwargs):
    """Return {obj}`.ZeroKet` for an index outside the Hilbert space.

    For `BasisKet.create(ind, hs=hs)` with an integer label `ind`, return
    {obj}`.ZeroKet` if `ind` is outside of the range of the underlying Hilbert
    space.
    """
    from qalgebra.core.state_algebra import ZeroKet

    (ind,) = ops
    hs = kwargs['hs']
    if isinstance(ind, int):
        if ind < 0 or (hs._dimension is not None and ind >= hs._dimension):
            return ZeroKet
    return ops, kwargs


def indexed_sum_over_const(cls, ops, kwargs):
    r"""Execute an indexed sum over a term that does not depend on the
    summation indices.

    $$
    \sum_{j=1}^{N} a = N a
    $$

    For example:

    ```python
    >>> a = symbols('a')
    >>> i, j  = (IdxSym(s) for s in ('i', 'j'))
    >>> unicode(Sum(i, 1, 2)(a))
    '2 a'
    >>> unicode(Sum(j, 1, 2)(Sum(i, 1, 2)(a * i)))
    '∑_{i=1}^{2} 2 i a'

    ```
    """
    assert len(ops) == 1  # only 'term'
    assert len(kwargs) == 1  # only 'ranges'
    term = ops[0]
    ranges = kwargs['ranges']
    new_ranges = []
    new_term = term
    for r in ranges:
        if r.index_symbol not in term.free_symbols:
            try:
                new_term *= len(r)
            except TypeError:
                new_ranges.append(r)
        else:
            new_ranges.append(r)
    if len(new_ranges) == 0:
        return new_term
    else:
        return (new_term,), dict(ranges=tuple(new_ranges))


def _ranges_key(r, delta_indices):
    """Sorting key for ranges.

    When used with `reverse=True`, this can be used to sort index ranges into
    the order we would prefer to eliminate them by evaluating Kronecker deltas:
    first, eliminate primed indices, then index names higher in the alphabet.
    """
    idx = r.index_symbol
    if idx in delta_indices:
        return (r.index_symbol.primed, r.index_symbol.name)
    else:
        # ranges that are not in delta_indices should remain in the original
        # order
        return (0, ' ')


def indexed_sum_over_kronecker(cls, ops, kwargs):
    r"""Execute sums over {func}`.KroneckerDelta` prefactors.

    $$
    \sum_{i} \delta_{ij} A_i = A_j
    $$

    For example:

    ```python
    >>> i, j = symbols('i, j', cls=IdxSym)
    >>> n = symbols('n')
    >>> A_i = OperatorSymbol(StrLabel(sympy.IndexedBase('A')[i]), hs=0)
    >>> print(ascii(Sum(i, 0, 2)(KroneckerDelta(i, j) * A_i)))
    A_j^(0)

    ```

    The sum remains unevaluated if this would put a symbol other than an
    {class}`.IdxSym` into a label. Such a symbol would become a fixed part of
    the label, or result in an invalid label. Substituting a number for the
    symbol resolves the sum:

    ```python
    >>> expr = Sum(i, 0, 2)(KroneckerDelta(i, n) * A_i)
    >>> print(ascii(expr))
    Sum_{i=0}^{2} KroneckerDelta(i, n) * A_i^(0)
    >>> print(ascii(expr.substitute({n: 1})))
    A_1^(0)
    >>> expr.substitute({n: 5})
    ZeroOperator

    ```
    """
    from qalgebra.core.abstract_quantum_algebra import QuantumExpression

    assert len(ops) == 1  # only 'term'
    assert len(kwargs) == 1  # only 'ranges'
    term = ops[0]
    ranges = kwargs['ranges']
    assert isinstance(term, QuantumExpression)
    deltas = set(Pattern(head=sympy.KroneckerDelta).findall(term))
    if len(deltas) == 0:
        return ops, kwargs  # nothing to do
    else:  # the term contains at least one KroneckerDelta
        delta_indices = set.union(
            *[
                set(
                    [
                        idx
                        for idx in delta.free_symbols
                        if isinstance(idx, IdxSym)
                    ]
                )
                for delta in deltas
            ]
        )
        ranges = tuple(
            sorted(  # sort in the order we'd prefer to eliminate
                ranges,
                key=partial(_ranges_key, delta_indices=delta_indices),
                reverse=True,
            )
        )
        buffer = [(term, ranges)]
        i = 0  # position in buffer that we're currently handling
        i_range = 0  # position of index-range for current buffer item
        while i < len(buffer):
            t, rs = buffer[i]
            if rs[i_range].index_symbol in delta_indices:
                new_items, flag = _deltasummation(t, rs, i_range)
                new_rs = new_items[0][1]  # same for all new_items
                buffer = buffer[:i] + new_items + buffer[i + 1 :]
                assert flag in [1, 2, 3]
                if flag == 2:
                    i_range += 1
                    # * for flag == 1, leaving i_range unchanged will
                    # effectively go to the next range (as the current range
                    # was removed)
                    # * for flag == 3, buffer[i] has changed, and we'll want to
                    # call it again with the same i_range
            else:
                # if the index symbol doesn't occur in any KroneckerDelta,
                # there is no chance _deltasummation will do anything; so we
                # just skip to the next index
                i_range += 1
                new_rs = rs
            if i_range >= len(new_rs):
                # if we've exhausted the index-ranges for the current buffer
                # item, go to the next buffer item
                i += 1
                i_range = 0
        if len(buffer) == 1 and buffer[0] == (term, ranges):
            return ops, kwargs  # couldn't resolve deltas
        else:
            t, rs = buffer[0]
            res = t
            if len(rs) > 0:
                res = cls.create(t, ranges=rs)
            for t, rs in buffer[1:]:
                if len(rs) > 0:
                    t = cls.create(t, ranges=rs)
                res += t
            return res


def _factors_for_expand_delta(expr):
    """Yield factors from `expr`, mixing SymPy and QAlgebra.

    Auxiliary routine for `_expand_delta`.
    """
    from qalgebra.core.abstract_quantum_algebra import (
        ScalarTimesQuantumExpression,
    )
    from qalgebra.core.scalar_algebra import ScalarTimes, ScalarValue

    if isinstance(expr, ScalarTimesQuantumExpression):
        yield from _factors_for_expand_delta(expr.coeff)
        yield expr.term
    elif isinstance(expr, ScalarTimes):
        for op in expr.operands:
            yield from _factors_for_expand_delta(op)
    elif isinstance(expr, ScalarValue):
        yield from _factors_for_expand_delta(expr.val)
    elif isinstance(expr, sympy.Basic) and expr.is_Mul:
        yield from expr.args
    else:
        yield expr


def _expand_delta(expr, idx):
    """Expand the first SymPy `Add` containing a simple SymPy `KroneckerDelta`.

    Auxiliary routine for `_deltasummation`. Adapted from SymPy. The input
    `expr` may be a {class}`.QuantumExpression` or a
    {class}`sympy.core.basic.Basic` instance.

    Returns a list of summands. The elements of the list may be
    {class}`.QuantumExpression` or {class}`sympy.core.basic.Basic` instances.
    There is no guarantee of type stability: an input
    {class}`.QuantumExpression` may result in a {class}`sympy.core.basic.Basic`
    instance in the returned list.
    """
    found_first_delta = False
    summands = None
    for factor in _factors_for_expand_delta(expr):
        need_to_expand = False
        if not found_first_delta and isinstance(factor, sympy.Basic):
            if factor.is_Add and _has_simple_delta(factor, idx):
                need_to_expand = True
        if need_to_expand:
            found_first_delta = True
            if summands is None:
                summands = list(factor.args)
            else:
                summands = [summands[0] * t for t in factor.args]
        else:
            if summands is None:
                summands = [
                    factor,
                ]
            else:
                summands = [t * factor for t in summands]
    return summands


def _split_sympy_quantum_factor(expr):
    """Split a product into SymPy and QAlgebra factors.

    This is a helper routine for applying some SymPy transformation on an
    arbitrary product-like expression in QAlgebra. The idea is this:

    ```text
    expr -> sympy_factor, quantum_factor
    sympy_factor -> sympy_function(sympy_factor)
    expr -> sympy_factor * quantum_factor
    ```
    """
    from qalgebra.core.abstract_quantum_algebra import (
        QuantumExpression,
        ScalarTimesQuantumExpression,
    )
    from qalgebra.core.scalar_algebra import One, ScalarTimes, ScalarValue

    if isinstance(expr, ScalarTimesQuantumExpression):
        sympy_factor, quantum_factor = _split_sympy_quantum_factor(expr.coeff)
        quantum_factor *= expr.term
    elif isinstance(expr, ScalarValue):
        sympy_factor = sympy.sympify(expr.val)  # may be a native number
        quantum_factor = expr._one
    elif isinstance(expr, ScalarTimes):
        sympy_factor = sympy.S(1)
        quantum_factor = expr._one
        for op in expr.operands:
            op_sympy, op_quantum = _split_sympy_quantum_factor(op)
            sympy_factor *= op_sympy
            quantum_factor *= op_quantum
    elif isinstance(expr, ScalarValue._val_types):
        sympy_factor = sympy.sympify(expr)
        quantum_factor = One
    else:
        sympy_factor = sympy.S(1)
        quantum_factor = expr
    assert isinstance(sympy_factor, sympy.Basic)
    assert isinstance(quantum_factor, QuantumExpression)
    return sympy_factor, quantum_factor


def _extract_deltas(expr, idx):
    """Extract each "simple" Kronecker delta containing `idx` from `expr`.

    For every way to write `expr` as the product of a simple Kronecker delta
    and a `new_expr`, yield a tuple of the SymPy `KroneckerDelta` instance and
    `new_expr`.

    On input, `expr` can be a {class}`.QuantumExpression` or a
    {class}`sympy.core.basic.Basic` object. On output, `new_expr` is guaranteed
    to be a {class}`.QuantumExpression`.
    """
    from qalgebra.core.abstract_quantum_algebra import QuantumExpression
    from qalgebra.core.scalar_algebra import ScalarValue

    sympy_factor, quantum_factor = _split_sympy_quantum_factor(expr)
    factors = sympy.Mul.make_args(sympy_factor)
    for i, delta in enumerate(factors):
        if not _is_simple_delta(delta, idx):
            continue
        new_expr = sympy.Mul(*factors[:i], *factors[i + 1 :]) * quantum_factor
        if isinstance(new_expr, ScalarValue._val_types):
            new_expr = ScalarValue.create(new_expr)
        assert isinstance(new_expr, QuantumExpression)
        yield delta, new_expr


def _labels_with_index(expr, idx):
    """Yield all symbolic labels in `expr` that contain the free symbol `idx`.

    Auxiliary routine for `_puts_symbol_in_label`. The `expr` may be an
    {class}`.Expression`, or any argument of an {class}`.Expression`.
    """
    from qalgebra.core.indexed_operations import IndexedSum

    if isinstance(expr, SymbolicLabelBase):
        if idx in expr.free_symbols:
            yield expr
    elif isinstance(expr, IndexedSum) and idx in expr.bound_symbols:
        return  # `idx` is a different symbol inside of the sum
    elif isinstance(expr, Expression):
        for arg in (*expr.args, *expr.kwargs.values()):
            yield from _labels_with_index(arg, idx)


def _puts_symbol_in_label(expr, idx, value):
    """Check if replacing `idx` by `value` puts a symbol into a label.

    Return True if replacing the index symbol `idx` by the SymPy expression
    `value` in `expr` results in any symbolic label that contains a symbol (or
    an undefined function) from `value`, other than an {class}`.IdxSym`. The
    value of such a symbol must be known to render the label.

    This is always False if `value` is not a SymPy expression.
    """
    if not isinstance(value, sympy.Basic):
        return False
    symbols = {s for s in value.free_symbols if not isinstance(s, IdxSym)}
    symbols |= value.atoms(AppliedUndef)
    if len(symbols) == 0:
        return False
    return any(
        label.expr.subs(idx, value).has(*symbols)
        for label in _labels_with_index(expr, idx)
    )


def _count_in_range(number, index_range):
    """Count how many times the index takes the value `number`.

    Auxiliary routine for `_deltasummation`. The `number` is a SymPy number,
    and `index_range` is an `IndexRangeBase` instance. The result can only be
    larger than 1 for an {class}`.IndexOverList` with repeated values.

    Returns None if the count cannot be determined, e.g., because the list of
    values for the index contains symbols.
    """
    if isinstance(index_range, IndexOverList):
        candidates = index_range.values
    else:  # the values are distinct integers
        candidates = [int(sympy.re(number))]
        if candidates[0] not in index_range:
            return 0
    count = sympy.Add(*[sympy.KroneckerDelta(v, number) for v in candidates])
    return int(count) if count.is_Integer else None


def _is_always_zero(delta, idx):
    """Check if a Kronecker delta is zero for every value of `idx`.

    Auxiliary routine for `_deltasummation`. The `delta` is a "simple" SymPy
    `KroneckerDelta`, i.e., its arguments are equal for a single value of
    `idx`. It is always zero if that value contradicts the assumptions of
    `idx`, e.g. if it is a fraction for an integer.

    Returns False if this cannot be determined.
    """
    # The arguments are equal for a * idx + b = 0
    a, b = (delta.args[0] - delta.args[1]).as_poly(idx).all_coeffs()
    if a.is_zero is not False and b.is_zero is not False:
        return False  # equal for every `idx` if a = b = 0
    value = sympy.expand(-b / a)
    if value.has(sympy.Float):
        return False  # there may be a rounding error
    return check_assumptions(value, against=idx) is False


def _deltasummation(term, ranges, i_range):
    """Partially execute a summation for `term` with a Kronecker delta for one
    of the summation indices.

    This implements the solution to the core sub-problem in
    `indexed_sum_over_kronecker`.

    Arguments:

    - `term`: The term of the sum ({class}`.QuantumExpression`).
    - `ranges`: The list of all summation index ranges (`IndexRangeBase`
      instances).
    - `i_range`: The list-index of the element in `ranges` that should be
      eliminated.

    Returns a tuple `(result, flag)` where `result` is a list of
    `(new_term, new_ranges)` tuples and `flag` is an integer.

    There are three possible cases, indicated by the returned `flag`. Consider
    the following setup:

    ```python
    >>> i, j, k = symbols('i, j, k', cls=IdxSym)
    >>> i_range = IndexOverList(i, (0, 1))
    >>> j_range = IndexOverList(j, (0, 1))
    >>> ranges = [i_range, j_range]
    >>> def A(i, j):
    ...    from sympy import IndexedBase
    ...    return OperatorSymbol(StrLabel(IndexedBase('A')[i, j]), hs=0)

    ```

    If executing the sum produces a single non-zero term, `flag` is 1, and
    `result` is `[(new_term, new_ranges)]` where `new_ranges` contains the
    input `ranges` without the eliminated range specified by `i_range`. This
    should be the most common case for calls to `_deltasummation`:

    ```python
    >>> term = KroneckerDelta(i, j) * A(i, j)
    >>> result, flag = _deltasummation(term, [i_range, j_range], 1)
    >>> assert result == [(A(i, i), [i_range])]
    >>> assert flag == 1

    ```

    If the eliminated index is replaced by a number, `new_term` is multiplied
    with the number of times that the number occurs in the range of the index.
    Thus, it is zero for a number outside of the range:

    ```python
    >>> term = KroneckerDelta(j, 5) * A(i, j)
    >>> result, flag = _deltasummation(term, [i_range, j_range], 1)
    >>> assert result == [(ZeroOperator, [i_range])]
    >>> assert flag == 1

    ```

    Likewise, `new_term` is zero if the Kronecker delta is zero for every value
    that is compatible with the assumptions of the index symbol:

    ```python
    >>> term = KroneckerDelta(3 * j, 3 * k + 1) * A(i, j)
    >>> result, flag = _deltasummation(term, [i_range, j_range], 1)
    >>> assert result == [(ZeroOperator, [i_range])]
    >>> assert flag == 1

    ```

    If executing the sum for the index symbol specified via `i_range` does not
    reduce the sum, `flag` is 2, and `result` is the list `[(term, ranges)]`
    with unchanged `term` and `ranges`. This includes the case where the index
    symbol occurs in a label, and would be replaced by an expression with a
    symbol that is not an {class}`.IdxSym`:

    ```python
    >>> term = KroneckerDelta(j, k) * A(i, j)
    >>> result, flag = _deltasummation(term, [i_range, j_range], 0)
    >>> assert result == [(term, [i_range, j_range])]
    >>> assert flag == 2
    >>> term = KroneckerDelta(i, symbols('n')) * A(i, j)
    >>> result, flag = _deltasummation(term, [i_range, j_range], 0)
    >>> assert result == [(term, [i_range, j_range])]
    >>> assert flag == 2

    ```

    This also covers the case where there is no Kronecker delta in the term:

    ```python
    >>> term = A(i, j)
    >>> result, flag = _deltasummation(term, [i_range, j_range], 0)
    >>> assert result == [(term, [i_range, j_range])]
    >>> assert flag == 2

    ```

    If `term` does not contain a Kronecker delta as a factor, but in a sum that
    can be expanded, `flag` is 3, and `result` is a list
    `[(summand1, ranges), (summand2, ranges), ...]` for the summands of that
    expansion. In this case, `_deltasummation` should be called again for every
    tuple in the list, with the same `i_range`:

    ```python
    >>> term = (KroneckerDelta(i, j) + 1) * A(i, j)
    >>> result, flag = _deltasummation(term, [i_range, j_range], 1)
    >>> assert result == [
    ...     (A(i, j), [i_range, j_range]),
    ...     (KroneckerDelta(i,j) * A(i, j), [i_range, j_range])]
    >>> assert flag == 3

    ```
    """
    from qalgebra.core.abstract_quantum_algebra import QuantumExpression
    from qalgebra.core.scalar_algebra import ScalarValue

    idx = ranges[i_range].index_symbol
    summands = _expand_delta(term, idx)
    if len(summands) > 1:
        return [(summand, ranges) for summand in summands], 3
    new_ranges = ranges[:i_range] + ranges[i_range + 1 :]
    for delta, expr in _extract_deltas(summands[0], idx):
        solns = sympy.solve(delta.args[0] - delta.args[1], idx)
        if len(solns) == 0 and _is_always_zero(delta, idx):
            return [(expr._zero, new_ranges)], 1
        if len(solns) != 1:
            continue
        value = solns[0]
        if not _puts_symbol_in_label(expr, idx, value):
            break
    else:  # there is no delta that we can resolve
        return [(term, ranges)], 2
    count = None
    if value.is_number:
        count = _count_in_range(value, ranges[i_range])
    if count == 0:
        # `expr` may not be defined for a `value` outside of the range
        return [(expr._zero, new_ranges)], 1
    new_term = expr.substitute({idx: value})
    if isinstance(new_term, ScalarValue._val_types):
        # substituting the entire `expr` returns the plain `value`
        new_term = ScalarValue.create(new_term)
    if count is not None:
        new_term *= count
    elif _RESOLVE_KRONECKER_WITH_PIECEWISE:
        new_term *= ranges[i_range].piecewise_one(value)
    assert isinstance(new_term, QuantumExpression)
    return [(new_term, new_ranges)], 1


def derivative_via_diff(cls, ops, kwargs):
    """Delegate {meth}`.QuantumDerivative.create` to the `_diff` method.

    Thus, by having {meth}`.QuantumExpression.diff` delegate to
    {meth}`.QuantumDerivative.create`, instead of the `_diff` method directly,
    we get automatic caching of derivatives.
    """
    from qalgebra.core.abstract_quantum_algebra import _evaluate_at

    assert len(ops) == 1
    op = ops[0]
    derivs = kwargs['derivs']
    vals = kwargs['vals']
    # both `derivs` and `vals` are guaranteed to be tuples, via the conversion
    # that's happening in `QuantumDerivative.create`
    for sym, n in derivs:
        for _ in range(n):
            # `_diff` assumes that the derivative is not trivially zero
            if not sym.free_symbols.issubset(op.free_symbols):
                return op.__class__._zero
            op = op._diff(sym)
    if vals:
        return _evaluate_at(op, dict(vals))
    else:
        return op
