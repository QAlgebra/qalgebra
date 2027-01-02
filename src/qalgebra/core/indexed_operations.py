"""Base classes for indexed operations (sums and products)."""

from abc import ABCMeta

import attr

from ..pattern_matching import wc
from ..utils.indices import (
    IdxSym,
    IndexRangeBase,
    SymbolicLabelBase,
    yield_from_ranges,
)
from .abstract_algebra import Expression, Operation, _free_symbols, substitute
from .algebraic_properties import _puts_symbol_in_label
from .exceptions import InfiniteSumError

__all__ = ["IndexedSum"]


class IndexedSum(Operation, metaclass=ABCMeta):
    """Base class for indexed sums.

    Arguments:

    - `term`: The expression to sum over, generally depending on the index
      symbols of `ranges`.
    - `ranges`: Tuple of index ranges over which the sum runs, e.g.
      {class}`.IndexOverRange` instances. Each range must have a distinct index
      symbol. A single index range is converted to a single-element tuple.

    Attributes:

    - `ranges`: The tuple of index ranges.
    """

    _expanded_cls = None  # must be set by subclasses
    _expand_limit = 1000

    @classmethod
    def create(cls, term, *, ranges):
        """Instantiate the indexed sum while applying simplification rules.

        The `ranges` parameter *should* be a tuple, but for convenience, a
        single index range object is also accepted, and converted to a
        single-element tuple. Note that when applying rules for the creation of
        an {class}`.IndexedSum` object, `ranges` can be assumed to be a tuple.
        """
        # Note that `ranges` *must* be a keyword argument to match the
        # requirement that the positional arguments of an Operation are the
        # operands only. Moreover, the more specific QuantumIndexedSum is
        # also a QuantumOperation subclasses which requires that the operands
        # are in the same "fundmental set"
        if isinstance(ranges, IndexRangeBase):
            ranges = (ranges,)
        return super().create(term, ranges=tuple(ranges))

    def __init__(self, term, *, ranges):
        # `ranges` must be a keyword argument, see above.
        self._term = term
        if isinstance(ranges, IndexRangeBase):
            ranges = (ranges,)
        self.ranges = tuple(ranges)
        for r in self.ranges:
            if not isinstance(r, IndexRangeBase):
                # We need this type check to that we can use attr.astuple below
                raise TypeError(
                    "Every range must be an instance of IndexRangeBase"
                )

        index_symbols = set([r.index_symbol for r in ranges])
        if len(index_symbols) != len(self.ranges):
            raise ValueError(
                "ranges %s must have distinct index_symbols" % repr(ranges)
            )
        super().__init__(term, ranges=ranges)

    @property
    def term(self):
        """The term of the sum."""
        return self._term

    @property
    def operands(self):
        """Alias for {attr}`.IndexedSum.args`."""
        return (self._term,)

    @property
    def args(self):
        """Single-element tuple containing {attr}`.IndexedSum.term`."""
        return tuple([self._term])

    @property
    def kwargs(self):
        """Dictionary of keyword arguments (`ranges`)."""
        return dict(ranges=self.ranges)

    @property
    def variables(self):
        """List of the dummy (index) variable symbols.

        See also {attr}`.IndexedSum.bound_symbols` for a set of the same
        symbols.
        """
        return [r.index_symbol for r in self.ranges]

    @property
    def bound_symbols(self):
        """Set of bound variables, i.e., the index variable symbols.

        See also {attr}`.IndexedSum.variables` for an ordered list of the same
        symbols.
        """
        return set(self.variables)

    @property
    def free_symbols(self):
        """Set of all free symbols, excluding the index symbols of the sum.

        This includes any symbols in the values of an {class}`.IndexOverList`,
        and in the label of the Hilbert space of an
        {class}`.IndexOverFockSpace`. These are free even if they are the same
        as an index symbol.
        """
        return (self.term.free_symbols - self.bound_symbols).union(
            *[r.free_symbols for r in self.ranges]
        )

    @property
    def terms(self):
        """Iterator over the terms of the sum.

        Yield from the (possibly infinite) list of terms of the indexed sum, as
        if the sum was written out explicitly. Each yielded term is an instance
        of {class}`.Expression`.

        Raises:

        - {exc}`ValueError`: if an index in a symbolic label takes a value with
          a symbol that is not an {class}`.IdxSym`.
        """
        from qalgebra.core.scalar_algebra import ScalarValue

        if self._has_empty_range:
            # Iterating over an infinite range would never yield a term
            return
        for mapping in yield_from_ranges(self.ranges):
            for idx, val in mapping.items():
                if _puts_symbol_in_label(self.term, idx, val):
                    raise ValueError(
                        "Cannot write out the terms of %s: the value %s of "
                        "the index %s in a label must be known"
                        % (self, val, idx)
                    )
            term = self.term.substitute(mapping)
            if isinstance(term, ScalarValue._val_types):
                term = ScalarValue.create(term)
            assert isinstance(term, Expression)
            yield term

    @property
    def _has_empty_range(self):
        for ind_range in self.ranges:
            try:
                if len(ind_range) == 0:
                    return True
            except TypeError:  # infinite range
                pass
        return False

    def __len__(self):
        if self._has_empty_range:
            return 0
        length = 1
        for ind_range in self.ranges:
            try:
                length *= len(ind_range)
            except TypeError:
                raise InfiniteSumError(
                    "Cannot determine length from non-finite ranges"
                )
        return length

    def doit(
        self,
        classes=None,
        recursive=True,
        indices=None,
        max_terms=None,
        **kwargs,
    ):
        """Write out the indexed sum explicitly.

        If `classes` is None or {class}`.IndexedSum` is in `classes`,
        (partially) write out the indexed sum into an explicit sum of terms. If
        `recursive` is True, write out each of the new sum's summands by
        calling its `doit` method.

        Arguments:

        - `classes`: See {meth}`.Expression.doit`.
        - `recursive`: See {meth}`.Expression.doit`.
        - `indices`: List of {class}`.IdxSym` indices for which the sum should
          be expanded. If `indices` is a subset of the indices over which the
          sum runs, the sum will be partially expanded. If not given, expand
          the sum completely. Instead of an {class}`.IdxSym`, you may also give
          its name as a string, including any prime marks, e.g. `"i"` or
          `"i'"`. This selects every index with that name, whatever its
          assumptions. Any element of `indices` that is not an index of the sum
          is ignored.
        - `max_terms`: Number of terms after which to truncate the sum. This is
          particularly useful for infinite sums. If not given, expand all terms
          of the sum. Cannot be combined with `indices`.
        - `kwargs`: Keyword arguments for recursive calls to `doit`, see
          {meth}`.Expression.doit`.

        The result is the zero element of the algebra if there are no terms,
        e.g. for a sum over an empty range.

        If the sum is partially expanded, and a value that is written out
        contains the symbol of another index of the sum, that index is primed,
        so that the two remain distinct:

        ```python
        >>> i, j = symbols('i, j', cls=IdxSym)
        >>> s = OperatorIndexedSum(
        ...     OperatorSymbol('A', i, j, hs=0),
        ...     ranges=(IndexOverRange(i, 0, 2), IndexOverList(j, (i, 5))),
        ... )
        >>> print(ascii(s.doit(indices=[j])))
        Sum_{i'=0}^{2} (A^(0)(i', 5) + A^(0)(i', i))

        ```

        Raises:

        - {exc}`.InfiniteSumError`: if the sum has infinitely many terms, or
          too many terms to write out.
        - {exc}`ValueError`: if both `indices` and `max_terms` are given, or if
          `max_terms` is too large. Also, if an index in a symbolic label takes
          a value with a symbol that is not an {class}`.IdxSym`, such as `n`
          in `Sum(j, (n, 2))(A_j)`. The value of that symbol must be known to
          render the label.
        - {exc}`ValueError`: if a string in `indices` is not a valid name for
          an {class}`.IdxSym`.
        - {exc}`TypeError`: if an element of `indices` is neither an
          {class}`.IdxSym` nor a string.
        """
        return super().doit(
            classes, recursive, indices=indices, max_terms=max_terms, **kwargs
        )

    def _doit(self, **kwargs):
        indices = kwargs.get('indices', None)
        max_terms = kwargs.get('max_terms', None)
        if indices is None:
            return self._doit_full(max_terms=max_terms)
        else:
            if max_terms is not None:
                raise ValueError(
                    "max_terms is incompatible with summing over specific "
                    "indices"
                )
            return self._doit_over_indices(indices)

    def _doit_full(self, max_terms=None):
        res = None
        if max_terms is None:
            len(self)  # side-effect: raise InfiniteSumError
        else:
            if max_terms > self._expand_limit:
                raise ValueError(
                    "max_terms = %s must be smaller than the limit %s"
                    % (max_terms, self._expand_limit)
                )
        for i, term in enumerate(self.terms):
            if max_terms is not None:
                if i >= max_terms:
                    break
            if res is None:
                res = term
            else:
                res += term
            if i > self._expand_limit:
                raise InfiniteSumError(
                    "Cannot expand %s: more than %s terms"
                    % (self, self._expand_limit)
                )
        if res is None:  # empty sum
            return self._zero
        return res

    def _doit_over_indices(self, indices):
        selected = []  # positions in `ranges`, in the order of `indices`
        for index in indices:
            for pos in _find_index(index, self.variables):
                if pos not in selected:
                    selected.append(pos)
        # The index symbols must not be confused with the same symbols in the
        # values that are inserted into the term
        value_syms = set().union(
            *[self.ranges[pos].free_symbols for pos in selected]
        )
        sum = self.make_disjunct_indices(
            *[s for s in value_syms if isinstance(s, IdxSym)]
        )
        term = sum.term
        for pos in selected:
            term = self.__class__(term, ranges=sum.ranges[pos])._doit_full()
        ranges = tuple(
            r for (pos, r) in enumerate(sum.ranges) if pos not in selected
        )
        if term.is_zero or len(ranges) == 0:
            return term
        return self.__class__.create(term, ranges=ranges)

    def substitute(self, var_map):
        """Substitute sub-expressions.

        Arguments:

        - `var_map`: Dictionary with entries of the form `{expr:
          substitution}`.

        The index symbols of the sum are bound, and do not take part in the
        substitution: an entry for an index symbol only renames the index if
        its `substitution` is another {class}`.IdxSym` that does not occur in
        the sum yet, and has no effect on the sum otherwise. Conversely, if the
        `substitution` for any other symbol or sub-expression contains an index
        symbol of the sum, the index of the sum is primed, so that the two
        remain distinct:

        ```python
        >>> i, j = symbols('i, j', cls=IdxSym)
        >>> s = Sum(i, 0, 2)(OperatorSymbol('A', i, j, hs=0))
        >>> print(ascii(s.substitute({i: 1, j: 2})))
        Sum_{i=0}^{2} A^(0)(i, 2)
        >>> print(ascii(s.substitute({j: i})))
        Sum_{i'=0}^{2} A^(0)(i', i)

        ```

        The exception is an entry for a compound expression that contains an
        index symbol of the sum. This replaces the expression inside of the
        sum, and the index symbol is the index of the sum also in the
        `substitution`:

        ```python
        >>> A_ij = OperatorSymbol('A', i, j, hs=0)
        >>> B_i = OperatorSymbol('B', i, hs=0)
        >>> print(ascii(s.substitute({A_ij: B_i})))
        Sum_{i=0}^{2} B^(0)(i)

        ```

        Returns the expression that results from the substitution.
        """
        return super().substitute(var_map)

    def _substitute(self, var_map, safe=False):
        if self in var_map:
            if not safe or (type(var_map[self]) == type(self)):
                return var_map[self]

        # Entries for an index symbol do not apply to the term, other than for
        # renaming the index
        bound = self.bound_symbols
        term_map = {k: v for (k, v) in var_map.items() if k not in bound}
        renamed = self._indices_to_rename(var_map)
        if len(renamed) > 0:
            # None of the new symbols are in `self` or in `term_map`, so this
            # can precede the actual substitution
            self = self._rename_indices(renamed)
            term_map = {
                substitute(k, renamed): (
                    v
                    if bound.isdisjoint(_free_symbols(k))
                    else substitute(v, renamed)
                )
                for (k, v) in term_map.items()
            }
        term = substitute(self.term, term_map)
        ranges = tuple(r._substitute_values(var_map) for r in self.ranges)
        if safe:
            return self.__class__(term, ranges=ranges)
        else:
            return self.create(term, ranges=ranges)

    def _rename_indices(self, renamed):
        """Return a copy with the index symbols replaced according to the dict
        `renamed`. None of the new symbols may occur in the sum.
        """
        return self.__class__(
            substitute(self.term, renamed),
            ranges=tuple(
                attr.evolve(
                    r, index_symbol=renamed.get(r.index_symbol, r.index_symbol)
                )
                for r in self.ranges
            ),
        )

    def _indices_to_rename(self, var_map):
        """Return a dict that maps the index symbols that have to be renamed
        for the substitution of `var_map` to new symbols.
        """
        free, bound = self.free_symbols, self.bound_symbols
        captured = set()  # symbols that the sum would bind by mistake
        used = free | bound
        for key, val in var_map.items():
            if key in bound and key not in free:
                continue
            used |= _free_symbols(key) | _free_symbols(val)
            if _free_symbols(key) <= free:
                captured |= _free_symbols(val)
        renamed = {}
        for index_symbol in self.variables:
            new = var_map.get(index_symbol)
            if not isinstance(new, IdxSym) or new in used:
                new = index_symbol
                if new in captured:
                    while new in used:
                        new = new.incr_primed()
            if new != index_symbol:
                renamed[index_symbol] = new
                used.add(new)
        return renamed

    def make_disjunct_indices(self, *others):
        """Return a copy with modified indices to ensure disjunct indices with
        `others`.

        Each element in `others` may be an index range object (e.g.
        {class}`.IndexOverRange`) or a list of index range objects, or any
        expression, including a symbol. For an expression, this takes into
        account both the free and the bound index symbols ({class}`.IdxSym`).

        Each index symbol that matches an index symbol in `others` is primed
        until it matches neither an index symbol in `others` nor any other
        index symbol in the sum itself, whether free or bound.
        """
        other_index_symbols = set()
        for other in others:
            try:
                if isinstance(other, IndexRangeBase):
                    other_index_symbols.update(_range_index_symbols(other))
                elif hasattr(other, 'free_symbols'):
                    other_index_symbols.update(_all_index_symbols(other))
                else:
                    for r in other:
                        other_index_symbols.update(_range_index_symbols(r))
            except AttributeError:
                raise ValueError(
                    "Each element of others must be an instance of "
                    "IndexRangeBase, a list of IndexRangeBase instances, or "
                    "an expression with a `free_symbols` attribute."
                )
        used_index_symbols = other_index_symbols | _all_index_symbols(self)
        renamed = {}
        for r in self.ranges:
            if r.index_symbol in other_index_symbols:
                index_symbol = r.index_symbol
                while index_symbol in used_index_symbols:
                    index_symbol = index_symbol.incr_primed()
                used_index_symbols.add(index_symbol)
                renamed[r.index_symbol] = index_symbol
        return self._rename_indices(renamed) if len(renamed) > 0 else self

    def __mul__(self, other):
        if isinstance(other, IndexedSum):
            other = other.make_disjunct_indices(self)
            self = self.make_disjunct_indices(other)
            new_ranges = self.ranges + other.ranges
            return self.__class__.create(
                self.term * other.term, ranges=new_ranges
            )
        try:
            return super().__mul__(other)
        except AttributeError:
            return NotImplemented

    def __rmul__(self, other):
        if isinstance(other, IndexedSum):
            self = self.make_disjunct_indices(other)
            other = other.make_disjunct_indices(self)
            new_ranges = other.ranges + self.ranges
            return self.__class__.create(
                other.term * self.term, ranges=new_ranges
            )
        try:
            return super().__rmul__(other)
        except AttributeError:
            return NotImplemented


def _find_index(index, index_symbols):
    """List of the positions in `index_symbols` that `index` refers to.

    The `index` is an `IdxSym`, or the name of one or more of the symbols.
    """
    if isinstance(index, IdxSym):
        return [pos for (pos, s) in enumerate(index_symbols) if s == index]
    if not isinstance(index, str):
        raise TypeError(
            "The index %r must be an IdxSym or a string" % (index,)
        )
    name = index.rstrip("'")
    primed = len(index) - len(name)
    IdxSym(name)  # side-effect: raise ValueError for an invalid name
    return [
        pos
        for (pos, s) in enumerate(index_symbols)
        if (s.name, s.primed) == (name, primed)
    ]


def _range_index_symbols(index_range):
    """Set of the index symbol of `index_range`, and of all free index symbols
    in its values.
    """
    res = {s for s in index_range.free_symbols if isinstance(s, IdxSym)}
    res.add(index_range.index_symbol)
    return res


def _all_index_symbols(expr):
    """Set of all free and bound index symbols at any level of `expr`."""
    res = {s for s in expr.free_symbols if isinstance(s, IdxSym)}
    if isinstance(expr, Expression):
        res.update(s for s in expr.bound_symbols if isinstance(s, IdxSym))
        # For an IndexedSum, `bound_symbols` does not include the index symbols
        # of any sums inside of its term, hence the recursion
        for arg in (*expr.args, *expr.kwargs.values()):
            if isinstance(arg, Expression):
                res |= _all_index_symbols(arg)
    return res
