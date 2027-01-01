"""Base classes for indexed operations (sums and products)."""

from abc import ABCMeta

from ..pattern_matching import wc
from ..utils.indices import (
    IdxSym,
    IndexRangeBase,
    SymbolicLabelBase,
    yield_from_ranges,
)
from .abstract_algebra import Expression, Operation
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
        """Set of all free symbols, excluding the index symbols of the sum."""
        return set(
            [
                sym
                for sym in self.term.free_symbols
                if sym not in self.bound_symbols
            ]
        )

    @property
    def terms(self):
        """Iterator over the terms of the sum.

        Yield from the (possibly infinite) list of terms of the indexed sum, as
        if the sum was written out explicitly. Each yielded term is an instance
        of {class}`.Expression`.
        """
        from qalgebra.core.scalar_algebra import ScalarValue

        for mapping in yield_from_ranges(self.ranges):
            term = self.term.substitute(mapping)
            if isinstance(term, ScalarValue._val_types):
                term = ScalarValue.create(term)
            assert isinstance(term, Expression)
            yield term

    def __len__(self):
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
          the sum completely.
        - `max_terms`: Number of terms after which to truncate the sum. This is
          particularly useful for infinite sums. If not given, expand all terms
          of the sum. Cannot be combined with `indices`.
        - `kwargs`: Keyword arguments for recursive calls to `doit`, see
          {meth}`.Expression.doit`.

        The result is the zero element of the algebra if there are no terms,
        e.g. for a sum over an empty range.

        Raises:

        - {exc}`.InfiniteSumError`: if the sum has infinitely many terms, or
          too many terms to write out.
        - {exc}`ValueError`: if both `indices` and `max_terms` are given, or if
          `max_terms` is too large.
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
        if len(indices) == 0:
            return self
        ind_sym, *indices = indices
        if not isinstance(ind_sym, IdxSym):
            ind_sym = IdxSym(ind_sym)
        selected_range = None
        other_ranges = []
        for index_range in self.ranges:
            if index_range.index_symbol == ind_sym:
                selected_range = index_range
            else:
                other_ranges.append(index_range)
        if selected_range is None:
            return self
        res_term = None
        for i, mapping in enumerate(selected_range.iter()):
            res_summand = self.term.substitute(mapping)
            if res_term is None:
                res_term = res_summand
            else:
                res_term += res_summand
            if i > self._expand_limit:
                raise InfiniteSumError(
                    "Cannot expand %s: more than %s terms"
                    % (self, self._expand_limit)
                )
        if res_term is None:  # empty sum
            return self._zero
        if len(other_ranges) == 0:
            res = res_term
        else:
            res = self.__class__.create(res_term, ranges=other_ranges)
            res = res._doit_over_indices(indices=indices)
        return res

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
        new = self
        other_index_symbols = set()
        for other in others:
            try:
                if isinstance(other, IndexRangeBase):
                    other_index_symbols.add(other.index_symbol)
                elif hasattr(other, 'free_symbols'):
                    other_index_symbols.update(_all_index_symbols(other))
                else:
                    other_index_symbols.update([r.index_symbol for r in other])
            except AttributeError:
                raise ValueError(
                    "Each element of others must be an instance of "
                    "IndexRangeBase, a list of IndexRangeBase instances, or "
                    "an expression with a `free_symbols` attribute."
                )
        used_index_symbols = other_index_symbols | _all_index_symbols(self)
        for r in self.ranges:
            if r.index_symbol in other_index_symbols:
                index_symbol = r.index_symbol
                while index_symbol in used_index_symbols:
                    index_symbol = index_symbol.incr_primed()
                used_index_symbols.add(index_symbol)
                new = new._substitute(
                    {r.index_symbol: index_symbol}, safe=True
                )
        return new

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
