"""Symbolic indices, labels, and index ranges for indexed sums."""

import re
from abc import ABCMeta, abstractmethod

import attr
import sympy
from sympy import Piecewise
from sympy.core.cache import cacheit as sympy_cacheit

from ..core.exceptions import IndexValueError
from ._attrs import immutable_attribs

__all__ = [
    'IdxSym',
    'IntIndex',
    'FockIndex',
    'StrLabel',
    'FockLabel',
    'SpinIndex',
    'IndexOverList',
    'IndexOverRange',
    'IndexOverFockSpace',
]

__private__ = [
    'yield_from_ranges',
    'SymbolicLabelBase',
    'IndexRangeBase',
    'product',
]


# support routines


def _merge_dicts(*dicts):
    """Given any number of dicts, shallow copy and merge into a new dict."""
    result = {}
    for dictionary in dicts:
        result.update(dictionary)
    return result


def product(*generators, repeat=1):
    """Cartesian product that accepts generator functions.

    Unlike {func}`itertools.product`, this function does not convert the input
    iterables into tuples. Thus, it can handle large or infinite inputs. As a
    drawback, however, it only works with "restartable" iterables: something
    that {func}`iter` can repeatedly turn into an iterator, or a generator
    function (but not the generator iterator that is returned by that generator
    function).

    Arguments:

    - `generators`: Restartable iterables or generator functions
    - `repeat`: Number of times `generators` should be repeated

    Adapted from <https://stackoverflow.com/q/12093364/>.
    """
    if len(generators) == 0:
        yield ()
    else:
        generators = generators * repeat
        it = generators[0]
        for item in it() if callable(it) else iter(it):
            for items in product(*generators[1:]):
                yield (item,) + items


def yield_from_ranges(ranges):
    range_iters = []
    for index_range in ranges:
        assert callable(index_range.iter)
        # index_range.iter must be a generator (so that it's restartable),
        # *not* an iterator, which would be index_range.iter()
        range_iters.append(index_range.iter)
    for dicts in product(*range_iters):
        yield _merge_dicts(*dicts)


def _int_value(expr):
    """Convert the SymPy expression `expr` to an `int`.

    Raises a `ValueError` if `expr` is not an integer, or if it has no known
    value, e.g. because it contains a symbol. A floating point number may
    deviate from an integer by a rounding error.
    """
    try:
        if expr.is_integer:
            return int(expr)
        int_val = int(round(expr))
        is_int = abs(expr - int_val) <= 1e-10
    except TypeError:  # symbolic, complex, or infinite
        is_int = False
    if not is_int:
        raise ValueError("index must evaluate to an integer, not %s" % expr)
    return int_val


def _subs(expr, var_map):
    """Apply the substitutions in `var_map` to the SymPy object `expr`.

    Unlike in `expr.subs(var_map)`, the substitutions are simultaneous: no
    entry applies to the replacement in another entry. Any key in `var_map`
    that is not a SymPy object is ignored.
    """
    var_map = {
        k: v for (k, v) in var_map.items() if isinstance(k, sympy.Basic)
    }
    if not _has_chained_entries(var_map):
        return expr.subs(var_map)
    # The option `simultaneous=True` of `subs` gives wrong results for
    # derivatives, and fails for some types. We get the semantics of a normal
    # `subs` by going through a unique symbol for each key
    placeholders = {key: _placeholder(key) for key in var_map}
    return expr.subs(placeholders).subs(
        {placeholders[key]: val for (key, val) in var_map.items()}
    )


def _placeholder(key):
    """A unique symbol that can take the place of `key` in an expression"""
    if isinstance(key, sympy.Symbol):
        return sympy.Dummy(key.name, **key.assumptions0)
    dummy = sympy.Dummy(commutative=(key.is_commutative is not False))
    if isinstance(key, sympy.IndexedBase):
        return sympy.IndexedBase(dummy)
    elif key.is_Matrix:
        return sympy.MatrixSymbol(dummy, *key.shape)
    return dummy


def _has_chained_entries(var_map):
    """Whether any key in `var_map` might occur in the value for another key"""
    if len(var_map) < 2:
        return False
    for key in var_map:
        if len(key.free_symbols) == 0:  # e.g., a number
            return True
        for other_key, val in var_map.items():
            val_symbols = getattr(val, 'free_symbols', set())
            if key != other_key and not key.free_symbols.isdisjoint(
                val_symbols
            ):
                return True
    return False


class IdxSym(sympy.Symbol):
    """Index symbol in an indexed sum or product.

    Arguments:

    - `name`: The label (`str`) for the symbol. It must be a simple Latin or
      Greek letter, possibly with a subscript, e.g. `'i'`, `'mu'`, `'gamma_A'`.
    - `primed`: Number of prime marks (') associated with the symbol
    - `kwargs`: All further keyword arguments are SymPy assumptions about the
      symbol

    The symbol can be used in arbitrary algebraic (SymPy) expressions:

    ```python
    >>> sympy.sqrt(IdxSym('n') + 1)
    sqrt(n + 1)

    ```

    By default, the symbol is assumed to represent an integer. For an index
    that may also take other values, such as 1/2 or a complex number, remove
    that assumption with `integer=None`:

    ```python
    >>> IdxSym('i').is_integer
    True
    >>> IdxSym('i', integer=None).is_integer is None
    True

    ```

    Expressions with the symbol are simplified according to its assumptions.
    For example, the complex conjugate of an integer is the integer itself:

    ```python
    >>> sympy.conjugate(IdxSym('i'))
    i
    >>> sympy.conjugate(IdxSym('i', integer=None))
    conjugate(i)

    ```

    Thus, all values of the index must be compatible with the assumptions, see
    {class}`.IndexOverList`. In particular, `integer=False` declares that the
    index is never an integer. It is wrong for an index that takes both integer
    and other values.

    You may also declare the symbol as positive:

    ```python
    >>> IdxSym('i').is_positive
    >>> IdxSym('i', positive=True).is_positive
    True

    ```

    The `primed` parameter is used to automatically create distinguishable
    indices in products of sums, or more generally if the same index occurs in
    an expression with potentially different values:

    ```python
    >>> ascii(IdxSym('i', primed=2))
    "i''"
    >>> IdxSym('i') == IdxSym('i', primed=1)
    False

    ```

    It should not be used when creating indices "by hand".

    Raises:

    - {exc}`ValueError`: if `name` is not a simple symbol label, or if
      `primed < 0`
    - {exc}`TypeError`: if `name` is not a string
    """

    is_finite = True
    is_Symbol = True
    is_symbol = True
    is_Atom = True
    _diff_wrt = True

    _rx_name = re.compile('^[A-Za-z]+(_[A-Za-z0-9().,+-]+)?$')

    def __new_stage2__(cls, name, primed=0, **kwargs):
        # remove: start, stop, points
        if not cls._rx_name.match(name):
            raise ValueError(
                "name '%s' does not match pattern '%s'"
                % (name, cls._rx_name.pattern)
            )
        primed = int(primed)
        if not primed >= 0:
            raise ValueError("`primed` must be an integer >= 0")
        if 'integer' not in kwargs:
            kwargs['integer'] = True
        obj = super().__xnew__(cls, name, **kwargs)
        obj.params = (primed,)
        obj._primed = primed
        return obj

    def __new__(cls, name, *, primed=0, **kwargs):
        obj = cls.__xnew_cached_(cls, name, primed, **kwargs)
        return obj

    __xnew__ = staticmethod(__new_stage2__)
    __xnew_cached_ = staticmethod(sympy_cacheit(__new_stage2__))

    def _hashable_content(self):
        return (sympy.Symbol._hashable_content(self), self.params)

    @sympy_cacheit
    def sort_key(self, order=None):
        """Key for the canonical order of SymPy expressions.

        Extends the key of a {class}`~sympy.core.symbol.Symbol` so that indices
        with the same name are ordered by the number of prime marks.
        """
        cls_key, (n, args), exp_key, coeff = super().sort_key(order)
        return cls_key, (n, args + (self._primed,)), exp_key, coeff

    def __getnewargs_ex__(self):
        # SymPy uses this for copying and pickling
        args, kwargs = super().__getnewargs_ex__()
        return args, {**kwargs, 'primed': self._primed}

    @property
    def primed(self):
        """Number of prime marks associated with the symbol."""
        return self._primed

    def incr_primed(self, incr=1):
        """Return a copy of the index with `primed` incremented by `incr`."""
        return self.__class__(
            self.name,
            primed=self._primed + incr,
            **self._assumptions_orig,
        )

    @property
    def prime(self):
        """Copy of the index with one additional prime mark.

        This is equivalent to {meth}`.IdxSym.incr_primed` with `incr=1`.
        """
        return self.incr_primed(incr=1)

    def _sympystr(self, printer, *args):
        return printer._print_Symbol(self) + "'" * self.primed

    def _sympyrepr(self, printer, *args):
        res = printer._print_Symbol(self)
        if self.primed > 0:
            res = res[:-1] + ", primed=%d)" % self.primed
        return res

    def _pretty(self, printer, *args):
        res = printer._print_Symbol(self)
        return res.__class__(
            res.s + "'" * self.primed, res.baseline, res.binding
        )

    def _latex(self, printer, *args):
        res = printer._print_Symbol(self)
        if self.primed > 0:
            res = r'{%s^{%s}}' % (res, r'\prime' * self.primed)
        return res


# Classes for symbolic labels


@immutable_attribs
class SymbolicLabelBase(metaclass=ABCMeta):
    """Base class for symbolic labels.

    A symbolic label is a SymPy expression that contains one or more
    {class}`.IdxSym`, and can be rendered into an integer or string label by
    substituting integer values for each {class}`.IdxSym`.

    See {class}`.IntIndex` for an example.
    """

    expr = attr.ib()

    @expr.validator
    def _validate_expr(self, attribute, value):
        if not isinstance(value, sympy.Basic):
            raise ValueError("expr must be a sympy formula")
        if not self._has_idx_syms(value):
            raise ValueError("expr must contain at least one IdxSym")

    @staticmethod
    def _has_idx_syms(expr):
        return any([isinstance(sym, IdxSym) for sym in expr.free_symbols])

    @abstractmethod
    def _render(self, expr):
        """Render `expr` into a label.

        It can be assumed that `expr` does not contain any {class}`.IdxSym`.
        """
        pass

    def _substitute_expr(self, var_map):
        """Apply `var_map` to `expr`, and check the type of the result."""
        from qalgebra.core.abstract_algebra import substitute

        new_expr = substitute(self.expr, var_map)
        if not isinstance(new_expr, sympy.Basic):
            raise ValueError(
                "Cannot substitute in the label %s: the result %s is not a "
                "SymPy expression" % (self.expr, new_expr)
            )
        return new_expr

    def substitute(self, var_map):
        """Substitute in the expression describing the label.

        If the result of the substitution no longer contains any
        {class}`.IdxSym`, this returns a "rendered" label.

        Raises:

        - {exc}`ValueError`: if the result is not a valid label, e.g. because
          the replacement for a symbol in the label is a {class}`.BraKet`.
        """
        new_expr = self._substitute_expr(var_map)
        if self._has_idx_syms(new_expr):
            return self.__class__(expr=new_expr)
        else:
            return self._render(new_expr)

    @property
    def free_symbols(self):
        """Free symbols in the expression describing the label."""
        return self.expr.free_symbols


class IntIndex(SymbolicLabelBase):
    """A symbolic label that evaluates to an integer.

    Arguments:

    - `expr`: SymPy expression for the label. It must contain at least one
      {class}`.IdxSym`.

    The label can be rendered via its `substitute` method:

    ```python
    >>> i, j = symbols('i, j', cls=IdxSym)
    >>> idx = IntIndex(i+j)
    >>> idx.substitute({i: 1, j:1})
    2

    ```

    An "incomplete" substitution (anything that still leaves a {class}`.IdxSym`
    in the label expression) will result in another {class}`.IntIndex`
    instance:

    ```python
    >>> idx.substitute({i: 1})
    IntIndex(Add(IdxSym('j', integer=True), Integer(1)))

    ```

    Rendering an expression that does not evaluate to an integer results in a
    {exc}`ValueError`. This includes any expression with a symbol that is not
    an {class}`.IdxSym`, as its value is unknown.
    """

    def __mul__(self, other):
        return other * self.expr

    def __add__(self, other):
        return self.expr + other

    def _render(self, expr):
        return _int_value(expr)


class FockIndex(IntIndex):
    """Symbolic index labeling a basis state in a {class}`.LocalSpace`.

    Arguments:

    - `expr`: SymPy expression for the index. It must contain at least one
      {class}`.IdxSym`.

    Rendering an expression that does not evaluate to an integer results in a
    {exc}`ValueError`. This includes any expression with a symbol that is not
    an {class}`.IdxSym`, as its value is unknown.
    """

    @property
    def fock_index(self):
        """Expression for the integer index of the basis state."""
        return self.expr


class StrLabel(SymbolicLabelBase):
    """Symbolic label that evaluates to a string.

    Arguments:

    - `expr`: SymPy expression for the label. It must contain at least one
      {class}`.IdxSym`.

    For example:

    ```python
    >>> i = symbols('i', cls=IdxSym)
    >>> A = symbols('A', cls=sympy.IndexedBase)
    >>> lbl = StrLabel(A[i])
    >>> lbl.substitute({i: 1})
    'A_1'

    ```
    """

    def _render(self, expr):
        from qalgebra.printing.sympy import SympyStrPrinter

        return SympyStrPrinter().doprint(expr)


@immutable_attribs
class FockLabel(StrLabel):
    """Symbolic label that evaluates to the label of a basis state.

    Arguments:

    - `expr`: SymPy expression for the index of the basis state. It must
      contain at least one {class}`.IdxSym`.
    - `hs`: The {class}`.LocalSpace` in which the basis state is defined

    This evaluates first to an index, and then to the label for the basis state
    of the Hilbert space for that index:

    ```python
    >>> hs = LocalSpace('tls', basis=('g', 'e'))
    >>> i = symbols('i', cls=IdxSym)
    >>> lbl = FockLabel(i, hs=hs)
    >>> lbl.substitute({i: 0})
    'g'

    ```

    An index for which there is no state in `hs` results in an
    {exc}`IndexError`. Rendering an expression that does not evaluate to an
    integer results in a {exc}`ValueError`, as for {class}`.FockIndex`.
    """

    hs = attr.ib()

    def _render(self, expr):
        i = _int_value(expr)
        labels = self.hs.basis_labels
        if not 0 <= i < len(labels):
            raise IndexError(
                "index %d out of range for basis %s" % (i, labels)
            )
        return labels[i]

    @property
    def fock_index(self):
        """Expression for the integer index of the basis state."""
        return self.expr

    def substitute(self, var_map):
        """Substitute in the expression describing the label.

        If the result of the substitution no longer contains any
        {class}`.IdxSym`, this returns a "rendered" label.
        """
        new_expr = self._substitute_expr(var_map)
        new_hs = self.hs.substitute(var_map)
        if self._has_idx_syms(new_expr):
            return self.__class__(expr=new_expr, hs=new_hs)
        else:
            return attr.evolve(self, hs=new_hs)._render(new_expr)


@immutable_attribs
class SpinIndex(StrLabel):
    """Symbolic label for a spin degree of freedom.

    Arguments:

    - `expr`: SymPy expression for the spin quantum number. It must contain at
      least one {class}`.IdxSym`.
    - `hs`: The {class}`.SpinSpace` in which the basis state is defined

    This evaluates to the label of the basis state with the given spin quantum
    number. Unless `hs` has a custom `basis`, the label is a string
    representation of an integer or half-integer. For values of, e.g., 1, -1,
    1/2, -1/2, the resulting string is `"+1"`, `"-1"`, `"+1/2"`, `"-1/2"`,
    respectively:

    ```python
    >>> i = symbols('i', cls=IdxSym)
    >>> hs = SpinSpace('s', spin='1/2')
    >>> lbl = SpinIndex(i/2, hs)
    >>> lbl.substitute({i: 1})
    '+1/2'
    >>> hs_custom = SpinSpace('s', spin='1/2', basis=('down', 'up'))
    >>> SpinIndex(i/2, hs_custom).substitute({i: 1})
    'up'

    ```

    A quantum number for which there is no state in `hs` always results in the
    string representation of the number. Rendering an expression that does not
    evaluate to an integer or half-integer results in a {exc}`ValueError`. This
    includes any expression with a symbol that is not an {class}`.IdxSym`, as
    its value is unknown.
    """

    hs = attr.ib()

    @hs.validator
    def _validate_hs(self, attribute, value):
        from qalgebra.library.spin_algebra import SpinSpace

        if not isinstance(value, SpinSpace):
            raise ValueError("hs must be a SpinSpace instance")

    def _render(self, expr):
        label = self._static_render(expr)  # also checks `expr`
        index = expr + self.hs.spin
        if index.is_integer and 0 <= index < self.hs.dimension:
            label = self.hs.basis_labels[int(index)]
        return label

    @staticmethod
    def _static_render(expr):
        # A symbol may be declared as an integer, but its value is unknown
        if expr.is_number and expr.is_integer:
            int_val = int(expr)
            if int_val > 0:
                return "+" + str(int_val)
            else:
                return str(int_val)
        else:  # half-integer
            numer, denom = expr.as_numer_denom()
            if not (expr.is_number and numer.is_integer and denom == 2):
                raise ValueError(
                    "SpinIndex must evaluate to an integer or "
                    "half-integer, not %s" % str(expr)
                )
            if numer > 0:
                return "+%d/%d" % (int(numer), int(denom))
            else:
                return "%d/%d" % (int(numer), int(denom))

    @property
    def fock_index(self):
        """Expression for the (zero-based) integer index of the basis state."""
        return self.expr + self.hs.spin

    def substitute(self, var_map):
        """Substitute in the expression describing the label.

        If the result of the substitution no longer contains any
        {class}`.IdxSym`, this returns a "rendered" label.
        """
        new_expr = self._substitute_expr(var_map)
        new_hs = self.hs.substitute(var_map)
        if self._has_idx_syms(new_expr):
            return self.__class__(expr=new_expr, hs=new_hs)
        else:
            return attr.evolve(self, hs=new_hs)._render(new_expr)


# Index Ranges


def _check_index_value(index_symbol, val):
    """Check that `val` does not contradict the assumptions of `index_symbol`.

    Raises an `IndexValueError` if it does. Values that are not SymPy objects,
    such as string labels, are not checked.
    """
    try:
        num = sympy.sympify(val, strict=True)
    except sympy.SympifyError:
        return
    assumptions = index_symbol._assumptions_orig
    wrong = []
    for name, expected in assumptions.items():
        actual = getattr(num, 'is_' + name, None)
        if name == 'integer' and isinstance(num, sympy.Float):
            # as in `_int_value`, allow for a rounding error
            actual = bool(abs(num - round(num)) <= 1e-10)
        if None not in (expected, actual) and actual != expected:
            wrong.append(name)
    if len(wrong) > 0:

        def _format(kwargs):
            return ", ".join("%s=%s" % item for item in sorted(kwargs.items()))

        msg = (
            "The value %s of the index %s contradicts its declaration with "
            "%s. Declare the index as IdxSym('%s', %s)"
            % (
                val,
                index_symbol,
                _format({name: assumptions[name] for name in wrong}),
                index_symbol.name,
                _format({**assumptions, **dict.fromkeys(wrong)}),
            )
        )
        raise IndexValueError(msg)


@immutable_attribs
class IndexRangeBase(metaclass=ABCMeta):
    """Base class for index ranges.

    Index ranges occur in indexed sums or products.
    """

    index_symbol = attr.ib(validator=attr.validators.instance_of(IdxSym))

    @abstractmethod
    def iter(self):
        # this should *not* be a property: for `product`, we need to pass a
        # generator function, i.e. IndexRangeBase.iter, not
        # IndexRangeBase.iter()
        raise NotImplementedError()

    @abstractmethod
    def __len__(self):
        raise NotImplementedError()

    @abstractmethod
    def __contains__(self, val):
        raise NotImplementedError()

    @abstractmethod
    def substitute(self, var_map):
        raise NotImplementedError()

    @property
    def free_symbols(self):
        """Set of all free symbols in the specification of the range."""
        return set()

    def _substitute_index_symbol(self, var_map):
        # The index symbol is bound: it can be renamed, but it can't have a
        # value
        new = var_map.get(self.index_symbol)
        return new if isinstance(new, IdxSym) else self.index_symbol

    def _substitute_values(self, var_map):
        """Like `substitute`, but always keep the index symbol."""
        return attr.evolve(
            self.substitute(var_map), index_symbol=self.index_symbol
        )

    @abstractmethod
    def piecewise_one(self, expr):
        """Value of 1 for all index values in the range, 0 otherwise.

        A {class}`~sympy.functions.elementary.piecewise.Piecewise` object that
        is 1 for any value of `expr` in the range of possible index values, and
        0 otherwise.
        """
        raise NotImplementedError()


@immutable_attribs
class IndexOverList(IndexRangeBase):
    """Index over a list of explicit values.

    Arguments:

    - `index_symbol`: The {class}`.IdxSym` iterating over the values
    - `values`: List of values for the index

    The values must be compatible with the assumptions of the index symbol. By
    default, an {class}`.IdxSym` is an integer, and values such as 1/2 or the
    imaginary unit raise an exception. For such values, declare the index with
    `integer=None`:

    ```python
    >>> i = IdxSym('i', integer=None)
    >>> r = IndexOverList(i, (sympy.Rational(1, 2), sympy.I, 2))

    ```

    A floating point number with an integer value, such as `2.0`, counts as an
    integer. A symbol `x` without any assumptions is allowed for any index, and
    is taken to fulfill the assumptions of the index. That is, `x` counts as an
    integer if the index is an integer. Substituting `x` with a value that is
    known not to be an integer raises the same exception.

    Raises:

    - {exc}`.IndexValueError`: if any of the `values` is known to contradict
      the assumptions of `index_symbol`. This is a {exc}`ValueError`.
    """

    values = attr.ib(converter=tuple)

    @values.validator
    def _validate_values(self, attribute, values):
        for val in values:
            _check_index_value(self.index_symbol, val)

    @property
    def free_symbols(self):
        """Set of all free symbols in the values for the index."""
        return set().union(
            *[getattr(val, 'free_symbols', set()) for val in self.values]
        )

    def iter(self):
        """Iterate over dicts that map the index symbol to each value."""
        for val in self.values:
            yield {self.index_symbol: val}

    def __len__(self):
        return len(self.values)

    def __contains__(self, val):
        return val in self.values

    def substitute(self, var_map):
        """Substitute the index symbol, and in any elements of the list of
        values.

        Returns a new {class}`.IndexOverList`.
        """
        from qalgebra.core.abstract_algebra import substitute

        new_index_symbol = self._substitute_index_symbol(var_map)
        new_values = substitute(self.values, var_map)
        return self.__class__(index_symbol=new_index_symbol, values=new_values)

    def _substitute_values(self, var_map):
        from qalgebra.core.abstract_algebra import substitute

        return attr.evolve(self, values=substitute(self.values, var_map))

    def piecewise_one(self, expr):
        """Value of 1 if `expr` is one of the values in the list, 0 otherwise.

        Returns a {class}`~sympy.functions.elementary.piecewise.Piecewise`
        object.
        """
        return Piecewise(
            (1, sympy.FiniteSet(*self.values).contains(expr)), (0, True)
        )


@immutable_attribs
class IndexOverRange(IndexRangeBase):
    """Index over the inclusive range between two integers.

    Arguments:

    - `index_symbol`: The {class}`.IdxSym` iterating over the range
    - `start_from`: Starting value (`int`) for the index
    - `to`: End value (`int`) of the index
    - `step`: Non-zero step width (`int`) by which the index increases, or
      decreases if negative

    Raises:

    - {exc}`ValueError`: if `step` is zero
    """

    start_from = attr.ib(validator=attr.validators.instance_of(int))
    to = attr.ib(validator=attr.validators.instance_of(int))
    step = attr.ib(validator=attr.validators.instance_of(int), default=1)

    @step.validator
    def _validate_step(self, attribute, value):
        if value == 0:
            raise ValueError("step must not be zero")

    def iter(self):
        """Iterate over dicts that map the index symbol to each value."""
        for ind in self.range:
            yield {self.index_symbol: ind}

    @property
    def range(self):
        """The {class}`range` of index values, including the end value `to`."""
        return range(
            self.start_from,
            (self.to + 1) if self.step >= 0 else (self.to - 1),
            self.step,
        )

    def __len__(self):
        return len(self.range)

    def __contains__(self, val):
        return val in self.range

    def substitute(self, var_map):
        """Substitute the index symbol.

        Returns a new {class}`.IndexOverRange` with the same limits.
        """
        new_index_symbol = self._substitute_index_symbol(var_map)
        return self.__class__(
            index_symbol=new_index_symbol,
            start_from=self.start_from,
            to=self.to,
            step=self.step,
        )

    def piecewise_one(self, expr):
        """Value of 1 if `expr` is one of the values in the range, 0 otherwise.

        Returns a {class}`~sympy.functions.elementary.piecewise.Piecewise`
        object.
        """
        return Piecewise(
            (1, sympy.FiniteSet(*list(self.range)).contains(expr)), (0, True)
        )


@immutable_attribs
class IndexOverFockSpace(IndexRangeBase):
    """Index range over the integer indices of a {class}`.LocalSpace` basis.

    Arguments:

    - `index_symbol`: The {class}`.IdxSym` iterating over the range
    - `hs`: The {class}`.LocalSpace` over whose basis to iterate. If its
      dimension is not set, the range is infinite.
    """

    hs = attr.ib()
    # TODO: assert that hs is indeed a LocalSpace

    @property
    def free_symbols(self):
        """Set of all free symbols in the label of the Hilbert space."""
        return set(getattr(self.hs, 'free_symbols', set()))

    def iter(self):
        """Iterate over dicts that map the index symbol to each basis index."""
        if self.hs._dimension is None:
            i = 0
            while True:
                yield {self.index_symbol: i}
                i += 1
        else:
            for ind in range(self.hs.dimension):
                yield {self.index_symbol: ind}

    def __len__(self):
        if self.hs._dimension is None:
            raise TypeError(
                "The range of %s over the basis of %s is infinite: the "
                "Hilbert space has no dimension" % (self.index_symbol, self.hs)
            )
        return self.hs._dimension

    def __contains__(self, val):
        if self.hs._dimension is None:
            in_bounds = val >= 0
        else:
            in_bounds = 0 <= val < self.hs.dimension
        return bool(in_bounds and val % 1 == 0)

    def substitute(self, var_map):
        """Substitute the index symbol, and the Hilbert space or any symbols in
        its label.

        Returns a new {class}`.IndexOverFockSpace`.
        """
        from qalgebra.core.abstract_algebra import substitute

        new_index_symbol = self._substitute_index_symbol(var_map)
        new_hs = substitute(self.hs, var_map)
        return self.__class__(index_symbol=new_index_symbol, hs=new_hs)

    def piecewise_one(self, expr):
        """Value of 1 if `expr` is an index in the Fock space, 0 otherwise.

        Returns a {class}`~sympy.functions.elementary.piecewise.Piecewise`
        object.
        """
        if self.hs._dimension is None:
            to_val = sympy.oo
        else:
            to_val = self.hs.dimension - 1
        in_bounds = sympy.Interval(0, to_val).as_relational(expr)
        # The second condition is trivial if `expr` is known to be an integer
        is_integer = sympy.Eq(sympy.Mod(expr, 1), 0)
        return Piecewise((1, sympy.And(in_bounds, is_integer)), (0, True))
