"""Base classes for all expressions and operations.

This module provides the foundation for the symbolic algebra of quantum
objects. All symbolic objects are an instance of {class}`.Expression`.
Algebraic combinations of atomic expressions are instances of
{class}`.Operation`. In this way, any symbolic expression is a tree of
operations, with the children of each node defined through the
{attr}`.Operation.operands` attribute, and the leaves being atomic expressions.

See {ref}`abstract_algebra` for design details and usage.
"""

import inspect
import logging
import math
import textwrap
from abc import ABCMeta, abstractmethod
from collections import OrderedDict
from math import prod

import numpy as np
from sympy import Basic as SympyBasic
from sympy import Dummy, E
from sympy import MatrixBase as SympyMatrixBase
from sympy import conjugate, exp, im, re

from ..pattern_matching import ProtoExpr
from ..utils.containers import nested_tuple
from ..utils.indices import _subs
from ..utils.singleton import Singleton
from .exceptions import CannotSimplify

__all__ = ['Expression', 'Operation', 'substitute']

# anything not in __all__ must be in __private__
__private__ = ['type_signature']

LEVEL = 0  # for debugging create method

LOG = False  # emit debug logging messages?
LOG_NO_MATCH = False  # also log non-matching rules? (very verbose!)
# Note: you may manually set the above variables to True for debugging. Some
# tests (e.g. the tests for the algebraic rules) will also automatically
# activate this logging functionality, as they rely on inspecting the debug
# messages from object creation.


class Expression(metaclass=ABCMeta):
    """Base class for all QAlgebra expressions.

    Expressions should generally be instantiated using the
    {meth}`.Expression.create` class method, which takes into account the
    algebraic properties of the expression and applies simplifications. It also
    uses memoization to cache all known (sub-)expressions. This is possible
    because expressions are intended to be immutable. Any changes to an
    expression should be made through e.g. {meth}`.Expression.substitute` or
    {meth}`.Expression.apply_rule`, which return a new modified expression.

    Every expression has a well-defined list of positional and keyword
    arguments that uniquely determine the expression and that may be accessed
    through the {attr}`.Expression.args` and {attr}`.Expression.kwargs`
    properties. That is,

    ```python
    expr.__class__(*expr.args, **expr.kwargs)
    ```

    returns an object identical to `expr`. An expression is copied or pickled
    in the same way, so that the result is equal to the original.
    """

    # Note: all subclasses of Expression that override `__init__` or `create`
    # *must* call the corresponding superclass method *at the end*. Otherwise,
    # caching will not work correctly

    simplifications = []
    """List of callable simplifications that {meth}`.Expression.create` uses to
    process its positional and keyword arguments.

    Each callable must take three parameters (the class, the list `args` of
    positional arguments given to {meth}`.Expression.create`, and a dictionary
    `kwargs` of keyword arguments given to {meth}`.Expression.create`) and
    return either a tuple of new `args` and `kwargs` (which are then handed to
    the next callable), or an {class}`.Expression` (which is directly returned
    as the result of the call to {meth}`.Expression.create`). The built-in
    simplification callables are in `qalgebra.core.algebraic_properties`.
    """

    # we cache all instances of Expressions for fast construction
    _instances = {}
    instance_caching = True
    """Flag to indicate whether {meth}`.Expression.create` should cache
    instances.

    If True, repeated calls to {meth}`.Expression.create` with the same
    arguments return instantly, instead of re-evaluating all simplifications
    and rules.
    """

    # eventually, we should ensure that the create method is idempotent, i.e.
    # expr.create(*expr.args, **expr.kwargs) == expr(*expr.args, **expr.kwargs)
    _create_idempotent = False

    # At this point, match_replace_binary does not yet guarantee this

    _type_signature = None  # set by the `type_signature` function

    def __init__(self, *args, **kwargs):
        self._hash = None
        self._free_symbols = None
        self._bound_symbols = None
        self._all_symbols = None
        self._instance_key = self._get_instance_key(args, kwargs)

    @classmethod
    def create(cls, *args, **kwargs):
        """Instantiate while applying automatic simplifications.

        Instead of directly instantiating `cls`, it is recommended to use
        {meth}`.Expression.create`, which applies simplifications to the
        positional and keyword arguments according to the `simplifications`
        class attribute, and returns an appropriate object (which may or may
        not be an instance of the original `cls`).

        Two simplifications of particular importance are `match_replace` and
        `match_replace_binary`, which apply rule-based simplifications.

        The {func}`.temporary_rules` context manager may be used to allow
        temporary modification of the automatic simplifications that
        {meth}`.Expression.create` uses, in particular the rules for
        `match_replace` and `match_replace_binary`. Inside the managed context,
        the `simplifications` class attribute may be modified, and rules can be
        managed with {meth}`.Expression.add_rule` and
        {meth}`.Expression.del_rules`.
        """
        global LEVEL
        if LOG:
            logger = logging.getLogger('QAlgebra.create')
            logger.debug(
                "%s%s.create(*args, **kwargs); args = %s, kwargs = %s",
                ("  " * LEVEL),
                cls.__name__,
                args,
                kwargs,
            )
            LEVEL += 1
        key = cls._get_cache_key(args, kwargs)
        try:
            if cls.instance_caching:
                instance = cls._instances[key]
                if LOG:
                    LEVEL -= 1
                    logger.debug("%s(cached)-> %s", ("  " * LEVEL), instance)
                return instance
        except KeyError:
            pass
        for i, simplification in enumerate(cls.simplifications):
            if LOG:
                try:
                    simpl_name = simplification.__name__
                except AttributeError:
                    simpl_name = "simpl%d" % i
            simplified = simplification(cls, args, kwargs)
            try:
                args, kwargs = simplified
                if LOG:
                    logger.debug(
                        "%s(%s)-> args = %s, kwargs = %s",
                        ("  " * LEVEL),
                        simpl_name,
                        args,
                        kwargs,
                    )
            except (TypeError, ValueError):
                # We assume that if the simplification didn't return a tuple,
                # the result is a fully instantiated object
                if cls.instance_caching:
                    cls._instances[key] = simplified
                if cls._create_idempotent and cls.instance_caching:
                    try:
                        key2 = simplified._get_cache_key(
                            simplified.args, simplified.kwargs
                        )
                        if key2 != key:
                            cls._instances[key2] = simplified  # simplified key
                    except AttributeError:
                        #  simplified might e.g. be a scalar and not have
                        #  _get_cache_key
                        pass
                if LOG:
                    LEVEL -= 1
                    logger.debug(
                        "%s(%s)-> %s", ("  " * LEVEL), simpl_name, simplified
                    )
                return simplified
        if len(kwargs) > 0:
            cls._has_kwargs = True
        instance = cls(*args, **kwargs)
        if cls.instance_caching:
            cls._instances[key] = instance
        if cls._create_idempotent and cls.instance_caching:
            key2 = cls._get_cache_key(args, kwargs)
            if key2 != key:
                cls._instances[key2] = instance  # instantiated key
        if LOG:
            LEVEL -= 1
            logger.debug("%s -> %s", ("  " * LEVEL), instance)
        return instance

    @classmethod
    def _get_instance_key(cls, args, kwargs):
        """Calculate a unique "key" (as a tuple) for the given args and kwargs.

        The key is the basis of the hash of an expression. Every expression
        stores this key in the `_instance_key` attribute.

        Two expressions for which `expr._instance_key` is the same are equal by
        definition. They may still contain different types of numbers, see
        `_get_cache_key`.
        """
        return (cls,) + nested_tuple(args) + nested_tuple(kwargs)

    @classmethod
    def _get_cache_key(cls, args, kwargs):
        """Calculate the key for the internal caching of instances.

        Numbers of different types may be equal (`3 == 3.0`), but still give
        different results in a calculation (`Integer(3) / 2 != 3.0 / 2`). Thus,
        this combines the key from `_get_instance_key` with the types of
        everything that it contains.
        """
        key = cls._get_instance_key(args, kwargs)
        return key, type_signature(key[1:])

    @classmethod
    def _rules_attr(cls):
        """Return the name of the attribute with rules for `create`."""
        from qalgebra.core.algebraic_properties import (
            match_replace,
            match_replace_binary,
        )

        if match_replace in cls.simplifications:
            return '_rules'
        elif match_replace_binary in cls.simplifications:
            return '_binary_rules'
        else:
            raise TypeError(
                "class %s does not have match_replace or "
                "match_replace_binary in its simplifications" % cls.__name__
            )

    @classmethod
    def add_rule(cls, name, pattern, replacement, attr=None):
        """Add an algebraic rule for {meth}`.Expression.create` to the class.

        Arguments:

        - `name`: Name of the rule, as a string. This is used for debug logging
          to allow an analysis of which rules were applied when creating an
          expression. The `name` can be arbitrary, but it must be unique.
          Built-in rules have names `'Rxxx'` where `x` is a digit.
        - `pattern`: A {class}`.Pattern` constructed by {func}`.pattern_head`
          to match a `ProtoExpr`.
        - `replacement`: A callable that takes the wildcard names defined in
          `pattern` as keyword arguments and returns an evaluated expression.
        - `attr`: Name of the class attribute to which to add the rule. If
          None, one of `'_rules'`, `'_binary_rules'` is automatically chosen.

        Raises:

        - {exc}`TypeError`: if `name` is not a string, if `pattern` is not a
          {class}`.Pattern` instance, or if `attr` is None and the class does
          not use rules.
        - {exc}`ValueError`: if `pattern` is not set up to match a `ProtoExpr`;
          if there is already a rule with the same `name`; or if `replacement`
          is not a callable or does not take exactly the wildcard names in
          `pattern` as arguments.
        - {exc}`AttributeError`: if `attr` is not an attribute of the class.

        The "automatic" rules added by this method are applied *before*
        expressions are instantiated (against a corresponding `ProtoExpr`). In
        contrast, {meth}`.Expression.apply_rules` and
        {meth}`.Expression.apply_rule` are applied to fully instantiated
        objects.

        The {func}`.temporary_rules` context manager may be used to create a
        context in which rules may be defined locally.
        """
        from qalgebra.utils.check_rules import check_rules_dict

        if attr is None:
            attr = cls._rules_attr()
        if name in getattr(cls, attr):
            raise ValueError("Duplicate key '%s': rule already exists" % name)
        getattr(cls, attr).update(
            check_rules_dict([(name, (pattern, replacement))])
        )

    @classmethod
    def show_rules(cls, *names, attr=None):
        """Print algebraic rules used by {meth}`.Expression.create`.

        Print a summary of the algebraic rules with the given names, or all
        rules if no names are given.

        Arguments:

        - `names`: Names of the rules to show.
        - `attr`: Name of the class attribute from which to get the rules, see
          {meth}`.Expression.add_rule`.

        Raises:

        - {exc}`AttributeError`: if `attr` is not an attribute of the class.
        """
        from qalgebra.printing import srepr

        try:
            if attr is None:
                attr = cls._rules_attr()
            rules = getattr(cls, attr)
        except TypeError:
            rules = {}
        for name, rule in rules.items():
            if len(names) > 0 and name not in names:
                continue
            pat, repl = rule
            print(name)
            print("    PATTERN:")
            print(
                textwrap.indent(
                    textwrap.dedent(srepr(pat, indented=True)), prefix=" " * 8
                )
            )
            print("    REPLACEMENT:")
            print(
                textwrap.indent(
                    textwrap.dedent(inspect.getsource(repl).rstrip()),
                    prefix=" " * 8,
                )
            )

    @classmethod
    def del_rules(cls, *names, attr=None):
        """Delete algebraic rules used by {meth}`.Expression.create`.

        Remove the rules with the given `names`, or all rules if no names are
        given.

        Arguments:

        - `names`: Names of the rules to delete.
        - `attr`: Name of the class attribute from which to delete the rules,
          see {meth}`.Expression.add_rule`.

        Raises:

        - {exc}`KeyError`: if any rule in `names` does not exist.
        - {exc}`TypeError`: if `attr` is None and the class does not use rules.
        - {exc}`AttributeError`: if `attr` is not an attribute of the class.
        """
        if attr is None:
            attr = cls._rules_attr()
        if len(names) == 0:
            getattr(cls, attr)  # raise AttributeError if wrong attr
            setattr(cls, attr, OrderedDict())
        else:
            for name in names:
                del getattr(cls, attr)[name]

    @classmethod
    def rules(cls, attr=None):
        """Return an iterable of the rule names used by
        {meth}`.Expression.create`.

        The iterable is empty if the class does not use rules.

        Arguments:

        - `attr`: Name of the class attribute from which to get the names. If
          None, one of `'_rules'`, `'_binary_rules'` is automatically chosen.

        Raises:

        - {exc}`AttributeError`: if `attr` is not an attribute of the class.
        """
        try:
            if attr is None:
                attr = cls._rules_attr()
            return getattr(cls, attr).keys()
        except TypeError:
            return ()

    @property
    @abstractmethod
    def args(self):
        """The tuple of positional arguments for the instantiation of the
        expression.
        """
        raise NotImplementedError(self.__class__.__name__)

    @property
    def kwargs(self):
        """The dictionary of keyword-only arguments for the instantiation of
        the expression.
        """
        # Subclasses must override this property if and only if they define
        # keyword-only arguments in their __init__ method
        if hasattr(self, '_has_kwargs') and self._has_kwargs:
            raise NotImplementedError(
                "Class %s does not provide a kwargs property"
                % str(self.__class__.__name__)
            )
        return {}

    @property
    def minimal_kwargs(self):
        """A "minimal" dictionary of keyword-only arguments, i.e., a subset of
        `kwargs` that may exclude default options.
        """
        return self.kwargs

    def __eq__(self, other):
        try:
            return (self is other) or (
                self._instance_key == other._instance_key
            )
        except AttributeError:
            return False

    def __hash__(self):
        if self._hash is None:
            self._hash = hash(self._instance_key)
        return self._hash

    def __reduce__(self):
        # The stored hash and type signature are only valid in this process
        return _instantiate, (self.__class__, self.args, self.kwargs)

    def __repr__(self):
        # This method will be replaced by init_printing()
        from qalgebra.printing import init_printing

        init_printing()
        return repr(self)

    def __str__(self):
        # This method will be replaced by init_printing()
        from qalgebra.printing import init_printing

        init_printing()
        return str(self)

    def substitute(self, var_map):
        """Substitute sub-expressions.

        Arguments:

        - `var_map`: Dictionary with entries of the form `{expr:
          substitution}`.

        Returns the expression that results from the substitution.
        """
        if self in var_map:
            return var_map[self]
        return self._substitute(var_map)

    def _substitute(self, var_map, safe=False):
        """Implementation of `substitute`.

        For internal use, the `safe` keyword argument allows performing a
        substitution on the `args` and `kwargs` of the expression only,
        guaranteeing that the type of the expression does not change, at the
        cost of possibly not returning a maximally simplified expression. The
        `safe` keyword is not handled recursively, i.e., any `args`/`kwargs`
        will be fully simplified, possibly changing their types.
        """
        if self in var_map:
            if not safe or (type(var_map[self]) == type(self)):
                return var_map[self]
        if isinstance(self.__class__, Singleton):
            return self
        new_args = [substitute(arg, var_map) for arg in self.args]
        new_kwargs = {
            key: substitute(val, var_map) for (key, val) in self.kwargs.items()
        }
        if safe:
            return self.__class__(*new_args, **new_kwargs)
        else:
            return self.create(*new_args, **new_kwargs)

    def doit(self, classes=None, recursive=True, **kwargs):
        """Rewrite (sub-)expressions in a more explicit form.

        Return a modified expression that is more explicit than the original
        expression. The definition of "more explicit" is decided by the
        relevant subclass, e.g. a {class}`.Commutator` is written out according
        to its definition, see {meth}`.Commutator.doit`.

        Arguments:

        - `classes`: An optional list of classes. If given, only
          (sub-)expressions that are an instance of one of the classes in the
          list will be rewritten.
        - `recursive`: If True, also rewrite any sub-expressions of any
          rewritten expression. Note that {meth}`.Expression.doit` always
          recurses into sub-expressions of expressions not affected by it.
        - `kwargs`: Any remaining keyword arguments may be used by the `doit`
          method of a particular expression.

        Consider the following expression:

        ```python
        >>> from sympy import IndexedBase
        >>> i = IdxSym('i'); N = symbols('N')
        >>> Asym, Csym = symbols('A, C', cls=IndexedBase)
        >>> A = lambda i: OperatorSymbol(StrLabel(Asym[i]), hs=0)
        >>> B = OperatorSymbol('B', hs=0)
        >>> C = lambda i: OperatorSymbol(StrLabel(Csym[i]), hs=0)
        >>> def show(expr):
        ...     print(unicode(expr, show_hs_label=False))
        >>> expr = Sum(i, 1, 3)(Commutator(A(i), B) + C(i)) / N
        >>> show(expr)
        1/N (∑_{i=1}^{3} (Ĉ_i + [Â_i, B̂]))

        ```

        Calling {meth}`.Expression.doit` without parameters rewrites both the
        indexed sum and the commutator:

        ```python
        >>> show(expr.doit())
        1/N (Ĉ₁ + Ĉ₂ + Ĉ₃ + Â₁ B̂ + Â₂ B̂ + Â₃ B̂ - B̂ Â₁ - B̂ Â₂ - B̂ Â₃)

        ```

        A non-recursive call only expands the sum, as it does not recurse into
        the expanded summands:

        ```python
        >>> show(expr.doit(recursive=False))
        1/N (Ĉ₁ + Ĉ₂ + Ĉ₃ + [Â₁, B̂] + [Â₂, B̂] + [Â₃, B̂])

        ```

        We can selectively expand only the sum or only the commutator:

        ```python
        >>> show(expr.doit(classes=[IndexedSum]))
        1/N (Ĉ₁ + Ĉ₂ + Ĉ₃ + [Â₁, B̂] + [Â₂, B̂] + [Â₃, B̂])

        >>> show(expr.doit(classes=[Commutator]))
        1/N (∑_{i=1}^{3} (Ĉ_i - B̂ Â_i + Â_i B̂))

        ```

        We can also pass a keyword argument that expands the sum only up to the
        second term, as documented in {meth}`.IndexedSum.doit`:

        ```python
        >>> show(expr.doit(classes=[IndexedSum], max_terms=2))
        1/N (Ĉ₁ + Ĉ₂ + [Â₁, B̂] + [Â₂, B̂])

        ```
        """
        in_classes = (classes is None) or any(
            [isinstance(self, cls) for cls in classes]
        )
        if in_classes:
            new = self._doit(**kwargs)
        else:
            new = self
        if (new == self) or recursive:
            new_args = []
            for arg in new.args:
                if isinstance(arg, Expression):
                    new_args.append(
                        arg.doit(
                            classes=classes, recursive=recursive, **kwargs
                        )
                    )
                else:
                    new_args.append(arg)
            new_kwargs = OrderedDict([])
            for key, val in new.kwargs.items():
                if isinstance(val, Expression):
                    new_kwargs[key] = val.doit(
                        classes=classes, recursive=recursive, **kwargs
                    )
                else:
                    new_kwargs[key] = val
            new = new.__class__.create(*new_args, **new_kwargs)
            if new != self and recursive:
                new = new.doit(classes=classes, recursive=True, **kwargs)
        return new

    def _doit(self, **kwargs):
        """Non-recursively rewrite expression in a more explicit form."""
        # Any subclass that overrides `_doit` should also override `doit` with
        # a stub (calling `super().doit` only), but also provide the
        # documentation for `_doit` (since `_doit` won't be rendered by Sphinx)
        return self

    def apply(self, func, *args, **kwargs):
        """Apply `func` to the expression.

        Returns the result of `func(self, *args, **kwargs)`. This method exists
        for easy chaining:

        ```python
        >>> A, B, C, D = (
        ...     OperatorSymbol(s, hs=1) for s in ('A', 'B', 'C', 'D'))
        >>> expr = (
        ...     Commutator(A * B, C * D)
        ...     .apply(lambda expr: expr**2)
        ...     .apply(expand_commutators_leibniz, expand_expr=False)
        ...     .substitute({A: IdentityOperator}))

        ```
        """
        return func(self, *args, **kwargs)

    def apply_rules(self, rules, recursive=True):
        """Rebuild the expression while applying a list of rules.

        The rules are applied against the instantiated expression, and any
        sub-expressions if `recursive` is True. Rule application is best
        thought of as a pattern-based substitution. This is different from the
        *automatic* rules that {meth}`.Expression.create` uses (see
        {meth}`.Expression.add_rule`), which are applied *before* expressions
        are instantiated.

        Arguments:

        - `rules`: List of rules or dictionary mapping names to rules, where
          each rule is a tuple ({class}`.Pattern`, replacement callable), see
          {meth}`.Expression.apply_rule`.
        - `recursive`: If True (default), apply rules to all arguments and
          keyword arguments of the expression. Otherwise, only the expression
          itself will be re-instantiated.

        If `rules` is a dictionary, the keys (rule names) serve only as
        documentation and do not affect the result.
        """
        if recursive:
            new_args = [_apply_rules(arg, rules) for arg in self.args]
            new_kwargs = {
                key: _apply_rules(val, rules)
                for (key, val) in self.kwargs.items()
            }
        else:
            new_args = self.args
            new_kwargs = self.kwargs
        simplified = self.create(*new_args, **new_kwargs)
        return _apply_rules_no_recurse(simplified, rules)

    def apply_rule(self, pattern, replacement, recursive=True):
        """Apply a single rule to the expression.

        This is equivalent to {meth}`.Expression.apply_rules` with
        `rules=[(pattern, replacement)]`.

        Arguments:

        - `pattern`: A {class}`.Pattern` containing one or more wildcards.
        - `replacement`: A callable that takes the wildcard names in `pattern`
          as keyword arguments, and returns a replacement for any expression
          that `pattern` matches.
        - `recursive`: Whether to apply the rule to sub-expressions, see
          {meth}`.Expression.apply_rules`.

        Consider the following Heisenberg Hamiltonian:

        ```python
        >>> tls = SpinSpace(label='s', spin='1/2')
        >>> i, j, n = symbols('i, j, n', cls=IdxSym)
        >>> J = symbols('J', cls=sympy.IndexedBase)
        >>> def Sig(i):
        ...     return OperatorSymbol(
        ...         StrLabel(sympy.Indexed('sigma', i)), hs=tls)
        >>> H = - Sum(i, tls)(Sum(j, tls)(
        ...     J[i, j] * Sig(i) * Sig(j)))
        >>> unicode(H)
        '- (∑_{i,j ∈ ℌₛ} J_ij σ̂_i^(s) σ̂_j^(s))'

        ```

        We can transform this into a classical Hamiltonian by replacing the
        operators with scalars:

        ```python
        >>> H_classical = H.apply_rule(
        ...     pattern(OperatorSymbol, wc('label', head=StrLabel)),
        ...     lambda label: label.expr * IdentityOperator)
        >>> unicode(H_classical)
        '- (∑_{i,j ∈ ℌₛ} J_ij σ_i σ_j)'

        ```
        """
        return self.apply_rules([(pattern, replacement)], recursive=recursive)

    def rebuild(self):
        """Recursively re-instantiate the expression.

        This is generally used within a managed context such as
        {func}`.temporary_rules`.
        """
        return self.apply_rules(rules={})

    def _repr_latex_(self):
        """TeX representation for Jupyter notebooks.

        Generates the TeX representation and surrounds it with dollar signs.
        """
        # This method will be replaced by init_printing()
        from qalgebra.printing import init_printing

        init_printing()
        return self._repr_latex_()

    @property
    def free_symbols(self):
        """Set of free SymPy symbols contained within the expression."""
        if self._free_symbols is None:
            res = set.union(
                set([]),  # dummy arg (union fails without arguments)
                *[_free_symbols(val) for val in self.kwargs.values()],
            )
            res.update(
                set([]),  # dummy arg (update fails without arguments)
                *[_free_symbols(arg) for arg in self.args],
            )
            self._free_symbols = res
        return self._free_symbols

    @property
    def bound_symbols(self):
        """Set of bound SymPy symbols in the expression."""
        if self._bound_symbols is None:
            res = set.union(
                set([]),  # dummy arg (union fails without arguments)
                *[_bound_symbols(val) for val in self.kwargs.values()],
            )
            res.update(
                set([]),  # dummy arg (update fails without arguments)
                *[_bound_symbols(arg) for arg in self.args],
            )
            self._bound_symbols = res
        return self._bound_symbols

    @property
    def all_symbols(self):
        """Combination of {attr}`.Expression.free_symbols` and
        {attr}`.Expression.bound_symbols`.
        """
        if self._all_symbols is None:
            self._all_symbols = self.free_symbols | self.bound_symbols
        return self._all_symbols

    def __ne__(self, other):
        """Return the negation of `self.__eq__(other)` if it is well-defined
        (i.e., boolean), and `NotImplemented` otherwise.
        """
        eq = self.__eq__(other)
        if type(eq) is bool:
            return not eq
        return NotImplemented


def _instantiate(cls, args, kwargs):
    """Instantiate a copied or unpickled {class}`.Expression`."""
    return cls(*args, **kwargs)


# Maps the signature of the args and kwargs to the signature of an expression
_TYPE_SIGNATURES = {}


def type_signature(obj):
    """Return a hashable object that identifies the types contained in `obj`.

    If two objects are equal and have the same type signature, they are
    interchangeable: they contain numbers of the same types at any depth, and
    the same signs for any floating point zeros.

    For an {class}`.Expression`, the signature is a unique token, so that the
    cost of hashing it does not depend on the size of the expression.
    """
    cls = type(obj)
    if hasattr(cls, '_type_signature'):  # faster than `isinstance`
        signature = obj._type_signature
        if signature is None:
            signature = _TYPE_SIGNATURES.setdefault(
                (cls, type_signature(obj._instance_key[1:])), object()
            )
            obj._type_signature = signature
        return signature
    if cls is str or cls is int:
        return cls
    if isinstance(obj, (tuple, list)):
        return tuple(map(type_signature, obj))
    if isinstance(obj, float):
        return (cls, math.copysign(1, obj))
    if isinstance(obj, complex):
        return (
            cls,
            math.copysign(1, obj.real),
            math.copysign(1, obj.imag),
        )
    if hasattr(cls, '__attrs_attrs__'):  # symbolic labels and index ranges
        return (
            cls,
            *[
                type_signature(getattr(obj, field.name))
                for field in cls.__attrs_attrs__
            ],
        )
    return cls


def substitute(expr, var_map):
    """Substitute symbols or (sub-)expressions with the given replacements.

    Arguments:

    - `expr`: The expression in which to perform the substitution. This may
      also be a SymPy expression or matrix, or a (nested) tuple, list,
      dictionary, or NumPy array of expressions. For a dictionary, the
      substitution applies only to the values, not to the keys.
    - `var_map`: The substitution dictionary, mapping expressions to their
      replacements.

    Returns an object of the same structure as `expr`, with all substitutions
    applied. Any object without a matching substitution is returned unchanged.

    All substitutions are simultaneous, so an entry does not apply to the
    replacement in another entry:

    ```python
    >>> x, y = symbols('x, y')
    >>> substitute(x + 2 * y, {x: y, y: x})
    2*x + y

    ```

    The replacement for a symbol in a SymPy expression may be any scalar, such
    as a {class}`.BraKet`. The sums, products, powers, and exponentials of the
    SymPy expression then become operations in the algebra of scalars:

    ```python
    >>> braket = KetSymbol("a", hs=0).dag() * KetSymbol("b", hs=0)
    >>> print(ascii(substitute(2 * x**2 + y, {x: braket})))
    y + 2 * (<a|b>^(0))**2

    ```

    Raises:

    - {exc}`ValueError`: if the result would contain a function that is not
      defined for such a scalar, such as the sine of a {class}`.BraKet`.
    """
    try:
        # A mutable SymPy matrix is not an instance of `SympyBasic`
        if isinstance(expr, (SympyBasic, SympyMatrixBase)):
            return _substitute_in_sympy(expr, var_map)
        else:
            return expr.substitute(var_map)
    except AttributeError:
        try:
            if expr in var_map:
                return var_map[expr]
        except TypeError:
            # An unhashable `expr` cannot be a key in `var_map`, but we can
            # still recurse into the supported containers
            if not isinstance(expr, (tuple, list, dict, np.ndarray)):
                raise
        if isinstance(expr, tuple):
            return tuple([substitute(a, var_map) for a in expr])
        elif isinstance(expr, list):
            return [substitute(a, var_map) for a in expr]
        elif isinstance(expr, dict):
            return {k: substitute(v, var_map) for (k, v) in expr.items()}
        elif isinstance(expr, np.ndarray):
            result = np.empty(expr.shape, dtype=object)
            for idx in np.ndindex(expr.shape):
                result[idx] = substitute(expr[idx], var_map)
            if expr.dtype != object:
                # An array of numbers stays an array of numbers, unless an
                # element was replaced with an expression
                result = np.array(result.tolist()).reshape(expr.shape)
            return result
        else:
            return expr


def _substitute_in_sympy(expr, var_map):
    """Apply {func}`substitute` to the SymPy object `expr`."""
    # Expressions that cannot be converted to SymPy go through a placeholder
    placeholders = {}
    sympy_var_map = {}
    for key, val in var_map.items():
        if not isinstance(key, SympyBasic):
            continue
        if isinstance(val, Expression) and not hasattr(val, '_sympy_'):
            dummy = Dummy()
            placeholders[dummy] = val
            val = dummy
        sympy_var_map[key] = val
    res = _subs(expr, sympy_var_map)
    if res.free_symbols.isdisjoint(placeholders):
        return res
    return _eval_as_scalar(res, placeholders)


def _eval_as_scalar(expr, var_map):
    """Evaluate the SymPy expression `expr` in the algebra of scalars.

    The dict `var_map` contains the values for some of the symbols.
    """
    from .scalar_algebra import One, Scalar, ScalarPower, ScalarValue, Zero

    if isinstance(expr, SympyBasic):
        if expr in var_map:
            return var_map[expr]
        if expr.free_symbols.isdisjoint(var_map):
            return ScalarValue.create(expr)
        args = [_eval_as_scalar(arg, var_map) for arg in expr.args]
        if all(isinstance(arg, Scalar) for arg in args):
            if expr.is_Add:
                return sum(args, Zero)
            elif expr.is_Mul:
                return prod(args, start=One)
            elif expr.is_Pow:
                return ScalarPower.create(*args)
            elif isinstance(expr, exp):
                return ScalarPower.create(E, *args)
            elif isinstance(expr, conjugate):
                return args[0].conjugate()
            elif isinstance(expr, re):
                return args[0].real
            elif isinstance(expr, im):
                return args[0].imag
    vals = [str(val) for (sym, val) in var_map.items() if expr.has(sym)]
    raise ValueError(
        "Cannot substitute %s in a SymPy object of type %s"
        % (", ".join(vals), expr.__class__.__name__)
    )


def _apply_rules_no_recurse(expr, rules):
    """Non-recursively match `expr` against all rules."""
    try:
        # `rules` is an OrderedDict key => (pattern, replacement)
        items = rules.items()
    except AttributeError:
        # `rules` is a list of (pattern, replacement) tuples
        items = enumerate(rules)
    for key, (pat, replacement) in items:
        matched = pat.match(expr)
        if matched:
            try:
                return replacement(**matched)
            except CannotSimplify:
                pass
    return expr


def _apply_rules(expr, rules):
    """Recursively re-instantiate the expression, while applying all of the
    given `rules` to all encountered (sub-)expressions.

    Arguments:

    - `expr`: Any Expression or scalar object.
    - `rules`: A list of rules or a dictionary mapping names to rules, where
      each rule is a tuple `(pattern, replacement)` where `pattern` is an
      instance of {class}`.Pattern` and `replacement` is a callable. The
      pattern will be matched against any expression that is encountered during
      the re-instantiation. If the `pattern` matches, then the (sub-)expression
      is replaced by the result of calling `replacement` while passing any
      wildcards from `pattern` as keyword arguments. If `replacement` raises
      {exc}`.CannotSimplify`, the rule is ignored.

    Instead of or in addition to passing `rules`, automatic rules can be
    defined within the {func}`.temporary_rules` context manager. If a
    simplification can be handled through automatic rules, this is usually more
    efficient than an equivalent rule in `rules`. However, both are
    complementary: automatic rules are applied *before* instantiation (hence
    their patterns are instantiated through {func}`.pattern_head`). In
    contrast, the patterns defined in `rules` are applied against instantiated
    expressions.
    """
    if LOG:
        logger = logging.getLogger('QAlgebra.create')
    stack = []
    path = []
    if isinstance(expr, Expression):
        stack.append(ProtoExpr.from_expr(expr))
        path.append(0)
        if LOG:
            logger.debug(
                "Starting at level 1: placing expr on stack: %s", expr
            )
        while True:
            i = path[-1]
            try:
                arg = stack[-1][i]
                if LOG:
                    logger.debug(
                        "At level %d: considering arg %d: %s",
                        len(stack),
                        i + 1,
                        arg,
                    )
            except IndexError:
                # done at this level
                path.pop()
                expr = stack.pop().instantiate()
                expr = _apply_rules_no_recurse(expr, rules)
                if len(stack) == 0:
                    if LOG:
                        logger.debug(
                            "Complete level 1: returning simplified expr: %s",
                            expr,
                        )
                    return expr
                else:
                    stack[-1][path[-1]] = expr
                    path[-1] += 1
                    if LOG:
                        logger.debug(
                            "Complete level %d. At level %d, setting arg %d "
                            "to simplified expr: %s",
                            len(stack) + 1,
                            len(stack),
                            path[-1],
                            expr,
                        )
            else:
                if isinstance(arg, Expression):
                    stack.append(ProtoExpr.from_expr(arg))
                    path.append(0)
                    if LOG:
                        logger.debug("   placing arg on stack")
                else:  # scalar
                    stack[-1][i] = _apply_rules_no_recurse(arg, rules)
                    if LOG:
                        logger.debug(
                            "   arg is leaf, replacing with simplified expr: "
                            "%s",
                            stack[-1][i],
                        )
                    path[-1] += 1
    else:
        return _apply_rules_no_recurse(expr, rules)


def _free_symbols(expr):
    try:
        return expr.free_symbols
    except AttributeError:
        return set()


def _bound_symbols(expr):
    try:
        return expr.bound_symbols
    except AttributeError:
        return set()


class Operation(Expression, metaclass=ABCMeta):
    """Base class for "operations".

    Operations are expressions that act algebraically on other expressions
    (their "operands").

    Operations differ from more general expressions by the convention that the
    arguments of the operation are exactly the operands (which must be members
    of the algebra). Any other parameters (non-operands) that may be required
    must be given as keyword arguments.
    """

    def __init__(self, *operands, **kwargs):
        self._operands = operands
        super().__init__(*operands, **kwargs)

    @property
    def operands(self):
        """Tuple of operands of the operation."""
        return self._operands

    @property
    def args(self):
        """Alias for {attr}`.Operation.operands`."""
        return self._operands
