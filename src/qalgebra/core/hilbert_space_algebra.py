"""Core class hierarchy for Hilbert spaces.

This module defines classes to describe simple and *composite/tensor* (i.e.,
multiple degree of freedom) Hilbert spaces of quantum systems.

For more details see {ref}`hilbert_space_algebra`.
"""

import functools
import operator
import re
from abc import ABCMeta, abstractmethod
from collections import OrderedDict
from itertools import product as cartesian_product

import attr

from ..utils.indices import FockIndex, FockLabel, StrLabel, SymbolicLabelBase
from ..utils.ordering import KeyTuple
from ..utils.singleton import Singleton, singleton_object
from .abstract_algebra import Expression, Operation, substitute
from .algebraic_properties import (
    assoc,
    convert_to_spaces,
    empty_trivial,
    filter_neutral,
    idem,
)
from .exceptions import AlgebraError, BasisNotSetError

__all__ = [
    'HilbertSpace',
    'LocalSpace',
    'ProductSpace',
    'FullSpace',
    'TrivialSpace',
]

__private__ = []  # anything not in __all__ must be in __private__


###############################################################################
# Abstract base classes
###############################################################################


class HilbertSpace(metaclass=ABCMeta):
    """Base class for Hilbert spaces."""

    def tensor(self, *others):
        """Return the tensor product with one or more other Hilbert spaces."""
        return ProductSpace.create(self, *others)

    @abstractmethod
    def remove(self, other):
        """Remove a particular factor from a tensor product space."""
        raise NotImplementedError(self.__class__.__name__)

    @abstractmethod
    def intersect(self, other):
        """Find the mutual tensor factors of two Hilbert spaces."""
        raise NotImplementedError(self.__class__.__name__)

    @property
    @abstractmethod
    def local_factors(self):
        """Tuple of {class}`.LocalSpace` objects that tensored together yield
        this Hilbert space.
        """
        raise NotImplementedError(self.__class__.__name__)

    def isdisjoint(self, other):
        """Check whether two Hilbert spaces are disjoint.

        Disjoint Hilbert spaces do not have any common local factors. Note that
        {obj}`.TrivialSpace` has no local factors, and is thus disjoint from
        every Hilbert space, even from {obj}`.FullSpace` and from itself. No
        other Hilbert space is disjoint from {obj}`.FullSpace`, and a Hilbert
        space with a symbolic label (a {class}`.StrLabel`) is never considered
        to be disjoint from any space except {obj}`.TrivialSpace`.
        """
        if TrivialSpace in (self, other):
            return True
        factors, other_factors = self._known_factors, other._known_factors
        if factors is None or other_factors is None:
            return False
        return factors.isdisjoint(other_factors)

    @property
    def _known_factors(self):
        """The set of local factors, or None if they are not all known.

        This is the case for {obj}`.FullSpace`, and for a Hilbert space with a
        symbolic label.
        """
        if self is FullSpace:
            return None
        factors = self.local_factors
        if any(isinstance(ls.label, StrLabel) for ls in factors):
            return None
        return frozenset(factors)

    def is_tensor_factor_of(self, other):
        """Test if a space is included within a larger tensor product space.

        Also True if `self == other`.
        """
        return self <= other

    def is_strict_tensor_factor_of(self, other):
        """Test if a space is included within a larger tensor product space.

        Not True if `self == other`.
        """
        return self < other

    @property
    def dimension(self):
        """Full dimension of the Hilbert space.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        """
        raise BasisNotSetError(
            "Hilbert space %s has no defined basis" % str(self)
        )

    @property
    def has_basis(self):
        """True if the Hilbert space has a basis."""
        return False

    @property
    def basis_states(self):
        """Iterator over the states ({class}`.State` instances) that form the
        canonical basis of the Hilbert space.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        """
        raise BasisNotSetError(
            "Hilbert space %s has no defined basis" % str(self)
        )

    def basis_state(self, index_or_label):
        """Return the basis state with the given index or label.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        - {exc}`IndexError`: if there is no basis state with the given index.
        - {exc}`KeyError`: if there is no basis state with the given label.
        """
        raise BasisNotSetError(
            "Hilbert space %s has no defined basis" % str(self)
        )

    @property
    def basis_labels(self):
        """Tuple of basis labels.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        """
        raise BasisNotSetError(
            "Hilbert space %s has no defined basis" % str(self)
        )

    @abstractmethod
    def is_strict_subfactor_of(self, other):
        """Test whether a Hilbert space occurs as a strict sub-factor in a
        (larger) Hilbert space.
        """
        raise NotImplementedError(self.__class__.__name__)

    def __len__(self):
        """The number of {class}`.LocalSpace` factors / degrees of freedom."""
        return len(self.local_factors)

    def __mul__(self, other):
        return self.tensor(other)

    def __truediv__(self, other):
        return self.remove(other)

    def __and__(self, other):
        return self.intersect(other)

    def __lt__(self, other):
        return self.is_strict_subfactor_of(other)

    def __gt__(self, other):
        return other.is_strict_subfactor_of(self)

    def __le__(self, other):
        return self == other or self < other

    def __ge__(self, other):
        return self == other or self > other


###############################################################################
# Hilbert space algebra elements
###############################################################################


class LocalSpace(HilbertSpace, Expression):
    """Hilbert space for a single degree of freedom.

    Arguments:

    - `label`: Label (subscript) of the Hilbert space, as a string, an integer,
      or a {class}`.StrLabel`.
    - `basis`: An explicit basis for the Hilbert space, as a tuple of labels
      for the basis states.
    - `dimension`: The dimension $n$ of the Hilbert space. Unless `basis` is
      given, this implies a basis numbered from 0 to $n-1$.
    - `local_identifiers`: Mapping of class names of {class}`.LocalOperator`
      subclasses to identifier names. This may be used e.g. to set "b" instead
      of the default "a" for the annihilation operator. The mapping can be a
      dictionary or a compatible structure, e.g. a list or tuple of key-value
      tuples.
    - `order_index`: An optional integer that determines the preferred order of
      Hilbert spaces. This also changes the order of e.g. sums or products of
      operators. Hilbert spaces will be ordered from left to right by
      increasing `order_index`. Hilbert spaces without an explicit
      `order_index` come last, sorted by their label.

    A {class}`.LocalSpace` fundamentally has a Fock-space-like structure, in
    that its basis states may be understood as an "excitation". The spectrum
    can be infinite, with levels labeled by integers 0, 1, ...:

    ```python
    >>> hs = LocalSpace(label=0)

    ```

    or truncated to a finite dimension:

    ```python
    >>> hs = LocalSpace(0, dimension=5)
    >>> hs.basis_labels
    ('0', '1', '2', '3', '4')

    ```

    For finite-dimensional (truncated) Hilbert spaces, we also allow an
    arbitrary alternative labeling of the canonical basis:

    ```python
    >>> hs = LocalSpace('rydberg', dimension=3, basis=('g', 'e', 'r'))

    ```
    """

    _rx_label = re.compile('^[A-Za-z0-9.+-]+(_[A-Za-z0-9().+-]+)?$')

    _basis_label_types = (int, str, FockIndex, FockLabel)
    # acceptable types for labels

    def __init__(
        self,
        label,
        *,
        basis=None,
        dimension=None,
        local_identifiers=None,
        order_index=None,
    ):

        if basis is not None:
            basis = tuple([str(label) for label in basis])
        if dimension is not None:
            dimension = int(dimension)
        if order_index in [None, float('inf')]:
            order_index = float('inf')  # ensure sort as last
        else:
            order_index = int(order_index)
        if local_identifiers is None:
            local_identifiers = {}
        else:
            local_identifiers = dict(local_identifiers)
        try:
            # we want to normalize the local_identifiers to an arbitrary stable
            # order
            self._sorted_local_identifiers = tuple(
                sorted(tuple(local_identifiers.items()))
            )
        except TypeError:
            # this will happen e.g. if the keys in local_identifier are types
            # instead of class names
            raise TypeError(
                "local_identifier must map class names to identifier strings"
            )

        if not isinstance(label, StrLabel):
            label = str(label)
            if not self._rx_label.match(label):
                raise ValueError(
                    "label '%s' does not match pattern '%s'"
                    % (label, self._rx_label.pattern)
                )
        if basis is None:
            if dimension is not None:
                basis = tuple([str(i) for i in range(dimension)])
        else:
            if dimension is None:
                dimension = len(basis)
            else:
                if dimension != len(basis):
                    raise ValueError("basis and dimension are incompatible")

        # Equal instances must have the same minimal kwargs, no matter how they
        # were instantiated, so the defaults are recognized by value
        default_args = []
        if basis is None or basis == tuple(str(i) for i in range(dimension)):
            default_args.append('basis')  # implied by `dimension`
        else:
            default_args.append('dimension')  # implied by `basis`
        if dimension is None:
            default_args.append('dimension')
        if len(local_identifiers) == 0:
            default_args.append('local_identifiers')
        if order_index == float('inf'):
            default_args.append('order_index')

        self._label = label
        self._order_key = KeyTuple(
            (
                order_index,
                label,
                str(dimension),
                basis,
                self._sorted_local_identifiers,
            )
        )
        self._basis = basis
        self._dimension = dimension
        self._local_identifiers = local_identifiers
        self._order_index = order_index
        self._kwargs = OrderedDict(
            [
                ('basis', self._basis),
                ('dimension', self._dimension),
                ('local_identifiers', self._sorted_local_identifiers),
                ('order_index', self._order_index),
            ]
        )
        self._minimal_kwargs = self._kwargs.copy()
        for key in default_args:
            del self._minimal_kwargs[key]

        super().__init__(
            label,
            basis=basis,
            dimension=dimension,
            local_identifiers=self._sorted_local_identifiers,
            order_index=order_index,
        )

    @classmethod
    def _check_basis_label_type(cls, label_or_index):
        """Check the type of a basis label or index.

        Every object (`BasisKet`, `LocalSigma`) that contains a label or index
        for an eigenstate of some `LocalSpace` should call this routine to
        check the type of that label or index (or, use
        `_unpack_basis_label_or_index`).
        """
        if not isinstance(label_or_index, cls._basis_label_types):
            raise TypeError(
                "label_or_index must be an instance of one of %s; not %s"
                % (
                    ", ".join([t.__name__ for t in cls._basis_label_types]),
                    label_or_index.__class__.__name__,
                )
            )

    def _unpack_basis_label_or_index(self, label_or_index):
        """Return a tuple `(label, ind)` from `label_or_index`.

        If `label_or_index` is a `SymbolicLabelBase` sub-instance, it will be
        used as the `label`, and `ind` will be the value of the label's
        `fock_index` attribute. No checks are performed for symbolic labels.

        The type of `label_or_index` is checked with `_check_basis_label_type`.

        Raises:

        - {exc}`ValueError`: if `label_or_index` is a string referencing an
          invalid basis state; or, if `label_or_index` is an integer that is
          negative or not smaller than the dimension of the Hilbert space.
        - {exc}`.BasisNotSetError`: if `label_or_index` is a string, but the
          Hilbert space has no defined basis.
        - {exc}`TypeError`: if `label_or_index` is not a string, an integer, or
          a `SymbolicLabelBase`, or more generally whatever types are allowed
          through the `_basis_label_types` attribute of the Hilbert space.
        """
        self._check_basis_label_type(label_or_index)
        if isinstance(label_or_index, str):
            label = label_or_index
            try:
                ind = self.basis_labels.index(label)
                # the above line may also raise BasisNotSetError, which we
                # don't want to catch here
            except ValueError:
                # a less confusing error message:
                raise ValueError(
                    "%r is not one of the basis labels %r"
                    % (label, self.basis_labels)
                )
        elif isinstance(label_or_index, int):
            ind = label_or_index
            if ind < 0:
                raise ValueError("Index %d must be >= 0" % ind)
            if self.has_basis:
                if ind >= self.dimension:
                    raise ValueError(
                        "Index %s must be < the dimension %d of Hilbert "
                        "space %s" % (ind, self.dimension, self)
                    )
                label = self.basis_labels[label_or_index]
            else:
                label = str(label_or_index)
        elif isinstance(label_or_index, SymbolicLabelBase):
            label = label_or_index
            try:
                ind = label_or_index.fock_index
            except AttributeError:
                raise TypeError(
                    "label_or_index must define a fock_index attribute in "
                    "order to be used for identifying a level in a Hilbert "
                    "space"
                )
        else:
            raise TypeError(
                "label_or_index must be an int or str, or SymbolicLabelBase, "
                "not %s" % type(label_or_index)
            )
        return label, ind

    def _evaluates_outside(self, label_or_index, var_map):
        """Check if a symbolic label evaluates to an index outside the basis.

        Return True if `label_or_index` is a `SymbolicLabelBase` sub-instance
        for which the substitution `var_map` results in an integer index that
        is negative or not smaller than the dimension of the Hilbert space.
        The `var_map` is also applied to the Hilbert space.
        """
        if not isinstance(label_or_index, SymbolicLabelBase):
            return False
        hs = self.substitute(var_map)
        if hasattr(label_or_index, 'hs'):
            # the `fock_index` may depend on the Hilbert space
            label_or_index = attr.evolve(label_or_index, hs=hs)
        ind = substitute(label_or_index.fock_index, var_map)
        if not getattr(ind, 'is_Integer', False):
            return False
        return ind < 0 or (hs._dimension is not None and ind >= hs._dimension)

    @property
    def args(self):
        """Tuple of positional arguments, consisting only of `label`."""
        return (self._label,)

    @property
    def label(self):
        """Label of the Hilbert space."""
        return self._label

    @property
    def has_basis(self):
        """True if the Hilbert space has a basis."""
        return self._basis is not None

    @property
    def basis_states(self):
        """Iterator over the states ({class}`.BasisKet` instances) that form
        the canonical basis of the Hilbert space.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        """
        from qalgebra.core.state_algebra import BasisKet  # avoid circ. import

        for label in self.basis_labels:
            yield BasisKet(label, hs=self)

    def basis_state(self, index_or_label):
        """Return the basis state with the given index or label.

        Raises:

        - {exc}`.BasisNotSetError`: if `index_or_label` is a label, but the
          Hilbert space has no defined basis.
        - {exc}`IndexError`: if there is no basis state with the given index.
        - {exc}`KeyError`: if there is no basis state with the given label.
        """
        from qalgebra.core.state_algebra import BasisKet  # avoid circ. import

        try:
            return BasisKet(index_or_label, hs=self)
        except BasisNotSetError:
            raise
        except ValueError as exc_info:
            if isinstance(index_or_label, int):
                raise IndexError(str(exc_info))
            else:
                raise KeyError(str(exc_info))

    @property
    def basis_labels(self):
        """Tuple of basis labels (strings).

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        """
        if self._basis is None:
            raise BasisNotSetError(
                "Hilbert space %s has no defined basis" % str(self)
            )
        return self._basis

    @property
    def dimension(self):
        """Dimension of the Hilbert space.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        """
        if self._dimension is not None:
            return self._dimension
        else:
            raise BasisNotSetError(
                "Hilbert space %s has no defined basis" % str(self)
            )

    @property
    def kwargs(self):
        return self._kwargs

    @property
    def minimal_kwargs(self):
        return self._minimal_kwargs

    def remove(self, other):
        if self <= other:
            return TrivialSpace
        return self

    def intersect(self, other):
        if other is FullSpace or self in other.local_factors:
            return self
        return TrivialSpace

    @property
    def local_factors(self):
        return (self,)

    def is_strict_subfactor_of(self, other):
        if isinstance(other, ProductSpace) and self in other.operands:
            assert len(other.operands) > 1
            return True
        if other is FullSpace:
            return True
        return False

    def next_basis_label_or_index(self, label_or_index, n=1):
        """Given the label or index of a basis state, return the label or index
        of the next basis state.

        More generally, if `n` is given, return the `n`'th next basis state
        label or index; `n` may also be negative to obtain previous basis state
        labels or indices.

        The return type is the same as the type of `label_or_index`.

        Arguments:

        - `label_or_index`: If an integer, the index of a basis state; if a
          string, the label of a basis state. This may also be a symbolic label
          such as {class}`.FockIndex`.
        - `n`: The increment.

        Raises:

        - {exc}`IndexError`: if going beyond the last or first basis state, or
          if `label_or_index` is an integer that is not the index of any basis
          state. This is not checked for symbolic labels.
        - {exc}`ValueError`: if `label_or_index` is a string that is not a
          label for any basis state in the Hilbert space.
        - {exc}`.BasisNotSetError`: if `label_or_index` is a string, but the
          Hilbert space has no defined basis.
        - {exc}`TypeError`: if `label_or_index` is neither a string, nor an
          integer, nor a symbolic label.
        """
        if isinstance(label_or_index, int):
            new_index = label_or_index + n
            for index in (label_or_index, new_index):
                if index < 0:
                    raise IndexError("index %d < 0" % index)
                if self.has_basis:
                    if index >= self.dimension:
                        raise IndexError(
                            "index %d out of range for basis %s"
                            % (index, self._basis)
                        )
            return new_index
        elif isinstance(label_or_index, str):
            label_index = self.basis_labels.index(label_or_index)
            new_index = label_index + n
            if (new_index < 0) or (new_index >= len(self._basis)):
                raise IndexError(
                    "index %d out of range for basis %s"
                    % (new_index, self._basis)
                )
            return self._basis[new_index]
        elif isinstance(label_or_index, SymbolicLabelBase):
            return attr.evolve(label_or_index, expr=label_or_index.expr + n)
        else:
            raise TypeError(
                "Invalid type for label_or_index: %s"
                % label_or_index.__class__.__name__
            )


@singleton_object
class TrivialSpace(HilbertSpace, Expression, metaclass=Singleton):
    """The "nullspace", i.e., a one-dimensional Hilbert space that is a factor
    space of every other Hilbert space.

    This is the Hilbert space of scalars.
    """

    def __hash__(self):
        return hash(self.__class__)

    @property
    def args(self):
        """Empty tuple (no arguments)."""
        return ()

    @property
    def _order_key(self):
        return KeyTuple((-2, '_'))

    @property
    def dimension(self):
        return 1

    @property
    def has_basis(self):
        """True, by definition (the basis consists of {obj}`.TrivialKet`)."""
        return True

    @property
    def basis_states(self):
        """Iterator that yields only {obj}`.TrivialKet`."""
        from qalgebra.core.state_algebra import TrivialKet

        yield TrivialKet

    def basis_state(self, index_or_label):
        """Return the basis state with the given index 0 or label "0".

        All other indices or labels raise an exception.

        Raises:

        - {exc}`IndexError`: if the index is different from 0.
        - {exc}`KeyError`: if the label is different from "0".
        - {exc}`TypeError`: if `index_or_label` is neither an integer nor a
          string.
        """
        from qalgebra.core.state_algebra import TrivialKet

        if not isinstance(index_or_label, (int, str)):
            raise TypeError(
                "index_or_label must be an int or str, not %s"
                % index_or_label.__class__.__name__
            )
        if index_or_label in [0, "0"]:
            return TrivialKet
        else:
            if isinstance(index_or_label, int):
                raise IndexError(
                    "No index %d in basis for TrivialSpace" % index_or_label
                )
            else:
                raise KeyError(
                    "No label %r in basis for TrivialSpace" % index_or_label
                )

    @property
    def basis_labels(self):
        """The one-element tuple containing the label "0"."""
        return ("0",)

    def remove(self, other):
        """Return {obj}`.TrivialSpace` again.

        Removing any Hilbert space from the trivial space yields the trivial
        space again.
        """
        return self

    def intersect(self, other):
        """Return {obj}`.TrivialSpace` again.

        The intersection of the trivial space with any other space is only the
        trivial space.
        """
        return self

    @property
    def local_factors(self):
        """Empty tuple (the trivial space has no factors)."""
        return ()

    def is_strict_subfactor_of(self, other):
        """Test whether `other` is different from the trivial space.

        The trivial space is a strict sub-factor of any space except itself.
        """
        if other is TrivialSpace:
            return False
        return True

    @property
    def label(self):
        """The fixed label "null"."""
        return "null"


@singleton_object
class FullSpace(HilbertSpace, Expression, metaclass=Singleton):
    """The "full space", i.e., a Hilbert space that includes any other Hilbert
    space as a tensor factor.

    The full space has no defined basis. Any related properties will raise a
    {exc}`.BasisNotSetError`.
    """

    @property
    def args(self):
        """Empty tuple (no arguments)."""
        return ()

    def __hash__(self):
        return hash(self.__class__)

    @property
    def _order_key(self):
        return KeyTuple((-1, '_'))

    def remove(self, other):
        """Raise {exc}`.AlgebraError`, as the remaining space is undefined."""
        raise AlgebraError("Cannot remove anything from FullSpace")

    @property
    def local_factors(self):
        """Raise {exc}`.AlgebraError`, as the factors of the full space are
        undefined.
        """
        raise AlgebraError("FullSpace has no local_factors")

    def intersect(self, other):
        """Return `other`."""
        return other

    def is_strict_subfactor_of(self, other):
        """False, as the full space by definition is not contained in any other
        space.
        """
        return False

    @property
    def label(self):
        """The fixed label "total"."""
        return "total"


###############################################################################
# Algebra Operations
###############################################################################


class ProductSpace(HilbertSpace, Operation):
    """Tensor product of local Hilbert spaces.

    For example:

    ```python
    >>> hs1 = LocalSpace('1', basis=(0,1))
    >>> hs2 = LocalSpace('2', basis=(0,1))
    >>> hs = hs1 * hs2
    >>> hs.basis_labels
    ('0,0', '0,1', '1,0', '1,1')

    ```

    Arguments:

    - `local_spaces`: The {class}`.LocalSpace` instances that are the factors
      of the product. These must all be different.
    """

    _neutral_element = TrivialSpace
    simplifications = [
        empty_trivial,
        assoc,
        convert_to_spaces,
        idem,
        filter_neutral,
    ]

    def __init__(self, *local_spaces):
        if len(set(local_spaces)) != len(local_spaces):
            raise ValueError("Nondistinct spaces: %s" % repr(local_spaces))
        try:
            self._dimension = functools.reduce(
                operator.mul, [ls.dimension for ls in local_spaces], 1
            )
        except BasisNotSetError:
            self._dimension = None
        # The number of labels is the full dimension, which may be very large,
        # so `basis_labels` determines them only when they are needed
        self._basis_labels = None
        op_keys = [space._order_key for space in local_spaces]
        self._order_key = KeyTuple([v for op_key in op_keys for v in op_key])
        super().__init__(*local_spaces)  # Operation __init__

    @classmethod
    def create(cls, *local_spaces):
        if any(local_space is FullSpace for local_space in local_spaces):
            return FullSpace
        return super().create(*local_spaces)

    @property
    def has_basis(self):
        """True if all the local factors of the product space have a defined
        basis.
        """
        return all(ls.has_basis for ls in self.local_factors)

    @property
    def basis_states(self):
        """Iterator over the states ({class}`.TensorKet` instances) that form
        the canonical basis of the Hilbert space.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        """
        # fmt: off
        from qalgebra.core.state_algebra import BasisKet, TensorKet   # isort:skip
        # importing locally avoids circular import
        # fmt: on
        ls_bases = [ls.basis_labels for ls in self.local_factors]
        for label_tuple in cartesian_product(*ls_bases):
            yield TensorKet(
                *[
                    BasisKet(label, hs=ls)
                    for (ls, label) in zip(self.local_factors, label_tuple)
                ]
            )

    @property
    def basis_labels(self):
        """Tuple of basis labels.

        Each basis label consists of the labels of the {class}`.BasisKet`
        states that factor the basis state, separated by commas.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        """
        if not self.has_basis:
            raise BasisNotSetError(
                "Hilbert space %s has no defined basis" % str(self)
            )
        if self._basis_labels is None:
            ls_bases = [ls.basis_labels for ls in self.local_factors]
            self._basis_labels = tuple(
                ",".join(label_tuple)
                for label_tuple in cartesian_product(*ls_bases)
            )
        return self._basis_labels

    def basis_state(self, index_or_label):
        """Return the basis state with the given index or label.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        - {exc}`IndexError`: if there is no basis state with the given index.
        - {exc}`KeyError`: if there is no basis state with the given label, or
          if there is more than one, which is possible only if the labels of
          the local factors contain commas.
        - {exc}`TypeError`: if `index_or_label` is neither an integer nor a
          string.
        """
        from qalgebra.core.state_algebra import BasisKet, TensorKet

        if not isinstance(index_or_label, (int, str)):
            raise TypeError(
                "index_or_label must be an int or str, not %s"
                % index_or_label.__class__.__name__
            )
        # the following line may raise BasisNotSetError
        ls_bases = [ls.basis_labels for ls in self.local_factors]
        if isinstance(index_or_label, int):  # index
            if not 0 <= index_or_label < self.dimension:
                raise IndexError(
                    "Index %d must be >= 0 and < the dimension %d of Hilbert "
                    "space %s" % (index_or_label, self.dimension, self)
                )
            # The index of the last factor varies fastest
            label_tuple = ()
            index = index_or_label
            for basis in reversed(ls_bases):
                index, ls_index = divmod(index, len(basis))
                label_tuple = (basis[ls_index],) + label_tuple
            try:
                return TensorKet(
                    *[
                        BasisKet(label, hs=ls)
                        for (ls, label) in zip(self.local_factors, label_tuple)
                    ]
                )
            except ValueError as exc_info:
                raise IndexError(str(exc_info))
        else:  # label
            # The local labels may contain commas, so we can't split the label.
            # Instead, match the local labels from left to right, keeping track
            # of the remaining part of the label
            matches = [((), index_or_label + ",")]
            for basis in ls_bases:
                matches = [
                    (labels + (label,), rest[len(label) + 1 :])
                    for (labels, rest) in matches
                    for label in basis
                    if rest.startswith(label + ",")
                ]
            label_tuples = [labels for (labels, rest) in matches if rest == ""]
            if len(label_tuples) == 0:
                raise KeyError(
                    "label %s for Hilbert space %s must be comma-separated "
                    "concatenation of local labels" % (index_or_label, self)
                )
            if len(label_tuples) > 1:
                raise KeyError(
                    "label %s is ambiguous in Hilbert space %s"
                    % (index_or_label, self)
                )
            (label_tuple,) = label_tuples
            return TensorKet(
                *[
                    BasisKet(label, hs=ls)
                    for (ls, label) in zip(self.local_factors, label_tuple)
                ]
            )

    @property
    def dimension(self):
        """Dimension of the Hilbert space.

        Raises:

        - {exc}`.BasisNotSetError`: if the Hilbert space has no defined basis.
        """
        if self._dimension is not None:
            return self._dimension
        else:
            raise BasisNotSetError(
                "Hilbert space %s has no defined basis" % str(self)
            )

    def remove(self, other):
        """Remove a particular factor from a tensor product space."""
        if other is FullSpace:
            return TrivialSpace
        if other is TrivialSpace:
            return self
        if isinstance(other, ProductSpace):
            oops = set(other.operands)
        else:
            oops = {other}
        return ProductSpace.create(
            *sorted(set(self.operands).difference(oops))
        )

    @property
    def local_factors(self):
        """The {class}`.LocalSpace` instances that make up the product."""
        return self.operands

    @classmethod
    def order_key(cls, obj):
        """Key by which operands are sorted."""
        assert isinstance(obj, HilbertSpace)
        return obj._order_key

    def intersect(self, other):
        """Find the mutual tensor factors of two Hilbert spaces."""
        if other is FullSpace:
            return self
        if other is TrivialSpace:
            return TrivialSpace
        if isinstance(other, ProductSpace):
            other_ops = set(other.operands)
        else:
            other_ops = {other}
        return ProductSpace.create(
            *sorted(set(self.operands).intersection(other_ops))
        )

    def is_strict_subfactor_of(self, other):
        """Test if a space is included within a larger tensor product space.

        Not True if `self == other`.
        """
        if isinstance(other, ProductSpace):
            return set(self.operands) < set(other.operands)
        if other is FullSpace:
            return True
        return False
