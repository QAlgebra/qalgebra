"""Implementation of the algebra of states in a Hilbert space.

For more details, see {ref}`state_algebra`.
"""

import re
from abc import ABCMeta
from collections import OrderedDict
from itertools import product as cartesian_product

import sympy

from ..utils.indices import (
    FockIndex,
    IdxSym,
    IndexOverFockSpace,
    IndexOverRange,
    StrLabel,
    SymbolicLabelBase,
)
from ..utils.ordering import FullCommutativeHSOrder
from ..utils.singleton import Singleton, singleton_object
from .abstract_algebra import Expression, Operation
from .abstract_quantum_algebra import (
    QuantumAdjoint,
    QuantumDerivative,
    QuantumExpression,
    QuantumIndexedSum,
    QuantumPlus,
    QuantumSymbol,
    QuantumTimes,
    ScalarTimesQuantumExpression,
    _series_expand_combine_prod,
    ensure_local_space,
)
from .algebraic_properties import (
    accept_bras,
    assoc,
    assoc_indexed,
    basis_ket_zero_outside_hs,
    collect_summands,
    filter_neutral,
    indexed_sum_over_const,
    indexed_sum_over_kronecker,
    match_replace,
    match_replace_binary,
    orderby,
)
from .exceptions import OverlappingSpaces, SpaceTooLargeError, UnequalSpaces
from .hilbert_space_algebra import FullSpace, TrivialSpace
from .operator_algebra import Operator, OperatorPlus, PseudoInverse
from .scalar_algebra import ScalarExpression, ScalarValue, is_scalar

__all__ = [
    'BasisKet',
    'Bra',
    'BraKet',
    'CoherentStateKet',
    'State',
    'KetBra',
    'KetPlus',
    'KetSymbol',
    'LocalKet',
    'OperatorTimesKet',
    'ScalarTimesKet',
    'TensorKet',
    'TrivialKet',
    'ZeroKet',
    'KetIndexedSum',
    'StateDerivative',
]

__private__ = []  # anything not in __all__ must be in __private__


###############################################################################
# Algebraic properties
###############################################################################


class State(QuantumExpression, metaclass=ABCMeta):
    """Base class for states in a Hilbert space."""

    def _adjoint(self):
        if self.isket:
            return Bra(self)
        else:
            return self.ket

    @property
    def isket(self):
        """Whether the state represents a ket."""
        # We enforce that all sub-classes of Ket except Bra are normal
        # Hilbert space vectors. For example, KetPlus(Bra(...), Bra(...))
        # is disallowed, and is represented as Bra(KetPlus(.., ...)). Thus,
        # all State instances that are not directly an instance of Bra are
        # kets. Name of property 'isket' is taken from QuTiP
        return not isinstance(self, Bra)

    @property
    def isbra(self):
        """Whether the state represents a bra (adjoint ket)."""
        return isinstance(self, Bra)

    @property
    def bra(self):
        """The bra associated with a ket."""
        if self.isbra:
            return self
        else:
            return self._adjoint()

    @property
    def ket(self):
        """The ket associated with a bra."""
        if self.isket:
            return self
        else:
            return self._adjoint()

    def __mul__(self, other):
        # In the State algebra, any adjoint is a Bra
        # instance at the top level. To enforce this, we need some custom
        # __mul__ implementations, in particular for KetIndexedSums

        def check_if_sum(*args):
            return [isinstance(arg, KetIndexedSum) for arg in args]

        if isinstance(other, State):
            isket = (self.isket, other.isket)
            if isket == (True, True):
                # Ket * Ket
                is_sum = check_if_sum(self, other)
                if is_sum == [True, True]:
                    return QuantumIndexedSum.__mul__(self, other)
                elif is_sum == [True, False]:
                    return QuantumIndexedSum.__mul__(self, other)
                elif is_sum == [False, True]:
                    return QuantumIndexedSum.__rmul__(other, self)
                elif is_sum == [False, False]:
                    return TensorKet.create(self, other)
            elif isket == (True, False):
                # Ket * Bra
                is_sum = check_if_sum(self, other.ket)
                if is_sum == [True, True]:
                    other_ket = other.ket.make_disjunct_indices(self)
                    self_ket = self.make_disjunct_indices(other_ket)
                    new_term = self_ket.term * Bra(other_ket.term)
                    new_ranges = self_ket.ranges + other_ket.ranges
                    return new_term.__class__._indexed_sum_cls.create(
                        new_term, ranges=new_ranges
                    )
                elif is_sum == [True, False]:
                    return QuantumIndexedSum.__mul__(self, other)
                elif is_sum == [False, True]:
                    other_ket = other.ket.make_disjunct_indices(self)
                    new_term = self * Bra(other_ket.term)
                    return new_term.__class__._indexed_sum_cls.create(
                        new_term, ranges=other_ket.ranges
                    )
                elif is_sum == [False, False]:
                    return KetBra.create(self, other.ket)
            elif isket == (False, True):
                # Bra * Ket
                is_sum = check_if_sum(self.ket, other)
                if is_sum == [True, True]:
                    other = other.make_disjunct_indices(self.ket)
                    self_ket = self.ket.make_disjunct_indices(other)
                    new_term = Bra(self_ket.term) * other.term
                    new_ranges = self_ket.ranges + other.ranges
                    return new_term.__class__._indexed_sum_cls.create(
                        new_term, ranges=new_ranges
                    )
                elif is_sum == [True, False]:
                    self_ket = self.ket.make_disjunct_indices(other)
                    new_term = Bra(self_ket.term) * other
                    return new_term.__class__._indexed_sum_cls.create(
                        new_term, ranges=self_ket.ranges
                    )
                elif is_sum == [False, True]:
                    return QuantumIndexedSum.__rmul__(other, self)
                elif is_sum == [False, False]:
                    return BraKet.create(self.ket, other)
            elif isket == (False, False):
                # Bra * Bra
                return Bra.create(self.ket * other.ket)
        elif isinstance(other, Operator):
            if self.isbra:
                return Bra.create(other.adjoint() * self.ket)
        try:
            return super().__mul__(other)
        except AttributeError:
            return NotImplemented

    def __rmul__(self, other):
        if self.isket and isinstance(other, Operator):
            return OperatorTimesKet.create(other, self)
        elif self.isbra and is_scalar(other):
            return Bra(other.conjugate() * self.ket)
        try:
            return super().__rmul__(other)
        except AttributeError:
            return NotImplemented


###############################################################################
# Operator algebra elements
###############################################################################


class KetSymbol(QuantumSymbol, State):
    """Symbolic state.

    See {class}`.QuantumSymbol`.
    """

    _rx_label = re.compile(
        r'(^[+-]?\d+(/\d+)?$|' r'^[A-Za-z0-9+-]+([A-Za-z0-9()_,.+-=]+)?$)'
    )


class LocalKet(State, metaclass=ABCMeta):
    """A state on a {class}`.LocalSpace`.

    This does not include operations, even if these operations only involve
    states acting on the same local space.

    Arguments:

    - `args`: The positional arguments of the state, as defined by the
      subclass.
    - `hs`: The {class}`.LocalSpace` of the state, or an `int` or `str` label
      for an implicit Hilbert space.
    """

    def __init__(self, *args, hs):
        hs = ensure_local_space(hs, cls=self._default_hs_cls)
        self._hs = hs
        super().__init__(*args, hs=hs)

    @property
    def space(self):
        return self._hs

    @property
    def kwargs(self):
        return {'hs': self._hs}


@singleton_object
class ZeroKet(State, Expression, metaclass=Singleton):
    """`ZeroKet` constant (singleton) object for the null-state.

    This is the neutral element of state addition.
    """

    _order_index = 2

    @property
    def space(self):
        return FullSpace

    @property
    def args(self):
        return tuple()

    def _diff(self, sym):
        return self


@singleton_object
class TrivialKet(State, Expression, metaclass=Singleton):
    """`TrivialKet` constant (singleton) object.

    This is the neutral element under the state tensor-product.
    """

    _order_index = 2

    @property
    def space(self):
        return TrivialSpace

    def _adjoint(self):
        return Bra(TrivialKet)

    @property
    def args(self):
        return tuple()

    def _diff(self, sym):
        return ZeroKet


class BasisKet(LocalKet, KetSymbol):
    """Local basis state, identified by index or label.

    Basis kets are orthonormal, and the {meth}`.BasisKet.next` and
    {meth}`.BasisKet.prev` methods can be used to move between basis states.

    Arguments:

    - `label_or_index`: If `str`, the label of the basis state (must be an
      element of `hs.basis_labels`). If `int`, the (zero-based) index of the
      basis state. This works if `hs` has an unknown dimension. For a symbolic
      index, `label_or_index` can be an instance of an appropriate symbolic
      label class, e.g. {class}`.FockIndex` or {class}`.SpinIndex`.
    - `hs`: The {class}`.LocalSpace` in which the basis is defined, or an `int`
      or `str` label for an implicit Hilbert space.

    Raises:

    - {exc}`ValueError`: if `label_or_index` is not in the Hilbert space.
    - {exc}`TypeError`: if `label_or_index` is not of an appropriate type.
    - {exc}`.BasisNotSetError`: if `label_or_index` is a `str` but no basis is
      defined for `hs`.

    Basis states that are instantiated via a label or via an index are
    equivalent:

    ```python
    >>> hs = LocalSpace('tls', basis=('g', 'e'))
    >>> BasisKet('g', hs=hs) == BasisKet(0, hs=hs)
    True
    >>> print(ascii(BasisKet(0, hs=hs)))
    |g>^(tls)

    ```

    When instantiating the {class}`.BasisKet` via {meth}`~.Expression.create`,
    an integer label outside the range of the underlying Hilbert space results
    in a {obj}`.ZeroKet`:

    ```python
    >>> BasisKet.create(-1, hs=0)
    ZeroKet
    >>> BasisKet.create(2, hs=LocalSpace('tls', dimension=2))
    ZeroKet

    ```

    The same applies if a substitution evaluates a symbolic label to a state
    outside of the Hilbert space:

    ```python
    >>> i = symbols('i', cls=IdxSym)
    >>> hs = SpinSpace('s', spin=1)
    >>> BasisKet(SpinIndex(i, hs), hs=hs).substitute({i: 2})
    ZeroKet

    ```
    """

    simplifications = [basis_ket_zero_outside_hs]

    def __init__(self, label_or_index, *, hs):
        hs = ensure_local_space(hs, cls=self._default_hs_cls)
        label, ind = hs._unpack_basis_label_or_index(label_or_index)
        self._index = ind
        super().__init__(label, hs=hs)

    def _substitute(self, var_map, safe=False):
        if not safe and self not in var_map:
            if self.space._evaluates_outside(self.label, var_map):
                return ZeroKet
        return super()._substitute(var_map, safe=safe)

    @property
    def args(self):
        """Tuple containing `label_or_index` as its only element."""
        if self.space.has_basis or isinstance(self.label, SymbolicLabelBase):
            return (self.label,)
        else:
            return (self.index,)

    @property
    def index(self):
        """The index of the state in the Hilbert space basis.

        ```python
        >>> hs = LocalSpace('tls', basis=('g', 'e'))
        >>> BasisKet('g', hs=hs).index
        0
        >>> BasisKet('e', hs=hs).index
        1
        >>> BasisKet(1, hs=hs).index
        1

        ```

        For a {class}`.BasisKet` with an indexed label, this may return a SymPy
        expression:

        ```python
        >>> hs = SpinSpace('s', spin='3/2')
        >>> i = symbols('i', cls=IdxSym)
        >>> lbl = SpinIndex(i/2, hs)
        >>> ket = BasisKet(lbl, hs=hs)
        >>> ket.index
        i/2 + 3/2

        ```
        """
        return self._index

    def next(self, n=1):
        """Move up by `n` steps in the Hilbert space.

        ```python
        >>> hs =  LocalSpace('tls', basis=('g', 'e'))
        >>> ascii(BasisKet('g', hs=hs).next())
        '|e>^(tls)'
        >>> ascii(BasisKet(0, hs=hs).next())
        '|e>^(tls)'

        ```

        We can also go multiple steps:

        ```python
        >>> hs =  LocalSpace('ten', dimension=10)
        >>> ascii(BasisKet(0, hs=hs).next(2))
        '|2>^(ten)'

        ```

        An increment that leads out of the Hilbert space returns
        {obj}`.ZeroKet`:

        ```python
        >>> BasisKet(0, hs=hs).next(10)
        ZeroKet

        ```
        """
        if isinstance(self.label, SymbolicLabelBase):
            next_label = self.space.next_basis_label_or_index(self.label, n)
            return BasisKet(next_label, hs=self.space)
        else:
            try:
                next_index = self.space.next_basis_label_or_index(
                    self.index, n
                )
                return BasisKet(next_index, hs=self.space)
            except IndexError:
                return ZeroKet

    def prev(self, n=1):
        """Move down by `n` steps in the Hilbert space, cf.
        {meth}`.BasisKet.next`.

        ```python
        >>> hs =  LocalSpace('3l', basis=('g', 'e', 'r'))
        >>> ascii(BasisKet('r', hs=hs).prev(2))
        '|g>^(3l)'
        >>> BasisKet('r', hs=hs).prev(3)
        ZeroKet

        ```
        """
        return self.next(n=-n)


class CoherentStateKet(LocalKet):
    r"""Local coherent state, labeled by a complex amplitude $\alpha$.

    $$
    \ket{\alpha}
    = \exp\left[ \alpha \Op{a}^\dagger - \alpha^* \Op{a} \right] \ket{0}
    = \Op{D}(\alpha) \ket{0}
    $$

    where $\Op{D}$ is the displacement operator, see {class}`.Displace`.

    Arguments:

    - `ampl`: The coherent displacement amplitude $\alpha$.
    - `hs`: The {class}`.LocalSpace` degree of freedom, or an `int` or `str`
      label for an implicit Hilbert space.

    Raises:

    - {exc}`TypeError`: if `hs` is a {class}`.SpinSpace`, whose basis states
      are not Fock states.
    """

    _rx_label = re.compile('^.*$')

    def __init__(self, ampl, *, hs):
        from qalgebra.library.spin_algebra import SpinSpace

        self._ampl = ampl
        super().__init__(ampl, hs=hs)
        if isinstance(self.space, SpinSpace):
            raise TypeError(
                "hs %s of a CoherentStateKet must not be an instance of "
                "SpinSpace" % self.space
            )

    @property
    def args(self):
        return (self._ampl,)

    @property
    def ampl(self):
        r"""The coherent displacement amplitude $\alpha$."""
        return self._ampl

    def _diff(self, sym):
        ampl = ScalarValue.create(self._ampl)
        return self._diff_ampl(sym, ampl.diff(sym), ampl.conjugate().diff(sym))

    def _diff_via_adjoint(self, sym):
        ampl = ScalarValue.create(self._ampl)
        return self._diff_ampl(
            sym,
            ampl.conjugate().diff(sym).conjugate(),
            ampl.diff(sym).conjugate(),
        )

    def _diff_ampl(self, sym, d_ampl, d_ampl_cc):
        """Derivative for the given derivatives of the amplitude and of its
        complex conjugate.
        """
        from qalgebra.library.fock_operators import Create

        hs = self.space
        if sym in hs.free_symbols:
            return StateDerivative(self, derivs={sym: 1})
        # The exponent of the displacement operator does not commute with its
        # derivative, so this differentiates the normal-ordered form
        # `exp(-|ampl|^2 / 2) * exp(ampl * Create) * |0>`
        ampl = ScalarValue.create(self._ampl)
        d_exponent = (
            d_ampl * Create(hs=hs)
            - (d_ampl * ampl.conjugate() + ampl * d_ampl_cc) / 2
        )
        return d_exponent * self

    def _series_expand(self, param, about, order):
        about_scalar = ScalarValue.create(about)
        about_is_real = about_scalar.conjugate() == about_scalar
        if param in self.space.free_symbols or (
            param.is_extended_real and about_is_real
        ):
            return super()._series_expand(param, about, order)
        # The derivative of the conjugate of the amplitude is only known for a
        # real symbol, so we expand in the (real) distance from `about`
        distance = sympy.Dummy(real=True)
        shifted = self.substitute({param: about + distance})
        return shifted._series_expand(distance, 0, order)

    def to_fock_representation(self, index_symbol='n', max_terms=None):
        """Return the coherent state written out as an indexed sum over Fock
        basis states.

        Arguments:

        - `index_symbol`: The summation index, as an {class}`.IdxSym` or the
          name of the symbol. It is primed if the state already contains the
          same symbol.
        - `max_terms`: The number of terms in the sum. If None, sum over the
          entire Fock space.
        """
        phase_factor = sympy.exp(
            sympy.Rational(-1, 2) * self.ampl * self.ampl.conjugate()
        )
        if not isinstance(index_symbol, IdxSym):
            index_symbol = IdxSym(index_symbol)
        while index_symbol in self.free_symbols:
            index_symbol = index_symbol.incr_primed()
        n = index_symbol
        if max_terms is None:
            index_range = IndexOverFockSpace(n, hs=self._hs)
        else:
            index_range = IndexOverRange(n, 0, max_terms - 1)
        term = (self.ampl**n / sympy.sqrt(sympy.factorial(n))) * BasisKet(
            FockIndex(n), hs=self._hs
        )
        return phase_factor * KetIndexedSum(term, ranges=[index_range])


###############################################################################
# Algebra Operations
###############################################################################


class KetPlus(State, QuantumPlus):
    """Sum of states.

    Arguments:

    - `operands`: The kets to sum over. They must all be in the same Hilbert
      space.
    """

    _neutral_element = ZeroKet
    _binary_rules = OrderedDict()
    simplifications = [
        accept_bras,
        assoc,
        orderby,
        collect_summands,
        orderby,  # combined terms have a new coefficient
        match_replace_binary,
    ]

    order_key = FullCommutativeHSOrder

    def __init__(self, *operands):
        _check_kets(*operands, same_space=True)
        super().__init__(*operands)


class TensorKet(State, QuantumTimes):
    """A tensor product of kets.

    Each ket must belong to a different degree of freedom
    ({class}`.LocalSpace`).

    Arguments:

    - `operands`: The kets to multiply.
    """

    _binary_rules = OrderedDict()
    _neutral_element = TrivialKet
    simplifications = [
        accept_bras,
        assoc,
        orderby,
        filter_neutral,
        match_replace_binary,
    ]

    order_key = FullCommutativeHSOrder

    def __init__(self, *operands):
        _check_kets(*operands, disjunct_space=True)
        super().__init__(*operands)

    @classmethod
    def create(cls, *ops):
        """Instantiate the tensor product while applying simplification rules.

        The product is {obj}`.ZeroKet` if any of the operands is
        {obj}`.ZeroKet`.
        """
        if any(o == ZeroKet for o in ops):
            return ZeroKet
        return super().create(*ops)


class ScalarTimesKet(State, ScalarTimesQuantumExpression):
    """Product of a {class}`.Scalar` coefficient and a ket.

    Arguments:

    - `coeff`: The coefficient.
    - `term`: The ket that is multiplied.
    """

    _rules = OrderedDict()
    simplifications = [
        match_replace,
    ]

    @classmethod
    def create(cls, coeff, term):
        """Instantiate the product while applying simplification rules.

        If `term` is a bra, the result is a {class}`.Bra`.
        """
        if term.isbra:
            scalar_times_ket = coeff.conjugate() * term.ket
            return Bra.create(scalar_times_ket)
        return super().create(coeff, term)

    def __init__(self, coeff, term):
        _check_kets(term)
        super().__init__(coeff, term)


class OperatorTimesKet(State, Operation):
    """Product of an operator and a state.

    Arguments:

    - `operator`: The {class}`.Operator` to apply.
    - `ket`: The ket to which to apply the `operator`.

    Raises:

    - {exc}`.SpaceTooLargeError`: if the Hilbert space of the `operator` is not
      contained in the Hilbert space of the `ket`.

    If the Hilbert spaces have symbolic labels, the exception is raised only if
    the Hilbert space of the `operator` is not contained in that of the `ket`
    for any value of the labels. Otherwise, the product remains unevaluated
    until the labels are substituted:

    ```python
    >>> i, j = symbols('i, j', cls=IdxSym)
    >>> hs_i, hs_j = LocalSpace(StrLabel(i)), LocalSpace(StrLabel(j))
    >>> ket = BasisKet(1, hs=hs_i) * BasisKet(1, hs=hs_j)
    >>> expr = LocalSigma(0, 1, hs=2) * ket
    >>> print(ascii(expr))
    |0><1|^(2) |1,1>^(i*j)
    >>> print(ascii(expr.substitute({i: 1, j: 2})))
    |1,0>^(1*2)
    >>> print(ascii(expr.substitute({i: 2, j: 3})))
    |0,1>^(2*3)

    ```
    """

    _rules = OrderedDict()
    simplifications = [match_replace]

    def __init__(self, operator, ket):
        _check_kets(ket)
        if not _may_contain(ket.space, operator.space):
            raise SpaceTooLargeError(
                str(operator.space) + " <!= " + str(ket.space)
            )
        super().__init__(operator, ket)

    @property
    def space(self):
        return self.operands[1].space

    @property
    def operator(self):
        """The operator that is applied to the ket."""
        return self.operands[0]

    @property
    def ket(self):
        """The ket to which the operator is applied."""
        return self.operands[1]

    def _expand(self):
        c, t = self.operands
        ct = c.expand()
        et = t.expand()
        if isinstance(et, KetPlus):
            if isinstance(ct, OperatorPlus):
                return sum(
                    (cto * eto for eto in et.operands for cto in ct.operands),
                    ZeroKet,
                )
            else:
                return sum((c * eto for eto in et.operands), ZeroKet)
        elif isinstance(ct, OperatorPlus):
            return sum((cto * et for cto in ct.operands), ZeroKet)
        return ct * et

    def _diff(self, sym):
        t1 = self.operator.diff(sym) * self.ket
        t2 = self.operator * self.ket.diff(sym)
        return t1 + t2

    def _diff_via_adjoint(self, sym):
        t1 = self.operator._diff_via_adjoint(sym) * self.ket
        t2 = self.operator * self.ket._diff_via_adjoint(sym)
        return t1 + t2

    def _series_expand(self, param, about, order):
        ce = self.operator.series_expand(param, about, order)
        te = self.ket.series_expand(param, about, order)
        return _series_expand_combine_prod(ce, te, order)


class StateDerivative(QuantumDerivative, State):
    """Symbolic partial derivative of a state.

    See {class}`.QuantumDerivative`.
    """

    # The adjoint of any ket is a Bra instance at the top level
    _adjoint = State._adjoint


class Bra(State, QuantumAdjoint):
    """The associated dual/adjoint state for any ket.

    Arguments:

    - `ket`: The {class}`.State` to take the adjoint of. It must not be a
      {class}`.Bra` instance.
    """

    def __init__(self, ket):
        if ket.isbra:
            raise TypeError("ket cannot be a Bra instance")
        super().__init__(ket)

    @property
    def ket(self):
        """The original {class}`.State`."""
        return self.operands[0]

    @property
    def bra(self):
        return self

    operand = ket

    @property
    def isket(self):
        """False, by definition."""
        return False

    @property
    def isbra(self):
        """True, by definition."""
        return True

    def _adjoint(self):
        return self.ket

    @property
    def label(self):
        """The label of the associated ket."""
        return self.ket.label

    def __add__(self, other):
        if isinstance(other, Bra):
            return Bra.create(self.ket + other.ket)
        return NotImplemented

    def __sub__(self, other):
        if isinstance(other, Bra):
            return Bra.create(self.ket - other.ket)
        return NotImplemented

    def __truediv__(self, other):
        if is_scalar(other):
            return Bra.create(self.ket / other.conjugate())
        return NotImplemented


class BraKet(ScalarExpression, Operation):
    r"""The symbolic inner product between two states.

    This mathematically corresponds to

    $$
    \langle b | k \rangle
    $$

    which we define to be linear in the state $k$ and anti-linear in $b$.

    Arguments:

    - `bra`: The anti-linear {class}`.State` argument. Note that this is *not*
      a {class}`.Bra` instance.
    - `ket`: The linear {class}`.State` argument.
    """

    _rules = OrderedDict()
    _space = TrivialSpace
    simplifications = [match_replace]

    def __init__(self, bra, ket):
        _check_kets(bra, ket, same_space=True)
        super().__init__(bra, ket)

    @property
    def ket(self):
        """The ket of the braket."""
        return self.operands[1]

    @property
    def bra(self):
        """The bra of the braket ({class}`.Bra` instance)."""
        return Bra(self.operands[0])

    def _diff(self, sym):
        bra, ket = self.operands
        t1 = self.__class__.create(Bra(bra).diff(sym).ket, ket)
        t2 = self.__class__.create(bra, ket.diff(sym))
        return t1 + t2

    def _adjoint(self):
        return BraKet.create(*reversed(self.operands))

    def _expand(self):
        b, k = self.operands
        be, ke = b.expand(), k.expand()
        besummands = be.operands if isinstance(be, KetPlus) else (be,)
        kesummands = ke.operands if isinstance(ke, KetPlus) else (ke,)
        return sum(
            BraKet.create(bes, kes) for bes in besummands for kes in kesummands
        )

    def _series_expand(self, param, about, order):
        be = self.bra.series_expand(param, about, order)
        ke = self.ket.series_expand(param, about, order)
        return _series_expand_combine_prod(be, ke, order)


class KetBra(Operator, Operation):
    """Outer product of two states.

    Arguments:

    - `ket`: The {class}`.State` that is the left factor in the product.
    - `bra`: The {class}`.State` that is the right factor in the product. Note
      that this is *not* a {class}`.Bra` instance.
    """

    _rules = OrderedDict()
    simplifications = [match_replace]

    def __init__(self, ket, bra):
        _check_kets(ket, bra, same_space=True)
        super().__init__(ket, bra)

    @property
    def ket(self):
        """The left factor in the product."""
        return self.operands[0]

    @property
    def bra(self):
        """The co-state right factor in the product.

        This is a {class}`.Bra` instance (unlike the `bra` given to the
        constructor).
        """
        return Bra(self.operands[1])

    @property
    def space(self):
        """The Hilbert space of the states being multiplied."""
        return self.operands[0].space

    def _adjoint(self):
        return KetBra.create(*reversed(self.operands))

    def _pseudo_inverse(self):
        return PseudoInverse(self)

    def _diff(self, sym):
        ket, bra = self.operands
        t1 = self.__class__.create(ket.diff(sym), bra)
        t2 = self.__class__.create(ket, Bra(bra).diff(sym).ket)
        return t1 + t2

    def _expand(self):
        k, b = self.ket, self.bra.ket
        be, ke = b.expand(), k.expand()
        kesummands = ke.operands if isinstance(ke, KetPlus) else (ke,)
        besummands = be.operands if isinstance(be, KetPlus) else (be,)
        res_summands = []
        for k, b in cartesian_product(kesummands, besummands):
            res_summands.append(KetBra.create(k, b))
        return OperatorPlus.create(*res_summands)

    def _series_expand(self, param, about, order):
        ke = self.ket.series_expand(param, about, order)
        be = self.bra.series_expand(param, about, order)
        return _series_expand_combine_prod(ke, be, order)


class KetIndexedSum(State, QuantumIndexedSum):
    """Indexed sum over kets.

    Arguments:

    - `term`: The ket to sum over.
    - `ranges`: A tuple of index ranges, e.g. {class}`.IndexOverFockSpace`
      instances.
    """

    # Must inherit from State first, so that proper __mul__ is used

    _rules = OrderedDict()
    simplifications = [
        assoc_indexed,
        indexed_sum_over_kronecker,
        indexed_sum_over_const,
        match_replace,
    ]

    @classmethod
    def create(cls, term, *, ranges):
        """Instantiate the indexed sum while applying simplification rules.

        If `term` is a bra, the result is a {class}`.Bra`.
        """
        if term.isbra:
            return Bra.create(KetIndexedSum.create(term.ket, ranges=ranges))
        else:
            return super().create(term, ranges=ranges)

    def __init__(self, term, *, ranges):
        _check_kets(term)
        super().__init__(term, ranges=ranges)


def _check_kets(*ops, same_space=False, disjunct_space=False):
    """Check that all operands are kets, optionally from the same or from
    disjunct Hilbert spaces.
    """
    if not all([(isinstance(o, State) and o.isket) for o in ops]):
        raise TypeError("All operands must be Kets")
    if same_space:
        if not len({o.space for o in ops if o is not ZeroKet}) == 1:
            raise UnequalSpaces(str(ops))
    if disjunct_space:
        spc = TrivialSpace
        for o in ops:
            if o.space & spc > TrivialSpace:
                raise OverlappingSpaces(str(ops))
            spc *= o.space


def _may_contain(space, other):
    """Check whether the Hilbert space `space` contains `other`.

    Also return True if this depends on the value of a symbolic label.
    """
    if other <= space:
        return True
    if other is FullSpace or space is TrivialSpace:
        return False
    if space._known_factors is None:
        return True
    # every other factor must be able to match one of the known factors
    missing = (other / space).local_factors
    return all(isinstance(ls.label, StrLabel) for ls in missing)


State._zero = ZeroKet
State._one = TrivialKet
State._base_cls = State
State._scalar_times_expr_cls = ScalarTimesKet
State._plus_cls = KetPlus
State._times_cls = TensorKet
State._adjoint_cls = Bra
State._indexed_sum_cls = KetIndexedSum
State._derivative_cls = StateDerivative

# The adjoint of a ket is never simplified to a ket, so bras have their own
# neutral elements
Bra._zero = Bra(ZeroKet)
Bra._one = Bra(TrivialKet)
