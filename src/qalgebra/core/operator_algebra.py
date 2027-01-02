"""Classes and functions to define and manipulate symbolic operator
expressions.

For more details, see {ref}`operator_algebra`.

For a list of all properties and methods of an operator object, see the
documentation for the basic {class}`.Operator` class.
"""

import re
from abc import ABCMeta, abstractmethod
from collections import OrderedDict, defaultdict
from itertools import product as cartesian_product

from sympy import sympify

from ..pattern_matching import pattern, pattern_head, wc
from ..utils.indices import FockIndex, IdxSym, SymbolicLabelBase
from ..utils.ordering import FullCommutativeHSOrder, split_off_right
from ..utils.properties_for_args import properties_for_args
from ..utils.singleton import Singleton, singleton_object
from .abstract_quantum_algebra import (
    QuantumAdjoint,
    QuantumDerivative,
    QuantumExpression,
    QuantumIndexedSum,
    QuantumOperation,
    QuantumPlus,
    QuantumSymbol,
    QuantumTimes,
    ScalarTimesQuantumExpression,
    SingleQuantumOperation,
    ensure_local_space,
)
from .algebraic_properties import (
    _get_binary_replacement,
    assoc,
    assoc_indexed,
    collect_summands,
    commutator_order,
    delegate_to_method,
    disjunct_hs_zero,
    filter_neutral,
    implied_local_space,
    indexed_sum_over_const,
    indexed_sum_over_kronecker,
    match_replace,
    match_replace_binary,
    orderby,
    reorder,
    scalars_to_op,
)
from .exceptions import CannotSimplify
from .hilbert_space_algebra import (
    FullSpace,
    HilbertSpace,
    LocalSpace,
    ProductSpace,
    TrivialSpace,
)
from .scalar_algebra import Scalar, ScalarValue, is_scalar

sympyOne = sympify(1)

# for hilbert space dimensions less than or equal to this,
# compute numerically PseudoInverse and NullSpaceProjector representations
DENSE_DIMENSION_LIMIT = 1000

__all__ = [
    'Adjoint',
    'LocalOperator',
    'LocalSigma',
    'NullSpaceProjector',
    'Operator',
    'OperatorPlus',
    'OperatorPlusMinusCC',
    'OperatorSymbol',
    'OperatorTimes',
    'OperatorTrace',
    'PseudoInverse',
    'ScalarTimesOperator',
    'LocalProjector',
    'adjoint',
    'rewrite_with_operator_pm_cc',
    'decompose_space',
    'factor_coeff',
    'factor_for_trace',
    'get_coeffs',
    'II',
    'IdentityOperator',
    'ZeroOperator',
    'OperatorDerivative',
    'Commutator',
    'OperatorIndexedSum',
    'tr',
]

__private__ = []
# anything not in __all__ must be in __private__


###############################################################################
# Abstract base classes
###############################################################################


class Operator(QuantumExpression, metaclass=ABCMeta):
    """Base class for all quantum operators."""

    def pseudo_inverse(self):
        r"""Return the pseudo-inverse $\Op{X}^+$ of the operator $\Op{X}$.

        It is defined via the relationship

        $$
        \begin{aligned}
        \Op{X} \Op{X}^+ \Op{X} &= \Op{X} \\
        \Op{X}^+ \Op{X} \Op{X}^+ &= \Op{X}^+ \\
        (\Op{X}^+ \Op{X})^\dagger &= \Op{X}^+ \Op{X} \\
        (\Op{X} \Op{X}^+)^\dagger &= \Op{X} \Op{X}^+
        \end{aligned}
        $$
        """
        return self._pseudo_inverse()

    @abstractmethod
    def _pseudo_inverse(self):
        raise NotImplementedError(self.__class__.__name__)

    def expand_in_basis(self, basis_states=None, hermitian=False):
        """Write the operator as an expansion into all
        {class}`KetBras <.KetBra>` spanned by `basis_states`.

        Arguments:

        - `basis_states`: List of basis states ({class}`.State` instances) into
          which to expand the operator. If None, use the `basis_states` of the
          operator's Hilbert space.
        - `hermitian`: If True, assume that the operator is Hermitian, and
          represent all elements in the lower triangle of the expansion via
          {class}`.OperatorPlusMinusCC`. This is meant to enhance readability.

        Raises:

        - {exc}`.BasisNotSetError`: if `basis_states` is None and the
          operator's Hilbert space has no well-defined basis.

        For example:

        ```python
        >>> hs = LocalSpace(1, basis=('g', 'e'))
        >>> op = LocalSigma('g', 'e', hs=hs) + LocalSigma('e', 'g', hs=hs)
        >>> print(ascii(op, sig_as_ketbra=False))
        sigma_e,g^(1) + sigma_g,e^(1)
        >>> print(ascii(op.expand_in_basis()))
        |e><g|^(1) + |g><e|^(1)
        >>> print(ascii(op.expand_in_basis(hermitian=True)))
        |g><e|^(1) + c.c.

        ```
        """
        # fmt: off
        from qalgebra.core.state_algebra import KetBra  # isort:skip
        # KetBra is imported locally to avoid circular imports
        # fmt: on
        if basis_states is None:
            basis_states = list(self.space.basis_states)
        else:
            basis_states = list(basis_states)
        diag_terms = []
        terms = []
        for i, ket_i in enumerate(basis_states):
            for j, ket_j in enumerate(basis_states):
                if i > j and hermitian:
                    continue
                op_ij = (ket_i.dag() * self * ket_j).expand()
                ketbra = KetBra(ket_i, ket_j)
                term = op_ij * ketbra
                if term is not ZeroOperator:
                    if i == j:
                        diag_terms.append(op_ij * ketbra)
                    else:
                        terms.append(op_ij * ketbra)
        if hermitian:
            res = OperatorPlus.create(*diag_terms)
            if len(terms) > 0:
                res = res + OperatorPlusMinusCC(OperatorPlus.create(*terms))
            return res
        else:
            return OperatorPlus.create(*diag_terms) + OperatorPlus.create(
                *terms
            )


class LocalOperator(Operator, metaclass=ABCMeta):
    """Base class for "known" operators on a {class}`.LocalSpace`.

    All {class}`.LocalOperator` instances have known algebraic properties and a
    fixed associated identifier (symbol) that is used when printing that
    operator. A custom identifier can be used through the `local_identifiers`
    parameter of the associated {class}`.LocalSpace`. For example:

    ```python
    >>> hs1_custom = LocalSpace(1, local_identifiers={'Destroy': 'b'})
    >>> b = Destroy(hs=hs1_custom)
    >>> ascii(b)
    'b^(1)'

    ```

    It is recommended that subclasses use the
    `qalgebra.utils.properties_for_args.properties_for_args` class decorator if
    they define any positional arguments (via the `_arg_names` class
    attribute).

    Arguments:

    - `args`: The positional arguments of the operator. Their number must match
      the `_arg_names` class attribute.
    - `hs`: The {class}`.LocalSpace` on which the operator acts, or an `int` or
      `str` label for an implicit Hilbert space.
    """

    simplifications = [
        implied_local_space(keys=['hs']),
    ]

    _identifier = None  # must be overridden by subclasses!
    _dagger = False  #: do representations include a dagger?
    _arg_names = ()  #: names of args that can be passed to __init__
    _scalar_args = True  #: convert args to Scalar?
    _hs_cls = LocalSpace  #: allowed type of `hs`
    _rx_identifier = re.compile('^[A-Za-z][A-Za-z0-9]*(_[A-Za-z0-9().+-]+)?$')

    def __init__(self, *args, hs):
        if len(args) != len(self._arg_names):
            raise ValueError(
                "expected %d arguments, gotten %d"
                % (len(self._arg_names), len(args))
            )
        if self._scalar_args:
            args = [ScalarValue.create(arg) for arg in args]
        for i, arg_name in enumerate(self._arg_names):
            self.__dict__['_%s' % arg_name] = args[i]
        hs = ensure_local_space(hs, cls=self._hs_cls)
        self._hs = hs
        if self._identifier is None:
            raise TypeError(
                r"Can't instantiate abstract class %s with undefined "
                r"_identifier" % self.__class__.__name__
            )
        self._args = args
        super().__init__(*args, hs=hs)

    @property
    def space(self):
        """Hilbert space of the operator ({class}`.LocalSpace` instance)."""
        return self._hs

    @property
    def args(self):
        """The positional arguments used for instantiating the operator."""
        return tuple(self._args)

    @property
    def kwargs(self):
        """The keyword arguments used for instantiating the operator."""
        return OrderedDict([('hs', self._hs)])

    @property
    def identifier(self):
        """The identifier (symbol) that is used when printing the operator.

        A custom identifier can be used through the `local_identifiers`
        parameter of the associated {class}`.LocalSpace`. For example:

        ```python
        >>> a = Destroy(hs=1)
        >>> a.identifier
        'a'
        >>> hs1_custom = LocalSpace(1, local_identifiers={'Destroy': 'b'})
        >>> b = Destroy(hs=hs1_custom)
        >>> b.identifier
        'b'
        >>> ascii(b)
        'b^(1)'

        ```
        """

        identifier = self._hs._local_identifiers.get(
            self.__class__.__name__, self._identifier
        )
        if not self._rx_identifier.match(identifier):
            raise ValueError(
                "identifier '%s' does not match pattern '%s'"
                % (identifier, self._rx_identifier.pattern)
            )
        return identifier

    def _diff(self, sym):
        return OperatorDerivative(self, derivs={sym: 1})

    def _simplify_scalar(self, func):
        if self._scalar_args:
            args = [arg.simplify_scalar(func=func) for arg in self.args]
            return self.create(*args, hs=self.space)
        else:
            return super()._simplify_scalar(func=func)


###############################################################################
# Operator algebra elements
###############################################################################


class OperatorSymbol(QuantumSymbol, Operator):
    """Symbolic operator.

    See {class}`.QuantumSymbol`.
    """

    def _pseudo_inverse(self):
        return PseudoInverse(self)


@singleton_object
class IdentityOperator(Operator, metaclass=Singleton):
    """`IdentityOperator` constant (singleton) object.

    This is the neutral element of operator multiplication.
    """

    _order_index = 2

    @property
    def space(self):
        """The Hilbert space of the operator, always {obj}`.TrivialSpace`."""
        return TrivialSpace

    @property
    def args(self):
        return tuple()

    def _diff(self, sym):
        return ZeroOperator

    def _adjoint(self):
        return self

    def _pseudo_inverse(self):
        return self


II = IdentityOperator
"""Alias for {obj}`.IdentityOperator`."""


@singleton_object
class ZeroOperator(Operator, metaclass=Singleton):
    """`ZeroOperator` constant (singleton) object.

    This is the neutral element of operator addition.
    """

    _order_index = 2

    @property
    def space(self):
        """The Hilbert space of the operator, always {obj}`.TrivialSpace`."""
        return TrivialSpace

    @property
    def args(self):
        return tuple()

    def _diff(self, sym):
        return self

    def _adjoint(self):
        return self

    def _pseudo_inverse(self):
        return self


@properties_for_args
class LocalSigma(LocalOperator):
    r"""Level flip operator between two levels of a {class}`.LocalSpace`.

    $$
    \Op{\sigma}_{jk}^{\rm hs} =
    \left| j\right\rangle_{\rm hs} \left \langle k \right |_{\rm hs}
    $$

    For $j=k$, this becomes a projector $\Op{P}_k$ onto the eigenstate
    $\ket{k}$.

    Arguments:

    - `j`: The label or index identifying $\ket{j}$. It is available as the
      property `j`.
    - `k`: The label or index identifying $\ket{k}$. It is available as the
      property `k`.
    - `hs`: The {class}`.LocalSpace` on which the operator acts. If an `int` or
      a `str`, an implicit Hilbert space will be constructed as a subclass of
      {class}`.LocalSpace`, as configured by {func}`.init_algebra`.

    Raises:

    - {exc}`ValueError`: if `j` or `k` are invalid values for the given `hs`.

    The parameters `j` and `k` may be an integer or a string. A string refers
    to the label of an eigenstate in the basis of `hs`, which needs to be set.
    An integer refers to the (zero-based) index of an eigenstate of the Hilbert
    space. This works even if `hs` has an unknown dimension. Assuming the
    Hilbert space has a defined basis, using integer or string labels is
    equivalent:

    ```python
    >>> hs = LocalSpace('tls', basis=('g', 'e'))
    >>> LocalSigma(0, 1, hs=hs) == LocalSigma('g', 'e', hs=hs)
    True

    ```

    The parameters may also be symbolic labels, such as {class}`.FockIndex`. If
    a substitution evaluates a symbolic label to a state outside of the Hilbert
    space, the result is the {obj}`.ZeroOperator`:

    ```python
    >>> i = symbols('i', cls=IdxSym)
    >>> print(ascii(LocalSigma(FockIndex(i), 0, hs=hs).substitute({i: 1})))
    |e><g|^(tls)
    >>> LocalSigma(FockIndex(i), 0, hs=hs).substitute({i: 2})
    ZeroOperator

    ```

    Printers should represent this operator either in braket notation, or using
    the operator identifier:

    ```python
    >>> LocalSigma(0, 1, hs=0).identifier
    'sigma'

    ```

    For `j == k`, an alternative (fixed) identifier may be used:

    ```python
    >>> LocalSigma(0, 0, hs=0)._identifier_projector
    'Pi'

    ```
    """

    _identifier = "sigma"
    _identifier_projector = "Pi"
    _rx_identifier = re.compile('^[A-Za-z][A-Za-z0-9]*$')
    _arg_names = ('j', 'k')
    _scalar_args = False  # args are labels, not scalar coefficients
    _rules = OrderedDict()
    simplifications = [
        implied_local_space(keys=['hs']),
        match_replace,
    ]

    def __init__(self, j, k, *, hs):
        if isinstance(hs, (str, int)):
            hs = self._default_hs_cls(hs)
        hs._unpack_basis_label_or_index(j)  # for applying checks only ...
        hs._unpack_basis_label_or_index(k)  # ... (disregard returned tuple)
        if hs.has_basis:
            # normalize integer i/j to str label, if possible
            if isinstance(j, int):
                j = hs.basis_labels[j]
            if isinstance(k, int):
                k = hs.basis_labels[k]
        super().__init__(j, k, hs=hs)

    def _substitute(self, var_map, safe=False):
        if not safe and self not in var_map:
            for label in (self.j, self.k):
                if self.space._evaluates_outside(label, var_map):
                    return ZeroOperator
        return super()._substitute(var_map, safe=safe)

    @property
    def args(self):
        """The two eigenstate labels `j` and `k` that the operator connects."""
        return self.j, self.k

    @property
    def index_j(self):
        """The (zero-based) index of the label `j` in the basis.

        If `j` is an integer or a symbolic label, it is returned unchanged.
        """
        if isinstance(self.j, (int, SymbolicLabelBase)):
            return self.j
        else:
            try:
                return self.space.basis_labels.index(self.j)
            except ValueError:
                raise ValueError(
                    "%r is not one of the basis labels %r"
                    % (self.j, self.space.basis_labels)
                )

    @property
    def index_k(self):
        """The (zero-based) index of the label `k` in the basis.

        If `k` is an integer or a symbolic label, it is returned unchanged.
        """
        if isinstance(self.k, (int, SymbolicLabelBase)):
            return self.k
        else:
            try:
                return self.space.basis_labels.index(self.k)
            except ValueError:
                raise ValueError(
                    "%r is not one of the basis labels %r"
                    % (self.k, self.space.basis_labels)
                )

    def raise_jk(self, j_incr=0, k_incr=0):
        r"""Return a new {class}`.LocalSigma` instance with incremented `j` and
        `k`, on the same Hilbert space.

        $$
        \Op{\sigma}_{jk}^{\rm hs} \rightarrow \Op{\sigma}_{j'k'}^{\rm hs}
        $$

        This is the result of multiplying $\Op{\sigma}_{jk}^{\rm hs}$ with any
        raising or lowering operators.

        If $j'$ or $k'$ are outside the Hilbert space ${\rm hs}$, the result is
        the {obj}`.ZeroOperator`.

        Arguments:

        - `j_incr`: The increment (`int`) between labels $j$ and $j'$.
        - `k_incr`: The increment (`int`) between labels $k$ and $k'$.

        Both increments may be negative.
        """
        try:
            if isinstance(self.j, int):
                new_j = self.j + j_incr
            else:  # str
                new_j = self.space.next_basis_label_or_index(self.j, j_incr)
            if isinstance(self.k, int):
                new_k = self.k + k_incr
            else:  # str or SymbolicLabelBase
                new_k = self.space.next_basis_label_or_index(self.k, k_incr)
            return LocalSigma.create(new_j, new_k, hs=self.space)
        except (IndexError, ValueError):
            return ZeroOperator

    def _adjoint(self):
        return LocalSigma(j=self.k, k=self.j, hs=self.space)

    def _pseudo_inverse(self):
        return self._adjoint()


def LocalProjector(j, *, hs):
    """A projector onto a specific level of a {class}`.LocalSpace`.

    Arguments:

    - `j`: The label or index (`str` or `int`) identifying the state onto which
      to project.
    - `hs`: The Hilbert space on which the operator acts, see
      {class}`.LocalSigma`.

    Returns a {class}`.LocalSigma` instance.
    """
    return LocalSigma(j, j, hs=hs)


###############################################################################
# Algebra Operations
###############################################################################


class OperatorPlus(QuantumPlus, Operator):
    """Sum of operators."""

    _neutral_element = ZeroOperator
    _binary_rules = OrderedDict()
    simplifications = [
        assoc,
        scalars_to_op,
        orderby,
        collect_summands,
        orderby,  # combined terms have a new coefficient
        match_replace_binary,
    ]

    def _pseudo_inverse(self):
        return PseudoInverse(self)


class OperatorTimes(QuantumTimes, Operator):
    """Product of operators.

    This serves both as a product within a Hilbert space and as a tensor
    product.
    """

    _neutral_element = IdentityOperator
    _binary_rules = OrderedDict()
    simplifications = [
        assoc,
        orderby,
        filter_neutral,
        match_replace_binary,
        reorder,
    ]

    def _pseudo_inverse(self):
        return self.__class__.create(
            *[o._pseudo_inverse() for o in reversed(self.operands)]
        )


class ScalarTimesOperator(Operator, ScalarTimesQuantumExpression):
    """Product of a {class}`.Scalar` coefficient and an {class}`.Operator`."""

    _rules = OrderedDict()
    simplifications = [
        match_replace,
    ]

    @staticmethod
    def has_minus_prefactor(c):
        """Determine whether the string form of a scalar object `c` starts with
        a minus sign.
        """
        # TODO: check if this is necessary; if yes, move
        cs = str(c).strip()
        return cs[0] == "-"

    def _pseudo_inverse(self):
        c, t = self.operands
        return t.pseudo_inverse() / c

    def __eq__(self, other):
        # TODO: review, and add this to ScalarTimesQuantumExpression
        if self.term is IdentityOperator and is_scalar(other):
            return self.coeff == other
        return super().__eq__(other)

    def __hash__(self):
        # TODO: review, and add this to ScalarTimesQuantumExpression
        return super().__hash__()

    def _adjoint(self):
        return ScalarTimesOperator(self.coeff.conjugate(), self.term.adjoint())


class OperatorDerivative(QuantumDerivative, Operator):
    """Symbolic partial derivative of an operator.

    See {class}`.QuantumDerivative`.
    """

    def _pseudo_inverse(self):
        return PseudoInverse(self)


class Commutator(QuantumOperation, Operator):
    r"""Commutator of two operators.

    $$
    [\Op{A}, \Op{B}] = \Op{A}\Op{B} - \Op{B}\Op{A}
    $$

    Arguments:

    - `A`: The left {class}`.Operator` of the commutator.
    - `B`: The right {class}`.Operator` of the commutator.
    """

    _rules = OrderedDict()
    simplifications = [
        scalars_to_op,
        disjunct_hs_zero,
        commutator_order,
        match_replace,
    ]
    # TODO: doit method

    order_key = FullCommutativeHSOrder

    # commutator_order makes FullCommutativeHSOrder anti-commutative

    def __init__(self, A, B):
        self._hs = A.space * B.space
        super().__init__(A, B)

    @property
    def A(self):
        """Left side of the commutator."""
        return self.operands[0]

    @property
    def B(self):
        """Right side of the commutator."""
        return self.operands[1]

    def doit(self, classes=None, recursive=True, **kwargs):
        r"""Write out the commutator.

        This follows the definition
        $[\Op{A}, \Op{B}] = \Op{A}\Op{B} - \Op{B}\Op{A}$.

        See {meth}`.Expression.doit`.
        """
        return super().doit(classes, recursive, **kwargs)

    def _doit(self, **kwargs):
        return self.A * self.B - self.B * self.A

    def _expand(self):
        A = self.A.expand()
        B = self.B.expand()
        if isinstance(A, OperatorPlus):
            A_summands = A.operands
        else:
            A_summands = (A,)
        if isinstance(B, OperatorPlus):
            B_summands = B.operands
        else:
            B_summands = (B,)
        summands = []
        for combo in cartesian_product(A_summands, B_summands):
            summands.append(Commutator.create(*combo))
        return OperatorPlus.create(*summands)

    def _series_expand(self, param, about, order):
        A_series = self.A.series_expand(param, about, order)
        B_series = self.B.series_expand(param, about, order)
        res = []
        for n in range(order + 1):
            summands = [
                self.create(A_series[k], B_series[n - k]) for k in range(n + 1)
            ]
            res.append(OperatorPlus.create(*summands))
        return tuple(res)

    def _diff(self, sym):
        return self.__class__(self.A.diff(sym), self.B) + self.__class__(
            self.A, self.B.diff(sym)
        )

    def _adjoint(self):
        return Commutator(self.B.adjoint(), self.A.adjoint())

    def _pseudo_inverse(self):
        return PseudoInverse(self)


class OperatorTrace(SingleQuantumOperation, Operator):
    r"""(Partial) trace of an operator.

    Trace of an operator `op` ($\Op{O}$) over the degrees of freedom of a
    Hilbert space `over_space` ($\mathcal{H}$):

    $$
    {\rm Tr}_{\mathcal{H}} \Op{O}
    $$

    Arguments:

    - `op`: The {class}`.Operator` to take the trace of.
    - `over_space`: The {class}`.HilbertSpace` with the degrees of freedom to
      trace over, or an `int` or `str` label for an implicit Hilbert space.
    """

    _rules = OrderedDict()
    simplifications = [
        scalars_to_op,
        implied_local_space(keys=['over_space']),
        match_replace,
    ]

    def __init__(self, op, *, over_space):
        if isinstance(over_space, (int, str)):
            over_space = self._default_hs_cls(over_space)
        assert isinstance(over_space, HilbertSpace)
        self._over_space = over_space
        super().__init__(op, over_space=over_space)

    @property
    def kwargs(self):
        return {'over_space': self._over_space}

    @property
    def operand(self):
        return self.operands[0]

    @property
    def space(self):
        """The Hilbert space of the operand without the degrees of freedom that
        are traced over.

        If the operand is in the {obj}`.FullSpace`, this is also the
        {obj}`.FullSpace`, unless the trace is over the {obj}`.FullSpace`. The
        remaining degrees of freedom are not known in this case, so that the
        trace is not assumed to commute even with an operator that acts only on
        `over_space`.
        """
        if self._over_space is FullSpace:
            return TrivialSpace
        if self.operand.space is FullSpace:
            return FullSpace
        return self.operand.space / self._over_space

    def _expand(self):
        s = self._over_space
        o = self.operand
        return OperatorTrace.create(o.expand(), over_space=s)

    def _series_expand(self, param, about, order):
        ope = self.operand.series_expand(param, about, order)
        return tuple(
            OperatorTrace.create(opet, over_space=self._over_space)
            for opet in ope
        )

    def _diff(self, sym):
        s = self._over_space
        o = self.operand
        return OperatorTrace.create(o._diff(sym), over_space=s)

    def _diff_via_adjoint(self, sym):
        s = self._over_space
        o = self.operand
        return OperatorTrace.create(o._diff_via_adjoint(sym), over_space=s)

    def _adjoint(self):
        # there is a rule Tr[A^\dagger] -> Tr[A]^\dagger, which we don't want
        # to counteract here with an inverse rule
        return Adjoint(self)

    def _pseudo_inverse(self):
        return PseudoInverse(self)


class Adjoint(QuantumAdjoint, Operator):
    """Symbolic adjoint of an operator."""

    simplifications = [scalars_to_op, delegate_to_method('_adjoint')]
    # The reason that Adjoint does not have `match_replace` in
    # `simplifications`, respectively a `_rules` class attribute is that the
    # `_adjoint` property that we delegate to is mandatory. Thus, if we had
    # rules on top of that, it would create the confusing situation of the rule
    # contradicting the `_adjoint` property.

    def _pseudo_inverse(self):
        return self.operand.pseudo_inverse().adjoint()


class OperatorPlusMinusCC(SingleQuantumOperation, Operator):
    """An operator plus or minus its complex conjugate.

    Arguments:

    - `op`: The {class}`.Operator` to which to add its complex conjugate.
    - `sign`: If positive, add the complex conjugate; if negative, subtract it.
    """

    def __init__(self, op, *, sign=+1):
        self._sign = sign
        super().__init__(op, sign=sign)

    @property
    def kwargs(self):
        if self._sign > 0:
            return {
                'sign': +1,
            }
        else:
            return {
                'sign': -1,
            }

    @property
    def minimal_kwargs(self):
        if self._sign == +1:
            return {}
        else:
            return self.kwargs

    def _expand(self):
        return self

    def _diff(self, sym):
        if not sym.is_extended_real:
            # The derivative commutes with the complex conjugation only for a
            # real symbol. Otherwise, both summands must be differentiated.
            return self._doit().diff(sym)
        deriv = self.operand.diff(sym)
        if deriv.is_zero:
            return ZeroOperator
        return self.create(deriv, sign=self._sign)

    def _series_expand(self, param, about, order):
        about_scalar = ScalarValue.create(about)
        about_is_real = about_scalar.conjugate() == about_scalar
        if not (param.is_extended_real and about_is_real):
            # As in `_diff`, the expansion commutes with the complex
            # conjugation only for real values.
            return self._doit().series_expand(param, about, order)
        return tuple(
            ZeroOperator if c.is_zero else self.create(c, sign=self._sign)
            for c in self.operand.series_expand(param, about, order)
        )

    def _adjoint(self):
        return OperatorPlusMinusCC(self.operand.adjoint(), sign=self._sign)

    def _pseudo_inverse(self):
        return PseudoInverse(self.doit())

    def doit(self, classes=None, recursive=True, **kwargs):
        """Write out the complex conjugate summand.

        See {meth}`.Expression.doit`.
        """
        return super().doit(classes, recursive, **kwargs)

    def _doit(self, **kwargs):
        if self._sign > 0:
            return self.operand + self.operand.adjoint()
        else:
            return self.operand - self.operand.adjoint()


class PseudoInverse(SingleQuantumOperation, Operator):
    r"""Unevaluated pseudo-inverse $\Op{X}^+$ of an operator $\Op{X}$.

    It is defined via the relationship

    $$
    \begin{aligned}
    \Op{X} \Op{X}^+ \Op{X} &= \Op{X} \\
    \Op{X}^+ \Op{X} \Op{X}^+ &= \Op{X}^+ \\
    (\Op{X}^+ \Op{X})^\dagger &= \Op{X}^+ \Op{X} \\
    (\Op{X} \Op{X}^+)^\dagger &= \Op{X} \Op{X}^+
    \end{aligned}
    $$

    Derivatives with respect to a parameter of $\Op{X}$, and the coefficients
    of a series expansion, contain an unevaluated {class}`.OperatorDerivative`.
    """

    simplifications = [scalars_to_op, delegate_to_method('_pseudo_inverse')]
    # `PseudoInverse` does not use rules because it delegates to
    # `_pseudo_inverse`, cf. `Adjoint`

    def _expand(self):
        return self

    def _diff(self, sym):
        if self.operand.diff(sym).is_zero:
            return ZeroOperator
        return OperatorDerivative(self, derivs={sym: 1})

    def _series_expand(self, param, about, order):
        # not linear, so we need the general Taylor series, not the
        # term-by-term expansion of SingleQuantumOperation
        return QuantumExpression._series_expand(self, param, about, order)

    def _pseudo_inverse(self):
        return self.operand

    def _adjoint(self):
        return Adjoint(self)


class NullSpaceProjector(SingleQuantumOperation, Operator):
    r"""Projection operator onto the null space of its operand.

    The operator $\mathcal{P}_{{\rm Ker} X}$ for an operand $X$ is defined by

    $$
    \begin{gathered}
    X \mathcal{P}_{{\rm Ker} X} = 0
    \Leftrightarrow
    X (1 - \mathcal{P}_{{\rm Ker} X}) = X \\
    \mathcal{P}_{{\rm Ker} X}^\dagger
    = \mathcal{P}_{{\rm Ker} X}
    = \mathcal{P}_{{\rm Ker} X}^2
    \end{gathered}
    $$

    Derivatives with respect to a parameter of $X$, and the coefficients of a
    series expansion, contain an unevaluated {class}`.OperatorDerivative`.
    """

    _rules = OrderedDict()
    simplifications = [
        scalars_to_op,
        match_replace,
    ]

    def _expand(self):
        return self

    def _diff(self, sym):
        if self.operand.diff(sym).is_zero:
            return ZeroOperator
        return OperatorDerivative(self, derivs={sym: 1})

    def _series_expand(self, param, about, order):
        # not linear, so we need the general Taylor series, not the
        # term-by-term expansion of SingleQuantumOperation
        return QuantumExpression._series_expand(self, param, about, order)

    def _adjoint(self):
        return Adjoint(self)

    def _pseudo_inverse(self):
        return PseudoInverse(self)


class OperatorIndexedSum(QuantumIndexedSum, Operator):
    """Indexed sum over operators."""

    _rules = OrderedDict()
    simplifications = [
        assoc_indexed,
        scalars_to_op,
        indexed_sum_over_kronecker,
        indexed_sum_over_const,
        match_replace,
    ]

    def _pseudo_inverse(self):
        return PseudoInverse(self)


###############################################################################
# Constructor Routines
###############################################################################


tr = OperatorTrace.create
"""Instantiate the (partial) trace of an operator, see {class}`.OperatorTrace`.
"""


###############################################################################
# Auxiliary routines
###############################################################################


def factor_for_trace(ls: HilbertSpace, op: Operator) -> Operator:
    r"""Factor `ls` out of `op` for easy tracing.

    Given a {class}`.LocalSpace` `ls` to take the partial trace over and an
    operator `op`, factor the trace such that operators acting on disjoint
    degrees of freedom are pulled out of the trace. If the operator acts
    trivially on `ls`, the trace yields only a prefactor equal to the dimension
    of `ls`.

    An operator can be pulled out of a product only at the left or right end,
    or if it commutes with all the factors between it and one of these ends.
    For example, for $\Op{A}$ and $\Op{C}$ acting on
    $\mathcal{H}_1 \otimes \mathcal{H}_2$, and $\Op{B}$ acting only on
    $\mathcal{H}_2$,

    $$
    {\rm Tr}_1 \Op{A} \Op{B} = ({\rm Tr}_1 \Op{A}) \Op{B}\,,
    \qquad
    {\rm Tr}_1 \Op{B} \Op{A} = \Op{B} ({\rm Tr}_1 \Op{A})\,,
    $$

    but ${\rm Tr}_1 \Op{A} \Op{B} \Op{C}$ does not factor. An operator that
    acts on a Hilbert space with a symbolic label stays in the trace, as the
    label could evaluate to that of `ls`, and likewise if `ls` has a symbolic
    label, see {meth}`.HilbertSpace.isdisjoint`.

    If operators are pulled out and there are {class}`.LocalSigma` operators on
    `ls` among the remaining factors, the trace's cyclical property is used to
    sandwich the remaining product by {class}`.LocalSigma` operators:

    $$
    {\rm Tr} A \sigma_{jk} B = {\rm Tr} \sigma_{jk} B A \sigma_{jj}
    $$

    A partial trace has this property only if $A$ commutes with
    $\sigma_{jk} B$ on the degrees of freedom that are not traced over.

    Arguments:

    - `ls`: The degree of freedom to trace over.
    - `op`: The operator to take the trace of.

    Returns the partial trace of `op` over `ls`.

    Raises:

    - {exc}`.CannotSimplify`: if nothing can be pulled out of the trace.
    """
    if op.space == ls:
        if isinstance(op, OperatorTimes):
            pull_out = [o for o in op.operands if o.space is TrivialSpace]
            rest = [o for o in op.operands if o.space is not TrivialSpace]
            if pull_out:
                return OperatorTimes.create(*pull_out) * OperatorTrace.create(
                    OperatorTimes.create(*rest), over_space=ls
                )
        raise CannotSimplify()
    if ls.isdisjoint(op.space):
        return ls.dimension * op
    if op.space is FullSpace:
        # the remaining degrees of freedom are not known
        raise CannotSimplify()
    if isinstance(op, OperatorTimes):

        def not_on_ls(o):
            return ls.isdisjoint(o.space)

        key = OperatorTimes.order_key
        rest, right = split_off_right(op.operands, not_on_ls, key=key)
        # splitting off at the left is the same for the reversed product
        rest, left = split_off_right(rest[::-1], not_on_ls, key=key)
        rest, left = rest[::-1], left[::-1]
        if left or right:
            trace = OperatorTrace.create(
                OperatorTimes.create(*_sandwich_for_trace(ls, rest)),
                over_space=ls,
            )
            return OperatorTimes.create(*left, trace, *right)
    raise CannotSimplify()


def _sandwich_for_trace(ls, ops):
    """Cyclically permute `ops` under the trace over `ls`, so that the first
    and the last operand are a `LocalSigma` on `ls`.

    Returns the list of permuted operands, or `ops`, if there is no
    `LocalSigma` for which this is possible.
    """

    def is_sigma(o):
        return isinstance(o, LocalSigma) and o.space == ls

    def remaining_space(ops):
        return ProductSpace.create(*[o.space / ls for o in ops])

    if is_sigma(ops[0]) and is_sigma(ops[-1]):
        return ops
    for i, o in enumerate(ops):
        if is_sigma(o):
            a, b = ops[:i], ops[i:]
            # Tr[a * b] = Tr[b * a] requires that `a` and `b` commute on the
            # space that is not traced over
            if remaining_space(a).isdisjoint(remaining_space(b)):
                return b + a + [LocalSigma.create(o.j, o.j, hs=ls)]
    return ops


def decompose_space(H, A):
    """Simplify a trace over a tensor-product space into iterated partial
    traces.

    Arguments:

    - `H`: The {class}`.ProductSpace` to trace over.
    - `A`: The {class}`.Operator` to take the trace of.

    Returns an {class}`.Operator`, the iterated partial trace expression.
    """
    return OperatorTrace.create(
        OperatorTrace.create(A, over_space=H.operands[-1]),
        over_space=ProductSpace.create(*H.operands[:-1]),
    )


def get_coeffs(expr, expand=False, epsilon=0.0):
    """Create a dictionary of the operator terms in an expression and their
    coefficients.

    The expression is understood as a sum.

    Arguments:

    - `expr`: The operator expression to get all coefficients from.
    - `expand`: Whether to expand the expression distributively.
    - `epsilon`: If non-zero, drop all operators with coefficients that have an
      absolute value less than `epsilon`.

    Returns a dictionary `{op1: coeff1, op2: coeff2, ...}`. This is a
    {class}`~collections.defaultdict` that returns 0 if a term/key doesn't
    exist.
    """
    if expand:
        expr = expr.expand()
    ret = defaultdict(int)
    operands = expr.operands if isinstance(expr, OperatorPlus) else [expr]
    for e in operands:
        c, t = _coeff_term(e)
        try:
            if abs(complex(c)) < epsilon:
                continue
        except TypeError:
            pass
        ret[t] += c
    return ret


def _coeff_term(op):
    # TODO: remove
    if isinstance(op, ScalarTimesOperator):
        return op.coeff, op.term
    elif is_scalar(op):
        if op == 0:
            return 0, ZeroOperator
        else:
            return op, IdentityOperator
    else:
        return 1, op


def factor_coeff(cls, ops, kwargs):
    """Factor out the coefficients of all factors."""
    coeffs, nops = zip(*map(_coeff_term, ops))
    coeff = 1
    for c in coeffs:
        coeff *= c
    if coeff == 1:
        return nops, kwargs
    else:
        return coeff * cls.create(*nops, **kwargs)


def adjoint(obj):
    """Return the adjoint of `obj`.

    For an object without an `adjoint` method, such as a Python number, return
    the result of its `conjugate` method.
    """
    try:
        return obj.adjoint()
    except AttributeError:
        return obj.conjugate()


###############################################################################
# Extra ("manual") simplifications
###############################################################################


def rewrite_with_operator_pm_cc(expr):
    """Try to rewrite `expr` using {class}`.OperatorPlusMinusCC`.

    For example:

    ```python
    >>> A = OperatorSymbol('A', hs=1)
    >>> sum = A + A.dag()
    >>> sum2 = rewrite_with_operator_pm_cc(sum)
    >>> print(ascii(sum2))
    A^(1) + c.c.
    >>> print(ascii(rewrite_with_operator_pm_cc(A - A.dag())))
    A^(1) - c.c.

    ```

    The two terms may occur at any position in a sum, and may have complex
    coefficients:

    ```python
    >>> c = symbols('c')
    >>> B = OperatorSymbol('B', hs=1)
    >>> expr = c * A + B - c.conjugate() * A.dag()
    >>> print(ascii(rewrite_with_operator_pm_cc(expr)))
    B^(1) + (c * A^(1) - c.c.)

    ```
    """
    # TODO: move this to the toolbox
    from qalgebra.toolbox.core import temporary_rules

    def _combine_operator_p_cc(A, B):
        if B.adjoint() == A:
            return OperatorPlusMinusCC(A, sign=+1)
        else:
            raise CannotSimplify

    def _combine_operator_m_cc(A, B):
        if B.adjoint() == A:
            return OperatorPlusMinusCC(A, sign=-1)
        else:
            raise CannotSimplify

    def _scal_combine_operator_pm_cc(c, A, d, B):
        if B.adjoint() == A:
            if c == d:
                return c * OperatorPlusMinusCC(A, sign=+1)
            elif c == -d:
                return c * OperatorPlusMinusCC(A, sign=-1)
            elif c == -d.conjugate():
                if ScalarTimesOperator.has_minus_prefactor(c):
                    return OperatorPlusMinusCC(d * B, sign=-1)
                else:
                    return OperatorPlusMinusCC(c * A, sign=-1)
        raise CannotSimplify

    def _combine_all_pairs(cls, ops, kwargs):
        """Variant of `match_replace_binary` that applies the rules to all
        pairs of operands, not only to subsequent ones"""
        remaining = list(ops)
        combined = []
        while remaining:
            op = remaining.pop(0)
            for i, other in enumerate(remaining):
                replacement = _get_binary_replacement(op, other, cls)
                if replacement is not None:
                    op = replacement
                    del remaining[i]
                    break
            combined.append(op)
        if len(combined) == 1:
            return combined[0]
        return combined, kwargs

    A = wc("A", head=Operator)
    B = wc("B", head=Operator)
    c = wc("c", head=Scalar)
    d = wc("d", head=Scalar)

    with temporary_rules(OperatorPlus, clear=True):
        OperatorPlus.add_rule(
            'PM1', pattern_head(A, B), _combine_operator_p_cc
        )
        OperatorPlus.add_rule(
            'PM2',
            pattern_head(pattern(ScalarTimesOperator, -1, B), A),
            _combine_operator_m_cc,
        )
        OperatorPlus.add_rule(
            'PM3',
            pattern_head(A, pattern(ScalarTimesOperator, -1, B)),
            _combine_operator_m_cc,
        )
        OperatorPlus.add_rule(
            'PM4',
            pattern_head(
                pattern(ScalarTimesOperator, c, A),
                pattern(ScalarTimesOperator, d, B),
            ),
            _scal_combine_operator_pm_cc,
        )
        # The sum is commutative, and the terms of a pair are not necessarily
        # neighbors in the canonical order. The result has to be re-ordered.
        i = OperatorPlus.simplifications.index(match_replace_binary)
        OperatorPlus.simplifications[i : i + 1] = [_combine_all_pairs, orderby]
        return expr.rebuild()


Operator._zero = ZeroOperator
Operator._one = IdentityOperator
Operator._base_cls = Operator
Operator._scalar_times_expr_cls = ScalarTimesOperator
Operator._plus_cls = OperatorPlus
Operator._times_cls = OperatorTimes
Operator._adjoint_cls = Adjoint
Operator._indexed_sum_cls = OperatorIndexedSum
Operator._derivative_cls = OperatorDerivative
