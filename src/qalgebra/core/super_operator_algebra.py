"""The specification of a quantum mechanics symbolic super-operator algebra.

For more details, see {ref}`super_operator_algebra`.
"""

from abc import ABCMeta
from collections import OrderedDict, defaultdict

from numpy import array as np_array
from numpy import sqrt as np_sqrt
from numpy.linalg import eigh
from sympy import I
from sympy import Matrix as SympyMatrix
from sympy import sqrt

from ..utils.ordering import DisjunctCommutativeHSOrder, KeyTuple
from ..utils.singleton import Singleton, singleton_object
from .abstract_algebra import Operation
from .abstract_quantum_algebra import (
    QuantumAdjoint,
    QuantumDerivative,
    QuantumExpression,
    QuantumOperation,
    QuantumPlus,
    QuantumSymbol,
    QuantumTimes,
    ScalarTimesQuantumExpression,
    _series_expand_combine_prod,
)
from .algebraic_properties import (
    assoc,
    collect_summands,
    delegate_to_method,
    filter_neutral,
    match_replace,
    match_replace_binary,
    orderby,
    reorder,
)
from .exceptions import CannotSymbolicallyDiagonalize
from .hilbert_space_algebra import TrivialSpace
from .matrix_algebra import Matrix
from .operator_algebra import (
    Adjoint,
    Operator,
    OperatorPlus,
    PseudoInverse,
    ZeroOperator,
    sympyOne,
)
from .scalar_algebra import One, is_scalar

__all__ = [
    'SPost',
    'SPre',
    'ScalarTimesSuperOperator',
    'SuperAdjoint',
    'SuperOperator',
    'SuperOperatorPlus',
    'SuperOperatorSymbol',
    'SuperOperatorTimes',
    'SuperOperatorTimesOperator',
    'anti_commutator',
    'commutator',
    'lindblad',
    'liouvillian',
    'IdentitySuperOperator',
    'ZeroSuperOperator',
    'SuperOperatorDerivative',
]

__private__ = ['SuperCommutativeHSOrder']
# anything not in __all__ must be in __private__


###############################################################################
# Abstract base classes
###############################################################################


class SuperOperator(QuantumExpression, metaclass=ABCMeta):
    """Base class for super-operators."""

    def __mul__(self, other):
        if isinstance(other, Operator):
            return SuperOperatorTimesOperator.create(self, other)
        else:
            return super().__mul__(other)


###############################################################################
# Superoperator algebra elements
###############################################################################


class SuperOperatorSymbol(QuantumSymbol, SuperOperator):
    """Symbolic super-operator.

    See {class}`.QuantumSymbol`.
    """

    pass


@singleton_object
class IdentitySuperOperator(SuperOperator, metaclass=Singleton):
    """Neutral element for the product of super-operators."""

    _order_index = 2

    @property
    def space(self):
        return TrivialSpace

    @property
    def args(self):
        return tuple()

    def _diff(self, sym):
        return ZeroSuperOperator

    def _adjoint(self):
        return self

    def _expand(self):
        return self


@singleton_object
class ZeroSuperOperator(SuperOperator, metaclass=Singleton):
    """Neutral element for the sum of super-operators."""

    _order_index = 2

    @property
    def space(self):
        return TrivialSpace

    @property
    def args(self):
        return tuple()

    def _diff(self, sym):
        return self

    def _adjoint(self):
        return self

    def _expand(self):
        return self


###############################################################################
# Algebra Operations
###############################################################################


class SuperOperatorPlus(QuantumPlus, SuperOperator):
    """A sum of super-operators."""

    _neutral_element = ZeroSuperOperator
    _binary_rules = OrderedDict()
    simplifications = [
        assoc,
        orderby,
        collect_summands,
        orderby,  # combined terms have a new coefficient
        match_replace_binary,
    ]


class SuperCommutativeHSOrder(DisjunctCommutativeHSOrder):
    """Ordering class that acts like `DisjunctCommutativeHSOrder`, but also
    commutes any {class}`.SPost` and {class}`.SPre`.

    An {class}`.SPost` goes after any other super-operator that it commutes
    with.
    """

    def commutes_with(self, other):
        if super().commutes_with(other):
            return True
        if isinstance(self.op, SPre):
            return isinstance(other.op, SPost)
        return isinstance(self.op, SPost) and isinstance(other.op, SPre)

    def __lt__(self, other):
        is_post = isinstance(self.op, SPost)
        other_is_post = isinstance(other.op, SPost)
        if is_post != other_is_post and self.commutes_with(other):
            return other_is_post
        return super().__lt__(other)


class SuperOperatorTimes(QuantumTimes, SuperOperator):
    """Product of super-operators."""

    _neutral_element = IdentitySuperOperator
    _binary_rules = OrderedDict()  # see end of module
    simplifications = [
        assoc,
        orderby,
        filter_neutral,
        match_replace_binary,
        reorder,
    ]

    order_key = SuperCommutativeHSOrder


class ScalarTimesSuperOperator(SuperOperator, ScalarTimesQuantumExpression):
    """Product of a {class}`.Scalar` and a {class}`.SuperOperator`."""

    _rules = OrderedDict()  # see end of module
    simplifications = [
        match_replace,
    ]


#    def _pseudo_inverse(self):
#        c, t = self.operands
#        return t.pseudo_inverse() / c


class SuperAdjoint(QuantumAdjoint, SuperOperator):
    r"""Adjoint of a super-operator.

    The adjoint $\mathcal{L}^\dagger$ of a super-operator $\mathcal{L}$ is
    defined by the Hilbert-Schmidt inner product ${\rm Tr}[M^\dagger N]$ of two
    operators $M$ and $N$. For any $M$ and $N$, it satisfies

    $$
    {\rm Tr}[M^\dagger (\mathcal{L} N)]
        = {\rm Tr}[(\mathcal{L}^\dagger M)^\dagger N]
    $$

    Arguments:

    - `operand`: The {class}`.SuperOperator` to take the adjoint of.

    As for an operator, the adjoint conjugates scalar coefficients and reverses
    the order of the factors in a product:

    ```python
    >>> z = sympy.symbols('z')
    >>> S, T = (SuperOperatorSymbol(name, hs=0) for name in ('S', 'T'))
    >>> print(ascii((z * S).dag()))
    conjugate(z) * S^(0)H
    >>> print(ascii((S * T).dag()))
    T^(0)H * S^(0)H

    ```

    The adjoint of {class}`.SPre` or {class}`.SPost` is the multiplication from
    the same side with the adjoint operator:

    ```python
    >>> A, B = (OperatorSymbol(name, hs=0) for name in ('A', 'B'))
    >>> print(ascii(SPre(A).dag()))
    SPre(A^(0)H)
    >>> print(ascii(SPost(A).dag()))
    SPost(A^(0)H)
    >>> print(ascii(SPre(A + z * B).dag()))
    SPre(A^(0)H + conjugate(z) * B^(0)H)

    ```

    In the matrix representation of {func}`.convert_to_qutip`,
    $\mathcal{L}^\dagger$ is the conjugate transpose of $\mathcal{L}$. For the
    adjoint of a Liouvillian, which describes the Heisenberg picture, see
    {func}`.liouvillian`.

    The adjoint of a super-operator is different from the adjoint of the
    operator that results from applying it, $(\mathcal{L} N)^\dagger$:

    ```python
    >>> print(ascii(SPre(A).dag() * B))
    A^(0)H * B^(0)
    >>> print(ascii((SPre(A) * B).dag()))
    B^(0)H * A^(0)H

    ```

    In the literature, the adjoint is also defined without complex conjugation,
    by ${\rm Tr}[M (\mathcal{L} N)] = {\rm Tr}[(\mathcal{L}^* M) N]$. That
    adjoint $\mathcal{L}^*$ is linear in $\mathcal{L}$, and turns `SPre(A)` into
    `SPost(A)`. It can be obtained from $\mathcal{L}^\dagger$ as

    $$
    \mathcal{L}^* M = (\mathcal{L}^\dagger M^\dagger)^\dagger
    $$

    Both definitions are the same, $\mathcal{L}^* = \mathcal{L}^\dagger$, for a
    super-operator that preserves Hermiticity, i.e.,
    $(\mathcal{L} N)^\dagger = \mathcal{L} N^\dagger$ for any $N$. This
    includes every Liouvillian with a Hermitian Hamiltonian.
    """

    simplifications = [delegate_to_method('_adjoint')]

    def __init__(self, operand):
        super().__init__(operand)


class SPre(SuperOperator, Operation):
    """Linear pre-multiplication operator.

    Applying `SPre(A)` to an operator `B` yields the product `A * B`. The
    adjoint of `SPre(A)` is `SPre(A.adjoint())`, see {class}`.SuperAdjoint`.
    """

    _rules = OrderedDict()  # see end of module
    simplifications = [
        match_replace,
    ]

    _order_name = 'A_SPre'  # "SPre" should go before "SPost"

    @property
    def space(self):
        return self.operands[0].space

    def _expand(self):
        oe = self.operands[0].expand()
        if isinstance(oe, OperatorPlus):
            return sum(SPre.create(oet) for oet in oe.operands)
        return SPre.create(oe)

    def _simplify_scalar(self, func):
        return self.create(self.operands[0].simplify_scalar(func=func))

    def _diff(self, sym):
        return SPre.create(self.operands[0].diff(sym))

    def _series_expand(self, param, about, order):
        ope = self.operands[0].series_expand(param, about, order)
        return tuple(SPre.create(opet) for opet in ope)

    def _adjoint(self):
        return SPre.create(self.operands[0].adjoint())


class SPost(SuperOperator, Operation):
    """Linear post-multiplication operator.

    Applying `SPost(A)` to an operator `B` yields the reversed product `B * A`.
    The adjoint of `SPost(A)` is `SPost(A.adjoint())`, see
    {class}`.SuperAdjoint`.
    """

    _order_index = -1

    _rules = OrderedDict()  # see end of module
    simplifications = [
        match_replace,
    ]

    _order_name = 'B_SPost'  # "SPost" should go after "SPre"

    @property
    def space(self):
        return self.operands[0].space

    def _expand(self):
        oe = self.operands[0].expand()
        if isinstance(oe, OperatorPlus):
            return sum(SPost.create(oet) for oet in oe.operands)
        return SPost.create(oe)

    def _simplify_scalar(self, func):
        return self.create(self.operands[0].simplify_scalar(func=func))

    def _diff(self, sym):
        return SPost.create(self.operands[0].diff(sym))

    def _series_expand(self, param, about, order):
        ope = self.operands[0].series_expand(param, about, order)
        return tuple(SPost.create(opet) for opet in ope)

    def _adjoint(self):
        return SPost.create(self.operands[0].adjoint())


class SuperOperatorTimesOperator(Operator, Operation):
    """Application of a super-operator to an operator.

    The result of this operation is an {class}`.Operator`.

    Arguments:

    - `sop`: The {class}`.SuperOperator` to apply.
    - `op`: The {class}`.Operator` to which to apply `sop`.
    """

    _rules = OrderedDict()
    simplifications = [
        match_replace,
    ]

    def __init__(self, sop, op):
        assert isinstance(sop, SuperOperator)
        assert isinstance(op, Operator)
        super().__init__(sop, op)

    @property
    def space(self):
        return self.sop.space * self.op.space

    @property
    def sop(self):
        """The super-operator that is applied."""
        return self.operands[0]

    @property
    def op(self):
        """The operator to which the super-operator is applied."""
        return self.operands[1]

    def _expand(self):
        sop, op = self.operands
        sope, ope = sop.expand(), op.expand()
        if isinstance(sope, SuperOperatorPlus):
            sopet = sope.operands
        else:
            sopet = (sope,)
        if isinstance(ope, OperatorPlus):
            opet = ope.operands
        else:
            opet = (ope,)

        return sum(st * ot for st in sopet for ot in opet)

    def _series_expand(self, param, about, order):
        sop, op = self.sop, self.op
        sope = sop.series_expand(param, about, order)
        ope = op.series_expand(param, about, order)
        return _series_expand_combine_prod(sope, ope, order)

    def _simplify_scalar(self, func):
        sop, op = self.sop, self.op
        return sop.simplify_scalar(func=func) * op.simplify_scalar(func=func)

    def _adjoint(self):
        return Adjoint(self)

    def _pseudo_inverse(self):
        return PseudoInverse(self)

    def _diff(self, sym):
        return self.sop.diff(sym) * self.op + self.sop * self.op.diff(sym)

    def _diff_via_adjoint(self, sym):
        t1 = self.sop._diff_via_adjoint(sym) * self.op
        t2 = self.sop * self.op._diff_via_adjoint(sym)
        return t1 + t2


class SuperOperatorDerivative(QuantumDerivative, SuperOperator):
    """Symbolic partial derivative of a super-operator.

    See {class}`.QuantumDerivative`.
    """

    pass


###############################################################################
# Constructor Routines
###############################################################################


def commutator(A, B=None):
    r"""Commutator of `A` and `B`.

    If `B` is given, return the commutator $[A, B] = A B - B A$. Otherwise,
    return the super-operator $[A, \cdot]$ that maps any other operator $B$ to
    the commutator $[A, B]$. For a scalar `A`, this is
    {obj}`.ZeroSuperOperator`.

    Arguments:

    - `A`: The first operator to form the commutator of, or a scalar.
    - `B`: The second operator to form the commutator of, or None.
    """
    if B is not None:
        return A * B - B * A
    return SPre.create(A) - SPost.create(A)


def anti_commutator(A, B=None):
    r"""Anti-commutator of `A` and `B`.

    If `B` is given, return the anti-commutator $\{A, B\} = A B + B A$.
    Otherwise, return the super-operator $\{A, \cdot\}$ that maps any other
    operator $B$ to the anti-commutator $\{A, B\}$. For a scalar `A`, this is
    `2 * A * IdentitySuperOperator`.

    Arguments:

    - `A`: The first operator to form the anti-commutator of, or a scalar.
    - `B`: The second operator to form the anti-commutator of, or None.
    """
    if B is not None:
        return A * B + B * A
    return SPre.create(A) + SPost.create(A)


def lindblad(C):
    r"""Return the super-operator Lindblad term of the Lindblad operator `C`.

    This is
    `SPre(C) * SPost(C.adjoint()) - (1/2) * anti_commutator(C.adjoint() * C)`,
    the super-operator $\mathcal{D}[C]$ that forms a collapse term of a master
    equation. Applied to an operator $X$, it yields

    $$
    \mathcal{D}[C] X
        = C X C^\dagger - \frac{1}{2} (C^\dagger C X + X C^\dagger C)
    $$

    Arguments:

    - `C`: The associated collapse {class}`.Operator`. For a scalar, the result
      is {obj}`.ZeroSuperOperator`.
    """
    if is_scalar(C):
        return ZeroSuperOperator
    C_dag = C.adjoint()
    return SPre.create(C) * SPost.create(C_dag) - (
        sympyOne / 2
    ) * anti_commutator(C_dag * C)


def liouvillian(H, Ls=None):
    r"""Return the Liouvillian super-operator associated with `H` and `Ls`.

    The Liouvillian $\mathcal{L}$ generates the Markovian dynamics of a system
    via the master equation:

    $$
    \dot{\rho} = \mathcal{L}\rho
        = -i[H,\rho] + \sum_{j=1}^n \mathcal{D}[L_j] \rho
    $$

    Arguments:

    - `H`: The associated Hamiltonian {class}`.Operator`.
    - `Ls`: A list or {class}`.Matrix` of Lindblad operators, or None.

    For a Hermitian $H$, the adjoint of the Liouvillian (see
    {class}`.SuperAdjoint`) generates the dynamics of an observable $O$ in the
    Heisenberg picture:

    $$
    \dot{O} = \mathcal{L}^\dagger O
        = i[H, O] + \sum_{j=1}^n \left(
            L_j^\dagger O L_j - \frac{1}{2} \{L_j^\dagger L_j, O\}
        \right)
    $$

    For example, for a harmonic oscillator with frequency $\omega$ and decay
    rate $\gamma$, the equation of motion for the annihilation operator is
    $\dot{a} = -(i \omega + \frac{\gamma}{2}) a$:

    ```python
    >>> omega, gamma = sympy.symbols('omega, gamma', positive=True)
    >>> a = Destroy(hs=0)
    >>> L = liouvillian(omega * a.dag() * a, [sympy.sqrt(gamma) * a])
    >>> print(ascii((L.dag() * a).expand()))
    (-gamma/2 - I*omega) * a^(0)

    ```
    """
    if Ls is None:
        Ls = []
    elif isinstance(Ls, Matrix):
        Ls = Ls.matrix.ravel().tolist()
    summands = [
        -I * commutator(H),
    ]
    summands.extend([lindblad(L) for L in Ls])
    return SuperOperatorPlus.create(*summands)


SuperOperator._zero = ZeroSuperOperator
SuperOperator._one = IdentitySuperOperator
SuperOperator._base_cls = SuperOperator
SuperOperator._scalar_times_expr_cls = ScalarTimesSuperOperator
SuperOperator._plus_cls = SuperOperatorPlus
SuperOperator._times_cls = SuperOperatorTimes
SuperOperator._adjoint_cls = SuperAdjoint
SuperOperator._indexed_sum_cls = None  # TODO
SuperOperator._indexed_sum_cls = None  # TODO
SuperOperator._derivative_cls = SuperOperatorDerivative
