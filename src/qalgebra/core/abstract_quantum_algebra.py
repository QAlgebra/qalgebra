"""Common algebra of "quantum" objects.

Quantum objects have an associated Hilbert space, and they support (at least
partially) summation, products, multiplication with a scalar, and adjoints.

The algebra defined in this module is the superset of the Hilbert space algebra
of states (augmented by the tensor product), and the C* algebras of operators
and superoperators.
"""

import re
from abc import ABCMeta, abstractmethod
from collections import OrderedDict, defaultdict
from itertools import product as cartesian_product

import sympy
from sympy import Symbol, sympify
from sympy.core.symbol import uniquely_named_symbol
from sympy.core.sympify import CantSympify

from ..utils.indices import (
    IdxSym,
    IndexOverFockSpace,
    IndexOverList,
    IndexOverRange,
    SymbolicLabelBase,
    _placeholder,
)
from ..utils.ordering import (
    DisjunctCommutativeHSOrder,
    FullCommutativeHSOrder,
    KeyTuple,
    split_off_right,
)
from .abstract_algebra import Expression, Operation, _free_symbols, substitute
from .algebraic_properties import derivative_via_diff
from .exceptions import IndexValueError
from .hilbert_space_algebra import LocalSpace, ProductSpace, TrivialSpace
from .indexed_operations import IndexedSum

__all__ = [
    'ScalarTimesQuantumExpression',
    'QuantumExpression',
    'QuantumOperation',
    'QuantumPlus',
    'QuantumTimes',
    'SingleQuantumOperation',
    'QuantumAdjoint',
    'QuantumSymbol',
    'QuantumIndexedSum',
    'QuantumDerivative',
    'Sum',
]
__private__ = ['ensure_local_space']


_sympyOne = sympify(1)


class QuantumExpression(Expression, metaclass=ABCMeta):
    """Base class for expressions associated with a Hilbert space."""

    _zero = None  # The neutral element for addition
    _one = None  # The neutral element for multiplication
    _base_cls = None  # The most general class we can add / multiply
    _scalar_times_expr_cls = None  # class for multiplication with scalar
    _plus_cls = None  # class for internal addition
    _times_cls = None  # class for internal multiplication
    _adjoint_cls = None  # class for the adjoint
    _indexed_sum_cls = None  # class for indexed sum
    _default_hs_cls = None  # class for implicit Hilbert spaces (str, int)
    # _default_hs_cls is set by `init_algebra`

    _order_index = 0  # index of "order group": things that should go together
    _order_coeff = 1  # scalar prefactor
    _order_name = None

    def __init__(self, *args, **kwargs):
        self._order_args = KeyTuple(
            [
                arg._order_key if hasattr(arg, '_order_key') else arg
                for arg in args
            ]
        )
        self._order_kwargs = KeyTuple(
            [
                KeyTuple(
                    [
                        key,
                        val._order_key if hasattr(val, '_order_key') else val,
                    ]
                )
                for (key, val) in sorted(kwargs.items())
            ]
        )
        super().__init__(*args, **kwargs)

    @property
    def is_zero(self):
        """Check whether the expression is equal to zero.

        Specifically, this checks whether the expression is equal to the
        neutral element for the addition within the algebra. This does not
        generally imply equality with a scalar zero:

        ```python
        >>> ZeroOperator.is_zero
        True
        >>> ZeroOperator == 0
        False

        ```
        """
        return self == self._zero

    @property
    def _order_key(self):
        return KeyTuple(
            [
                self._order_index,
                self._order_name or self.__class__.__name__,
                self._order_coeff,
                self._order_args,
                self._order_kwargs,
            ]
        )

    @property
    @abstractmethod
    def space(self):
        """The {class}`.HilbertSpace` associated with the expression.

        For an operator, this is the space on which it acts non-trivially.
        """
        raise NotImplementedError(self.__class__.__name__)

    def adjoint(self):
        """Return the Hermitian adjoint of the expression.

        For a super-operator, the adjoint is defined by the Hilbert-Schmidt
        inner product, see {class}`.SuperAdjoint`.
        """
        return self._adjoint()

    def dag(self):
        """Alias for {meth}`.QuantumExpression.adjoint`."""
        return self._adjoint()

    @abstractmethod
    def _adjoint(self):
        raise NotImplementedError(self.__class__.__name__)

    def expand(self):
        """Expand out distributively all products of sums.

        Returns the expanded expression. This does not expand out sums of
        scalar coefficients. You may use
        {meth}`.QuantumExpression.simplify_scalar` for this purpose.
        """
        return self._expand()

    def _expand(self):
        return self

    def simplify_scalar(self, func=sympy.simplify):
        """Simplify all scalar symbolic (SymPy) coefficients by applying `func`
        to them.

        Returns the simplified expression.
        """
        return self._simplify_scalar(func=func)

    def _simplify_scalar(self, func):
        return self

    def diff(self, sym: Symbol, n: int = 1, expand_simplify: bool = True):
        r"""Differentiate by the scalar parameter `sym`.

        Arguments:

        - `sym`: The symbol by which to differentiate.
        - `n`: How often to differentiate.
        - `expand_simplify`: Whether to expand the result and to simplify its
          scalar coefficients.

        Returns the `n`-th derivative. The derivative is trivially zero if
        `sym` is not in {attr}`.Expression.free_symbols`, unless these include
        another element of the same array, see below.

        Raises:

        - {exc}`TypeError`: if `sym` is not a SymPy object.
        - {exc}`ValueError`: if `sym` is not a symbol, such as the complex
          conjugate $z^*$ of a symbol, or a function $f(t)$ that the expression
          depends on. This also applies to an element $t_1$ if the expression
          contains an indexed sum over $t_i$. Call `doit` to write out the sum
          before taking the derivative. Lastly, the derivative with respect to
          the index $i$ is not defined if a scalar in the expression depends on
          an element $t_i$.

        The derivative is defined for a real change of the symbol, even if the
        symbol $z$ may have complex values:

        $$
        \frac{\mathrm{d} A}{\mathrm{d} z}
            \equiv \lim_{\delta \to 0} \frac{A(z + \delta) - A(z)}{\delta};
        \qquad \delta \in \mathbb{R}
        $$

        Thus, the derivatives of $z^*$ and of the real part of $z$ are one, the
        derivative of the imaginary part is zero, and the derivative commutes
        with the adjoint:

        ```python
        >>> z = sympy.symbols('z')
        >>> A = OperatorSymbol('A', hs=0)
        >>> print(ascii((sympy.conjugate(z) * A).diff(z)))
        A^(0)
        >>> print(ascii((z**2 * A).dag().diff(z)))
        2*conjugate(z) * A^(0)H
        >>> assert (z**2 * A).dag().diff(z) == (z**2 * A).diff(z).dag()

        ```

        For an expression that depends only on $z$, but not on $z^*$, this is
        the usual complex derivative. For the derivatives with respect to the
        real and imaginary part, substitute $z = a + i b$ with two real symbols
        $a$ and $b$:

        ```python
        >>> a, b = sympy.symbols('a, b', real=True)
        >>> expr = z * sympy.conjugate(z) * A
        >>> expr = expr.substitute({z: a + sympy.I * b})
        >>> print(ascii(expr.diff(a)))
        2*a * A^(0)
        >>> print(ascii(expr.diff(b)))
        2*b * A^(0)

        ```

        The exception is a symbol $y$ that was declared as imaginary. SymPy
        replaces $y^*$ with $-y$, so that its derivative is $-1$, and the
        derivative of an adjoint is minus the adjoint of the derivative.

        The elements $t_i$ and $t_j$ of an
        {class}`~sympy.tensor.indexed.IndexedBase` are the same symbol if
        $i = j$. Thus, the derivative with respect to $t_j$ includes the
        derivatives with respect to all elements of $t$ in the expression:

        $$
        \frac{\mathrm{d} A}{\mathrm{d} t_j}
            = \sum_i \delta_{ij} \frac{\partial A}{\partial t_i}
        $$

        ```python
        >>> i, j = symbols('i, j', cls=IdxSym)
        >>> t = sympy.IndexedBase('t')
        >>> print(ascii((t[i] * A).diff(t[j])))
        KroneckerDelta(i, j) * A^(0)
        >>> A_t = OperatorSymbol('A', t[i], hs=0)
        >>> print(ascii(A_t.diff(t[1])))
        KroneckerDelta(1, i) * (D_t_i A^(0)(t_i))

        ```
        """
        # Note: subclasses must not override the diff method, only _diff
        _check_diff_symbol(sym)
        if not isinstance(sym, sympy.Indexed):
            return self._partial_diff(sym, n, expand_simplify)
        if self._elements_matching(sym).keys() <= {sym}:
            return self._partial_diff(sym, n, expand_simplify)
        deriv = self
        for _ in range(n):
            deriv = sum(
                [
                    delta * deriv._partial_diff(s, 1, expand_simplify)
                    for (s, delta) in deriv._elements_matching(sym).items()
                ],
                self.__class__._zero,
            )
        if not deriv.is_zero and expand_simplify:
            deriv = deriv.expand().simplify_scalar()
        return deriv

    def _partial_diff(self, sym, n=1, expand_simplify=True):
        """Derivative for which an element `t[j]` of an `IndexedBase` is
        independent of any other element `t[i]`.

        For any other `sym`, this is the same as {meth}`diff`.
        """
        # The free symbols of an indexed sum over `i` may include `t[i]`
        if sym in self.free_symbols and sym.free_symbols <= self.free_symbols:
            # QuantumDerivative.create delegates internally to _diff (the
            # explicit non-trivial derivative). Using `create` gives us free
            # caching
            deriv = QuantumDerivative.create(self, derivs={sym: n}, vals=None)
            if not deriv.is_zero and expand_simplify:
                deriv = deriv.expand().simplify_scalar()
            return deriv
        if sym not in sym.free_symbols:
            # Something other than a symbol, such as `f(x)`, is never in
            # `free_symbols`
            if self.substitute({sym: sympy.Dummy()}) != self:
                raise ValueError(
                    "Cannot differentiate %s with respect to %s" % (self, sym)
                )
        elif isinstance(sym, sympy.Indexed):
            self._elements_matching(sym)  # side-effect: raise ValueError
        return self.__class__._zero

    def _elements_matching(self, sym):
        """All elements of an `IndexedBase` in the expression that might be the
        same as the element `sym`.

        Returns a dict that maps each element, e.g. `t[i]`, to the Kronecker
        delta that is one if the element is `sym`.

        Raises:

        - {exc}`ValueError`: if the expression contains an indexed sum over
          such an element.
        """
        res = {}
        free_symbols = self.free_symbols
        for s in sorted(free_symbols, key=sympy.default_sort_key):
            delta = _delta_for_elements(s, sym)
            if delta == 0:
                continue
            # The free symbols of an indexed sum over `i` may include `t[i]`
            if not s.free_symbols <= free_symbols:
                raise ValueError(
                    "Cannot differentiate %s with respect to %s: it contains "
                    "a sum over %s. Call `doit` to write out the sum"
                    % (self, sym, s)
                )
            res[s] = delta
        return res

    @abstractmethod
    def _diff(self, sym):
        # Note: the "trivial" derivative (sym is not in free_symbols) is
        # handled in the main diff method. Any implementation of _diff can
        # assume a non-trivial derivative. For the derivatives of its operands,
        # it must call _partial_diff, as the main diff method already applies
        # the chain rule for the elements of an IndexedBase.
        raise NotImplementedError()

    def series_expand(self, param: Symbol, about, order: int) -> tuple:
        r"""Expand the expression as a truncated power series in a scalar
        parameter.

        When expanding an expression for a parameter $x$ about the point $x_0$
        up to order $N$, the resulting coefficients $(c_0, \dots, c_N)$ fulfill

        $$
        \text{expr}
            = \sum_{n=0}^{N} c_n (x - x_0)^n + O\left((x - x_0)^{N+1}\right)
        $$

        Arguments:

        - `param`: Expansion parameter $x$.
        - `about`: Point $x_0$ about which to expand, as a scalar.
        - `order`: Maximum order $N \ge 0$ of the expansion.

        Returns a tuple of length `order + 1`, where the entries are the
        expansion coefficients $(c_0, \dots, c_N)$.

        Raises:

        - {exc}`ValueError`: if a coefficient of the expression is singular at
          `about`, or if it contains a power such as $(x - x_0)^n$ with a
          symbolic exponent $n$. For an indexed sum over such an exponent, call
          `doit` before the expansion. This also applies to a coefficient that
          has different expansions for $x < x_0$ and $x > x_0$, such as $|x|$
          about zero, or if SymPy cannot find the expansion.
        - {exc}`ValueError`: if `param` is an element $t_j$ of an
          {class}`~sympy.tensor.indexed.IndexedBase`, and the expression
          depends on another element $t_i$ that is the same symbol if $i = j$.
          Substitute numbers for the indices before the expansion. This also
          applies to an indexed sum over $t_i$. Call `doit` to write out the
          sum.

        The expansion coefficients are "type-stable", in that they share a
        common base class with the original expression. In particular, this
        applies to "zero" coefficients:

        ```python
        >>> expr = KetSymbol("Psi", hs=0)
        >>> t = sympy.symbols("t")
        >>> assert expr.series_expand(t, 0, 1) == (expr, ZeroKet)

        ```

        As in {meth}`.QuantumExpression.diff`, the distance $x - x_0$ is real
        for a symbol $x$ that may have complex values, so that $c_1$ is the
        derivative at $x_0$. This matters if a scalar coefficient contains
        $x^*$, or the real or imaginary part of $x$, and for any adjoint. If
        $x$ was declared as `real=False`, such a coefficient cannot be
        expanded:

        ```python
        >>> x = sympy.symbols("x")
        >>> A = OperatorSymbol("A", hs=0)
        >>> expr = sympy.conjugate(x) * A
        >>> assert expr.series_expand(x, 0, 1) == (ZeroOperator, A)

        ```

        To expand in the real and imaginary part, substitute $x = a + i b$ with
        two real symbols $a$ and $b$:

        ```python
        >>> a, b = sympy.symbols("a, b", real=True)
        >>> expr = expr.substitute({x: a + sympy.I * b})
        >>> assert expr.series_expand(a, 0, 1) == (-sympy.I * b * A, A)
        >>> assert expr.series_expand(b, 0, 1) == (a * A, -sympy.I * A)

        ```
        """
        if isinstance(param, sympy.Indexed):
            for s in self._elements_matching(param):
                if s != param:
                    raise ValueError(
                        "Cannot expand %s in %s, because it depends on %s, "
                        "which may be the same symbol" % (self, param, s)
                    )
        expansion = self._series_expand(param, about, order)
        # _series_expand is generally not "type-stable", so we continue to
        # ensure the type-stability
        res = []
        for v in expansion:
            if v == 0 or v.is_zero:
                v = self._zero
            elif v == 1:
                v = self._one
            assert isinstance(v, self._base_cls)
            res.append(v)
        return tuple(res)

    def _series_expand(self, param, about, order):
        expr = self
        result = [_evaluate_at(expr, {param: about})]
        for n in range(1, order + 1):
            if not expr.is_zero:
                expr = expr.diff(param)
                result.append(
                    _evaluate_at(expr, {param: about}) / sympy.factorial(n)
                )
            else:
                result.append(expr)
        return tuple(result)

    def __add__(self, other):
        if not isinstance(other, self._base_cls):
            try:
                other = self.__class__._one * other
            except TypeError:
                pass
        if isinstance(other, self.__class__._base_cls):
            return self.__class__._plus_cls.create(self, other)
        else:
            return NotImplemented

    def __radd__(self, other):
        # addition is assumed to be commutative
        return self.__add__(other)

    def __mul__(self, other):
        from qalgebra.core.scalar_algebra import ScalarValue, is_scalar

        if not isinstance(other, self._base_cls):
            if is_scalar(other):
                other = ScalarValue.create(other)
                # if other was an ScalarExpression, the conversion above leaves
                # it unchanged
                return self.__class__._scalar_times_expr_cls.create(
                    other, self
                )
        if isinstance(other, self.__class__._base_cls):
            return self.__class__._times_cls.create(self, other)
        else:
            return NotImplemented

    def __rmul__(self, other):
        # multiplication with scalar is assumed to be commutative, but any
        # other multiplication is not
        from qalgebra.core.scalar_algebra import is_scalar

        if is_scalar(other):
            return self.__mul__(other)
        else:
            return NotImplemented

    def __sub__(self, other):
        return self + (-1) * other

    def __rsub__(self, other):
        return (-1) * self + other

    def __neg__(self):
        return (-1) * self

    def __truediv__(self, other):
        from qalgebra.core.scalar_algebra import _check_divisor

        _check_divisor(other)
        try:
            factor = _sympyOne / other
            return self * factor
        except TypeError:
            try:
                return super().__rmul__(other)
            except AttributeError:
                return NotImplemented

    def __pow__(self, other):
        if other == 0:
            return self._one
        elif other == 1:
            return self
        else:
            try:
                other_is_int = other == int(other)
            except TypeError:
                other_is_int = False
            if other_is_int:
                if other > 1:
                    return self.__class__._times_cls.create(
                        *[self for _ in range(other)]
                    )
                elif other < 1:
                    return 1 / self ** (-other)
                else:
                    raise ValueError("Invalid exponent %r" % other)
            else:
                return NotImplemented


class QuantumSymbol(QuantumExpression, metaclass=ABCMeta):
    """Symbolic element of an algebra.

    Arguments:

    - `label`: Label for the symbol, as a string or a symbolic label such as
      {class}`.StrLabel`.
    - `sym_args`: Optional scalar arguments. With zero `sym_args`, the
      resulting symbol is a constant. With one or more `sym_args`, it becomes a
      function.
    - `hs`: The {class}`.HilbertSpace` associated with the symbol. If a string
      or an integer, an implicit (sub-)instance of {class}`.LocalSpace` with a
      corresponding label will be created, or, for a tuple of strings or
      integers, a {class}`.ProductSpace`. The type of the implicit Hilbert
      space is set by {func}`.init_algebra`.
    """

    _rx_label = re.compile('^[A-Za-z][A-Za-z0-9]*(_[A-Za-z0-9().+-=]+)?$')

    def __init__(self, label, *sym_args, hs):
        from qalgebra.core.scalar_algebra import ScalarValue

        self._label = label
        sym_args = [ScalarValue.create(arg) for arg in sym_args]
        self._sym_args = tuple(sym_args)
        if isinstance(label, str):
            if not self._rx_label.match(label):
                raise ValueError(
                    "label '%s' does not match pattern '%s'"
                    % (label, self._rx_label.pattern)
                )
        elif isinstance(label, SymbolicLabelBase):
            self._label = label
        else:
            raise TypeError(
                "type of label must be str or SymbolicLabelBase, not %s"
                % type(label)
            )
        if isinstance(hs, (str, int)):
            hs = self._default_hs_cls(hs)
        elif isinstance(hs, tuple):
            hs = ProductSpace.create(*[self._default_hs_cls(h) for h in hs])
        self._hs = hs
        super().__init__(label, *sym_args, hs=hs)

    @property
    def label(self):
        """Label of the symbol."""
        return self._label

    @property
    def args(self):
        """Tuple of positional arguments, consisting of the label and possible
        `sym_args`.
        """
        return (self.label,) + self._sym_args

    @property
    def kwargs(self):
        """Dict of keyword arguments, containing only `hs`."""
        return {'hs': self._hs}

    @property
    def sym_args(self):
        """Tuple of {class}`.Scalar` arguments of the symbol."""
        return self._sym_args

    @property
    def space(self):
        """The Hilbert space associated with the symbol."""
        return self._hs

    def _diff(self, sym):
        # assume derivative is not zero (checked in QuantumExpression.diff)
        return self.__class__._derivative_cls(self, derivs={sym: 1})

    def _simplify_scalar(self, func):
        simplified_sym_args = [func(sym) for sym in self._sym_args]
        # For a BasisKet, `self.args` may contain the index instead of a label
        return self.create(self.args[0], *simplified_sym_args, hs=self.space)

    def _expand(self):
        return self

    @property
    def free_symbols(self):
        """Set of free SymPy symbols contained within the expression.

        These are all the symbols with respect to which the expression has a
        non-zero derivative, see {meth}`.QuantumExpression.diff`.
        """
        if self._free_symbols is None:
            try:
                res = self.label.free_symbols
                # TODO: anywhere else there are symbolic labels, symbols from
                # the labels should be included in the free_symbols, too
            except AttributeError:
                res = set()
            res.update(self._hs.free_symbols)
            res = res.union(*[sym.free_symbols for sym in self.sym_args])
            self._free_symbols = res
        return self._free_symbols

    def _adjoint(self):
        return self.__class__._adjoint_cls(self)


class QuantumOperation(QuantumExpression, Operation, metaclass=ABCMeta):
    """Base class for operations on quantum expressions.

    These are operations on quantum expressions within the same fundamental
    set.
    """

    # "same fundamental set" means all operandas are instances of _base_cls
    # Operations that involve objects from different sets (e.g.,
    # OperatorTimesKet) should directly subclass from QuantumExpression and
    # Operation

    _order_index = 1  # Operations are printed after "atomic" Expressions

    def __init__(self, *operands, **kwargs):
        for o in operands:
            assert isinstance(o, self.__class__._base_cls)
        op_spaces = [o.space for o in operands]
        self._space = ProductSpace.create(*op_spaces)
        super().__init__(*operands, **kwargs)

    @property
    def space(self):
        """Hilbert space of the operation result."""
        return self._space

    def _simplify_scalar(self, func):
        simplified_operands = []
        operands_have_changed = False
        for op in self.operands:
            new_op = op.simplify_scalar(func=func)
            simplified_operands.append(new_op)
            if new_op is not op:
                operands_have_changed = True
        if operands_have_changed:
            return self.create(*simplified_operands, **self.kwargs)
        else:
            return self


class SingleQuantumOperation(QuantumOperation, metaclass=ABCMeta):
    """Base class for operations on a single quantum expression."""

    def __init__(self, op, **kwargs):
        if not isinstance(op, self._base_cls):
            try:
                op = op * self.__class__._one
            except TypeError:
                pass
        super().__init__(op, **kwargs)

    @property
    def operand(self):
        """The expression that the operation acts on."""
        return self.operands[0]

    def _diff(self, sym):
        # most single-quantum-operations are linear, i.e. they commute with the
        # derivative. Those that are not must override _diff
        return self.__class__.create(
            self.operand._partial_diff(sym), **self.kwargs
        )

    def _series_expand(self, param, about, order):
        ope = self.operand.series_expand(param, about, order)
        return tuple(
            self.__class__.create(opet, **self.kwargs) for opet in ope
        )


class QuantumAdjoint(SingleQuantumOperation, metaclass=ABCMeta):
    """Base class for adjoints of quantum expressions."""

    def _expand(self):
        eo = self.operand.expand()
        if isinstance(eo, self.__class__._plus_cls):
            summands = [eoo.adjoint() for eoo in eo.operands]
            return self.__class__._plus_cls.create(*summands)
        return eo.adjoint()

    def _diff(self, sym):
        deriv = super()._diff(sym)
        # The conjugate of an imaginary symbol is `-sym`
        return -deriv if sym.is_imaginary else deriv

    def _series_expand(self, param, about, order):
        coeffs = super()._series_expand(param, about, order)
        if param.is_imaginary:  # see _diff
            return tuple((-1) ** n * c for (n, c) in enumerate(coeffs))
        return coeffs

    def _adjoint(self):
        return self.operand


class QuantumPlus(QuantumOperation, metaclass=ABCMeta):
    """General implementation of the addition of quantum expressions."""

    order_key = FullCommutativeHSOrder
    _neutral_element = None

    def __init__(self, *operands, **kwargs):
        if len(operands) <= 1:
            raise TypeError(
                "%s requires at least two operands" % self.__class__.__name__
            )
        super().__init__(*operands, **kwargs)

    def _expand(self):
        summands = [o.expand() for o in self.operands]
        return self.__class__._plus_cls.create(*summands)

    def _series_expand(self, param, about, order):
        tuples = (o.series_expand(param, about, order) for o in self.operands)
        res = (self.__class__._plus_cls.create(*tels) for tels in zip(*tuples))
        return res

    def _diff(self, sym):
        return sum(
            [o._partial_diff(sym) for o in self.operands], self.__class__._zero
        )

    def _adjoint(self):
        return self.__class__._plus_cls.create(
            *[o.adjoint() for o in self.operands]
        )


class QuantumTimes(QuantumOperation, metaclass=ABCMeta):
    """General implementation of the product of quantum expressions."""

    order_key = DisjunctCommutativeHSOrder
    _neutral_element = None

    def __init__(self, *operands, **kwargs):
        if len(operands) <= 1:
            raise TypeError(
                "%s requires at least two operands" % self.__class__.__name__
            )
        super().__init__(*operands, **kwargs)

    def factor_for_space(self, spc):
        """Factor the product with respect to the given Hilbert space `spc`.

        Returns a tuple of two products that, multiplied in this order, are
        equal to the original product. The first product contains the operands
        whose Hilbert space overlaps with `spc`, and the second product
        contains the remaining operands, which are disjunct from it. However,
        an operand also remains in the first product if it does not commute
        with everything to its right in that product. For example:

        ```python
        >>> A = OperatorSymbol('A', hs=LocalSpace(1) * LocalSpace(2))
        >>> B = OperatorSymbol('B', hs=2)
        >>> (A * B).factor_for_space(LocalSpace(1)) == (A, B)
        True
        >>> (B * A).factor_for_space(LocalSpace(1)) == (B * A, II)
        True

        ```
        """

        def not_on_spc(o):
            if spc == TrivialSpace:
                return o.space > TrivialSpace
            return (o.space & spc) is TrivialSpace

        ops_on_spc, ops_not_on_spc = split_off_right(
            self.operands, not_on_spc, key=self.__class__.order_key
        )
        return (
            self.__class__._times_cls.create(*ops_on_spc),
            self.__class__._times_cls.create(*ops_not_on_spc),
        )

    def _expand(self):
        return _expand_product(self.operands)

    def _series_expand(self, param, about, order):
        assert len(self.operands) > 1
        cfirst = self.operands[0].series_expand(param, about, order)
        if len(self.operands) > 2:
            crest = self.__class__(*self.operands[1:]).series_expand(
                param, about, order
            )
        else:
            # a single remaining operand needs to be treated explicitly because
            # we didn't use `create` for the `crest` above, for efficiency
            crest = self.operands[1].series_expand(param, about, order)
        return _series_expand_combine_prod(cfirst, crest, order)

    def _diff(self, sym):
        assert len(self.operands) > 1
        first = self.operands[0]
        rest = self.__class__._times_cls.create(*self.operands[1:])
        d_first, d_rest = (o._partial_diff(sym) for o in (first, rest))
        return d_first * rest + first * d_rest

    def _adjoint(self):
        return self.__class__._times_cls.create(
            *[o.adjoint() for o in reversed(self.operands)]
        )


class ScalarTimesQuantumExpression(
    CantSympify, QuantumExpression, Operation, metaclass=ABCMeta
):
    """Product of a {class}`.Scalar` and a {class}`.QuantumExpression`.

    Arguments:

    - `coeff`: The scalar coefficient. Any value that is not already a
      {class}`.Scalar` is converted to a {class}`.ScalarValue`.
    - `term`: The quantum expression that is multiplied by `coeff`.
    """

    @classmethod
    def create(cls, coeff, term):
        from qalgebra.core.scalar_algebra import Scalar, ScalarValue

        if not isinstance(coeff, Scalar):
            coeff = ScalarValue.create(coeff)
        return super().create(coeff, term)

    def __init__(self, coeff, term):
        from qalgebra.core.scalar_algebra import Scalar, ScalarValue

        if not isinstance(coeff, Scalar):
            coeff = ScalarValue.create(coeff)
        self._order_coeff = coeff
        self._order_args = KeyTuple([term._order_key])
        super().__init__(coeff, term)

    @property
    def coeff(self):
        """The scalar coefficient, as a {class}`.Scalar`."""
        return self.operands[0]

    @property
    def term(self):
        """The quantum expression that is multiplied by the coefficient."""
        return self.operands[1]

    def _substitute(self, var_map, safe=False):
        st = self.term.substitute(var_map)
        sc = substitute(self.coeff, var_map)
        if safe:
            return self.__class__(sc, st)
        else:
            return sc * st

    @property
    def free_symbols(self):
        return self.coeff.free_symbols | self.term.free_symbols

    def _adjoint(self):
        return self.coeff.conjugate() * self.term.adjoint()

    @property
    def _order_key(self):
        from qalgebra.printing.asciiprinter import QalgebraAsciiDefaultPrinter

        ascii = QalgebraAsciiDefaultPrinter().doprint
        t = self.term._order_key
        try:
            c = abs(float(self.coeff))  # smallest coefficients first
        except (ValueError, TypeError):
            c = float('inf')
        return KeyTuple(t[:2] + (c,) + t[3:] + (ascii(self.coeff),))

    @property
    def space(self):
        return self.operands[1].space

    def _expand(self):
        return _expand_product(self.operands)

    def _series_expand(self, param, about, order):
        ce = self.coeff.series_expand(param, about, order)
        te = self.term.series_expand(param, about, order)
        return _series_expand_combine_prod(ce, te, order)

    def _diff(self, sym):
        c, t = self.operands
        return c._partial_diff(sym) * t + c * t._partial_diff(sym)

    def _simplify_scalar(self, func):
        coeff, term = self.operands
        try:
            if isinstance(coeff.val, sympy.Basic):
                coeff = func(coeff)
        except AttributeError:
            # coeff is not a SymPy ScalarValue; leave it unchanged
            pass
        return coeff * term.simplify_scalar(func=func)

    def __complex__(self):
        if self.term is self.__class__._one:
            return complex(self.coeff)
        return NotImplemented

    def __float__(self):
        if self.term is self.__class__._one:
            return float(self.coeff)
        return NotImplemented


class QuantumDerivative(SingleQuantumOperation):
    r"""Symbolic partial derivative.

    This is the derivative

    $$
    \frac{\partial^n}{\partial x_1^{n_1} \dots \partial x_N^{n_N}}
        A(x_1, \dots, x_N); \qquad
    \text{with} \quad n = \sum_i n_i
    $$

    or, if `vals` is given, a symbolic representation of the derivative
    (partially) evaluated at a specific point:

    $$
    \left.\frac{\partial^n}{\partial x_1^{n_1} \dots \partial x_N^{n_N}}
        A(x_1, \dots, x_N) \right\vert_{x_1=v_1, \dots}
    $$

    The derivative is taken before the evaluation, so a value $v_i$ may contain
    any of the symbols $x_1, \dots, x_N$. The expression $A$ may also depend on
    symbols other than those of the derivative, and these can be evaluated as
    well.

    Arguments:

    - `op`: The {class}`.QuantumExpression` $A(x_1, \dots, x_N)$ of which to
      take the derivative.
    - `derivs`: A dictionary that maps symbols $x_i$ to the order $n_i$ of the
      derivative with respect to that symbol.
    - `vals`: If not None, a dictionary that maps symbols $x_i$ to values $v_i$
      for the point at which the derivative should be evaluated. The symbols
      may be any symbols of the derivative, and any symbols that `op` depends
      on.

    Raises:

    - {exc}`ValueError`: if `vals` contains a symbol that `op` does not depend
      on, if the order of the derivative with respect to a symbol is not
      positive, or if a symbol in `derivs` is a SymPy expression by which one
      cannot differentiate, such as $x^*$.
    - {exc}`TypeError`: if a symbol in `derivs` is not a SymPy object.

    For a symbol that is not known to be real, the derivative is defined for a
    real change of the symbol, see {meth}`.QuantumExpression.diff`. Unlike in
    that method, the elements $t_i$ and $t_j$ of an array are independent, so
    that the derivative of $A(t_i, t_j)$ with respect to $t_j$ is only with
    respect to the second argument, even if $i = j$.

    A {class}`.QuantumDerivative` is intended to be instantiated only inside
    the `_diff` method to which {meth}`.QuantumExpression.diff` delegates, for
    expressions that depend on scalar arguments in an implicit way. Generally,
    if a derivative can be calculated explicitly, the explicit form is
    preferred over the abstract {class}`.QuantumDerivative`.
    """

    simplifications = [
        derivative_via_diff,
    ]  # create -> ._diff
    # *Any* invocations of `create` will directly return the result of
    # `derivative_via_diff` (but with caching)

    @classmethod
    def create(cls, op, *, derivs, vals=None):
        """Instantiate the derivative.

        This is done by repeatedly calling the `_diff` method of the
        {class}`.QuantumExpression` `op` and evaluating the result at the given
        `vals`. The arguments are the same as for the direct instantiation of
        {class}`.QuantumDerivative`.

        Any value for a symbol that is not a symbol of the derivative is
        inserted in `op`, unless the value contains a symbol of the derivative.
        """
        # To ensure stable ordering in Expression._get_instance_key, we
        # explicitly convert `derivs` and `vals` to a tuple structure with a
        # custom sorting key.
        if not isinstance(derivs, tuple):
            derivs = cls._dict_to_ordered_tuple(dict(derivs))
        if not (isinstance(vals, tuple) or vals is None):
            vals = dict(vals)
            # The tuple structure comes from the `kwargs` of an existing
            # derivative, e.g. in `doit` or `apply_rules`. There, `op` may have
            # lost a symbol in `vals`, which is then irrelevant
            cls._check_vals(op, dict(derivs), vals)
            vals = cls._dict_to_ordered_tuple(vals)
        return super().create(op, derivs=derivs, vals=vals)

    def __init__(self, op, *, derivs, vals=None):
        self._derivs = defaultdict(int)
        self._n = 0
        syms = []
        for sym, n in dict(derivs).items():
            _check_diff_symbol(sym)
            syms.append(sym)
            n = int(n)
            if n <= 0:
                raise ValueError(
                    "Derivative wrt symbol %s must be be for an order "
                    "greater than zero, not %s" % (sym, n)
                )
            assert n > 0
            self._n += n
            self._derivs[sym] += n
        self._syms = set(syms)
        self._vals = {}
        if vals is not None:
            self._vals.update(vals)
            self._check_vals(op, self._syms, self._vals)

        self._ordered_derivs = self._dict_to_ordered_tuple(self._derivs)
        self._ordered_vals = self._dict_to_ordered_tuple(self._vals)
        # Expression._get_instance_key wouldn't work with mutable dicts
        super().__init__(
            op, derivs=self._ordered_derivs, vals=self._ordered_vals
        )

    @property
    def kwargs(self):
        """Keyword arguments for the instantiation of the derivative."""
        return OrderedDict(
            [
                ('derivs', self._ordered_derivs),
                ('vals', self._ordered_vals or None),
            ]
        )

    @property
    def minimal_kwargs(self):
        """Minimal keyword arguments for the instantiation of the derivative
        (excluding defaults).
        """
        if len(self._vals) == 0:
            return {'derivs': self._ordered_derivs}
        else:
            return self.kwargs

    @staticmethod
    def _dict_to_ordered_tuple(d):
        from qalgebra.printing.asciiprinter import QalgebraAsciiDefaultPrinter

        sort_key = (
            QalgebraAsciiDefaultPrinter().doprint
        )  # arbitrary, but stable
        return tuple([(s, d[s]) for s in sorted(d.keys(), key=sort_key)])

    @staticmethod
    def _check_vals(op, syms, vals):
        """Check that the derivative of `op` with respect to `syms` can be
        evaluated for all symbols in `vals`.
        """
        for sym in vals:
            if sym not in syms and sym not in op.free_symbols:
                raise ValueError(
                    "Derivative can only be evaluated for a symbol that it "
                    "depends on; not %s" % sym
                )

    def evaluate_at(self, vals):
        """Evaluate the derivative at a specific point.

        Arguments:

        - `vals`: A dictionary that maps symbols to values. The symbols may be
          any symbols of the derivative, and any symbols that the operand
          depends on. The values are combined with any values at which the
          derivative is already evaluated, but not inserted in them.

        Returns the evaluated derivative. Any value for a symbol that is not a
        symbol of the derivative is inserted in the operand, unless the value
        contains a symbol of the derivative:

        ```python
        >>> x, y = symbols('x, y')
        >>> dA = OperatorSymbol('A', x, y, hs=0).diff(x)
        >>> print(ascii(dA.evaluate_at({x: 1})))
        D_x A^(0)(x, y) |_(x=1)
        >>> print(ascii(dA.evaluate_at({y: 1})))
        D_x A^(0)(x, 1)
        >>> print(ascii(dA.evaluate_at({y: x})))
        D_x A^(0)(x, y) |_(y=x)

        ```

        Raises:

        - {exc}`ValueError`: if the derivative does not depend on one of the
          symbols in `vals`.
        """
        new_vals = {**self._vals, **vals}
        self._check_vals(self.operand, self._syms, new_vals)
        operand, kwargs = self._insert(
            {s: v for (s, v) in new_vals.items() if s not in self._syms},
            {s: v for (s, v) in new_vals.items() if s in self._syms},
        )
        if operand == self.operand:
            return self.__class__(operand, **kwargs)
        return self.__class__.create(operand, **kwargs)

    @property
    def derivs(self):
        """Mapping of symbols to the order of the derivative with respect to
        that symbol.

        Keys are ordered alphanumerically.
        """
        return OrderedDict(self._ordered_derivs)

    @property
    def syms(self):
        """Set of symbols with respect to which the derivative is taken."""
        return set(self._syms)

    @property
    def vals(self):
        """Mapping of symbols to values for which the derivative is to be
        evaluated.

        Keys are ordered alphanumerically.
        """
        return OrderedDict(self._ordered_vals)

    @property
    def free_symbols(self):
        """Set of free SymPy symbols contained within the expression."""
        if self._free_symbols is None:
            if len(self._vals) == 0:
                self._free_symbols = self.operand.free_symbols
            else:
                # bound symbols may not be atomic, so we have to replace them
                # with dummies
                dummy_map = {sym: sympy.Dummy() for sym in self._vals}
                operand = self.operand.substitute(dummy_map)
                self._free_symbols = {
                    sym
                    for sym in operand.free_symbols
                    if sym.free_symbols.isdisjoint(dummy_map.values())
                }
                for val in self._vals.values():
                    # val may be a plain number, without free_symbols
                    self._free_symbols.update(_free_symbols(val))
        return self._free_symbols

    @property
    def bound_symbols(self):
        """Set of SymPy symbols that are eliminated by evaluation."""
        if self._bound_symbols is None:
            res = set()
            self._bound_symbols = res.union(
                *[sym.free_symbols for sym in self._vals.keys()]
            )
        return self._bound_symbols

    @property
    def n(self):
        """The total order of the derivative.

        This is the sum of the order values in
        {attr}`.QuantumDerivative.derivs`.
        """
        return self._n

    def _diff(self, sym):
        if not isinstance(sym, sympy.Basic):
            raise TypeError("%s must be a Sympy symbol" % sym)
        for val in self._vals.values():
            if sym.free_symbols.issubset(_free_symbols(val)):
                # The point of the evaluation depends on `sym`. This includes
                # the case where `sym` is also a bound symbol.
                return self.__class__(self, derivs={sym: 1})
        if sym in self._vals.keys():
            return self.__class__._zero
        derivs = self._derivs.copy()
        derivs[sym] += 1
        return self.__class__(self.operand, derivs=derivs, vals=self._vals)

    def substitute(self, var_map):
        """Substitute sub-expressions.

        Arguments:

        - `var_map`: Dictionary with entries of the form `{expr:
          substitution}`.

        The result is the same as for a substitution after the derivative was
        taken. Replacing a symbol of the derivative with a value evaluates the
        derivative at that value, and so does replacing any other symbol with a
        value that contains a symbol of the derivative. A new symbol replaces a
        symbol of the derivative throughout:

        ```python
        >>> x, y, z = symbols('x, y, z')
        >>> dA = OperatorSymbol('A', x, y, hs=0).diff(x)
        >>> print(ascii(dA.substitute({x: 1, y: 2})))
        D_x A^(0)(x, 2) |_(x=1)
        >>> print(ascii(dA.substitute({y: x})))
        D_x A^(0)(x, y) |_(y=x)
        >>> print(ascii(dA.substitute({x: z})))
        D_z A^(0)(z, y)

        ```

        This also applies to an entry for a compound SymPy expression. If its
        value contains a symbol of the derivative, a new symbol takes the place
        of the expression:

        ```python
        >>> f = sympy.Function('f')
        >>> expr = OperatorSymbol('A', x, f(y), hs=0).diff(x)
        >>> print(ascii(expr.substitute({f(y): 2})))
        D_x A^(0)(x, 2)
        >>> print(ascii(expr.substitute({f(y): x})))
        D_x A^(0)(x, xi) |_(xi=x)

        ```

        The exception is an entry for a compound quantum expression, or for a
        SymPy expression that contains a symbol of the derivative. This
        replaces the expression inside of the operand, before the derivative is
        taken:

        ```python
        >>> A = OperatorSymbol('A', x, y, hs=0)
        >>> B = OperatorSymbol('B', x, hs=0)
        >>> print(ascii(dA.substitute({A: x * B})))
        B^(0)(x) + x * (D_x B^(0)(x))

        ```

        Returns the expression that results from the substitution.
        """
        return super().substitute(var_map)

    def _substitute(self, var_map, safe=False):
        if self in var_map:
            if not safe or (type(var_map[self]) == type(self)):
                return var_map[self]
        vals = {s: substitute(v, var_map) for (s, v) in self._vals.items()}
        # The symbols in `vals` are bound, so the entries in `var_map` don't
        # apply to them
        operand, kwargs = self._insert(
            {
                **var_map,
                **{s: v for (s, v) in vals.items() if s not in self._syms},
            },
            {s: v for (s, v) in vals.items() if s in self._syms},
        )
        if safe:
            return self.__class__(operand, **kwargs)
        return self.__class__.create(operand, **kwargs)

    def _insert(self, var_map, vals):
        """Insert values in the operand, without confusing any symbols.

        Arguments:

        - `var_map`: The substitutions to apply to the operand. An entry that
          would give a symbol of the derivative an additional meaning is not
          applied, but added to `vals`. The same is true for an entry that
          replaces a symbol of the derivative with anything but a new symbol.
        - `vals`: The values for symbols of the derivative.

        Returns the new operand, and a dict with the new `derivs` and `vals`.
        """
        op_map = {k: v for (k, v) in var_map.items() if k not in vals}
        vals = dict(vals)
        # `bound` are the symbols that must remain distinct from any other
        # symbol in the operand: those of the derivative, and the evaluated
        # ones. Entries in `op_map` that map a symbol to itself protect symbols
        # like `t[j]` from a substitution of `j`.
        bound = set(self._syms)
        new_syms = self._symbols_for_compound_keys(op_map)
        operand = self.operand.substitute(new_syms)
        op_map = {substitute(k, new_syms): v for (k, v) in op_map.items()}
        compound = set().union(
            *[_free_symbols(k) for k in op_map if not _is_symbol(k)]
        )
        while True:
            names = {s: _substitute_symbol(s, op_map) for s in bound}
            free = operand.substitute(
                {s: _placeholder(s) for s in bound}
            ).free_symbols
            # The free symbols of an indexed sum over `i` may include `t[i]`
            inserted = {
                s: _substitute_symbol(s, op_map)
                for s in free
                if s.free_symbols <= free
            }
            # Symbols that were already evaluated remain so if their value
            # still contains a symbol of the derivative, e.g. a renamed one
            new_names = set(names.values()) - free
            evaluated = {
                s: val
                for (s, val) in inserted.items()
                if s in self._vals
                and not new_names.isdisjoint(_free_symbols(val))
            }
            used = set().union(*[_free_symbols(v) for v in inserted.values()])
            if len(evaluated) == 0:
                # A symbol can only be renamed if the new name has no other
                # meaning
                evaluated = {
                    s: name
                    for (s, name) in names.items()
                    if name != s
                    and (
                        not _is_symbol(name)
                        or name in used
                        or any(
                            name in other.free_symbols
                            or other in name.free_symbols
                            for (o, other) in names.items()
                            if o != s and _is_symbol(other)
                        )
                        or s in compound
                    )
                }
            if len(evaluated) == 0:
                # None of the inserted values may contain a symbol in `bound`
                conflicts = used.intersection(names.values())
                evaluated = {
                    s: val
                    for (s, val) in inserted.items()
                    if not conflicts.isdisjoint(_free_symbols(val))
                }
            if len(evaluated) == 0:
                break
            for s, val in evaluated.items():
                vals.setdefault(s, val)
                op_map[s] = s
                bound.add(s)
        operand = operand.substitute(op_map)
        derivs = {names[s]: n for (s, n) in self._derivs.items()}
        vals = {
            names[s]: val
            for (s, val) in vals.items()
            if names[s] in derivs or names[s] in operand.free_symbols
        }
        return operand, {'derivs': derivs, 'vals': vals or None}

    def _symbols_for_compound_keys(self, op_map):
        """Return a dict that maps compound SymPy expressions to new symbols.

        The derivative can only be evaluated for a symbol. Thus, if the value
        for any compound expression in `op_map` might contain a symbol of the
        derivative, that expression must be replaced with a new symbol. This
        excludes expressions that depend on a symbol of the derivative, or on
        an evaluated symbol.
        """
        bound = self._syms | self._vals.keys()
        keys = [
            key
            for key in op_map
            if isinstance(key, sympy.Expr)
            and not (_is_symbol(key) or key.is_Matrix)
            and key.free_symbols.isdisjoint(bound)
        ]
        symbols = self.operand.free_symbols.union(
            *[_free_symbols(_substitute_symbol(s, op_map)) for s in bound]
        )
        if all(symbols.isdisjoint(_free_symbols(op_map[k])) for k in keys):
            return {}
        used = symbols | self.operand.bound_symbols
        for key, val in op_map.items():
            used |= _free_symbols(key) | _free_symbols(val)
        new_syms = {}
        for key in sorted(keys, key=sympy.default_sort_key):
            new_syms[key] = uniquely_named_symbol('xi', list(used))
            used.add(new_syms[key])
        return new_syms

    def _series_expand(self, param, about, order):
        # The derivative does not commute with the expansion if it is with
        # respect to `param`, so we need the general Taylor series, not the
        # term-by-term expansion of SingleQuantumOperation
        return QuantumExpression._series_expand(self, param, about, order)

    def _adjoint(self):
        adjoint = self.__class__(
            self.operand.adjoint(), derivs=self._derivs, vals=self._vals
        )
        # See QuantumAdjoint._diff
        n = sum(n for (s, n) in self._derivs.items() if s.is_imaginary)
        return adjoint if n % 2 == 0 else -adjoint


class QuantumIndexedSum(IndexedSum, SingleQuantumOperation, metaclass=ABCMeta):
    """Base class for indexed sums of quantum expressions.

    The derivative and the series expansion with respect to a symbol in the
    values of an {class}`.IndexOverList` write out the sum for that index. If
    this is not possible because the index is part of a label, the derivative
    remains unevaluated.
    """

    @property
    def space(self):
        """The Hilbert space of the sum's term."""
        return self.term.space

    def _expand(self):
        return self.__class__.create(self.term.expand(), ranges=self.ranges)

    def _adjoint(self):
        return self.__class__.create(self.term.adjoint(), ranges=self.ranges)

    def _diff(self, sym):
        if self._has_values_with(sym):
            try:
                expr = self._write_out_values_with(sym)
            except IndexValueError:
                raise
            except ValueError:  # the sum cannot be written out
                return self.__class__._derivative_cls(self, derivs={sym: 1})
            return expr._partial_diff(sym)
        return self.__class__.create(
            self.term._partial_diff(sym), ranges=self.ranges
        )

    def _has_values_with(self, sym):
        """Whether the sum runs over a list of values that depend on `sym`."""
        return any(
            isinstance(r, IndexOverList) and sym in r.free_symbols
            for r in self.ranges
        )

    def _write_out_values_with(self, sym):
        """Write out the sum for every index with values that depend on `sym`.

        Raises:

        - {exc}`ValueError`: if the sum cannot be written out, e.g. because the
          index is part of a label.
        """
        # The remaining index symbols must not be confused with the same
        # symbols in the values
        idx_syms = [s for s in self.free_symbols if isinstance(s, IdxSym)]
        sum = self.make_disjunct_indices(*idx_syms)
        return sum._doit_over_indices(
            [
                r.index_symbol
                for r in sum.ranges
                if isinstance(r, IndexOverList) and sym in r.free_symbols
            ]
        )

    def _series_expand(self, param, about, order):
        # The index symbols are bound, so they must not be confused with the
        # same symbols in `param` or `about`
        syms = {param} | getattr(about, 'free_symbols', set())
        idx_syms = [s for s in syms if isinstance(s, IdxSym)]
        sum = self.make_disjunct_indices(*idx_syms)
        if sum._has_values_with(param):
            try:
                expr = sum._write_out_values_with(param)
            except IndexValueError:
                raise
            except ValueError:  # the sum cannot be written out
                return QuantumExpression._series_expand(
                    sum, param, about, order
                )
            return expr._series_expand(param, about, order)
        return super(QuantumIndexedSum, sum)._series_expand(
            param, about, order
        )

    def __mul__(self, other):
        from qalgebra.core.scalar_algebra import is_scalar

        if isinstance(other, IndexedSum):
            other = other.make_disjunct_indices(self)
            self_new = self.make_disjunct_indices(other)
            new_ranges = self_new.ranges + other.ranges
            new_term = self_new.term * other.term
            # note that class may change, depending on type of new_term
            return new_term.__class__._indexed_sum_cls.create(
                new_term, ranges=new_ranges
            )
        elif is_scalar(other):
            return self.__class__._scalar_times_expr_cls.create(other, self)
        elif isinstance(other, ScalarTimesQuantumExpression):
            return other.coeff * (self * other.term)
        else:
            sum = self.make_disjunct_indices(other)
            new_term = sum.term * other
            return new_term.__class__._indexed_sum_cls.create(
                new_term, ranges=sum.ranges
            )

    def __rmul__(self, other):
        from qalgebra.core.scalar_algebra import is_scalar

        if isinstance(other, IndexedSum):
            self_new = self.make_disjunct_indices(other)
            other = other.make_disjunct_indices(self_new)
            new_ranges = other.ranges + self_new.ranges
            new_term = other.term * self_new.term
            # note that class may change, depending on type of new_term
            return new_term.__class__._indexed_sum_cls.create(
                new_term, ranges=new_ranges
            )
        elif is_scalar(other):
            return self.__class__._scalar_times_expr_cls.create(other, self)
        elif isinstance(other, ScalarTimesQuantumExpression):
            return other.coeff * (other.term * self)
        else:
            sum = self.make_disjunct_indices(other)
            new_term = other * sum.term
            return new_term.__class__._indexed_sum_cls.create(
                new_term, ranges=sum.ranges
            )


def _sum_over_list(term, idx, values):
    return IndexOverList(idx, values)


def _sum_over_range(term, idx, start_from, to, step=1):
    return IndexOverRange(idx, start_from=start_from, to=to, step=step)


def _sum_over_fockspace(term, idx, hs=None):
    if hs is None:
        return IndexOverFockSpace(idx, hs=term.space)
    else:
        return IndexOverFockSpace(idx, hs=hs)


def Sum(idx, *args, **kwargs):
    """Instantiator for an arbitrary indexed sum.

    This returns a function that instantiates the appropriate
    {class}`.QuantumIndexedSum` subclass for a given term expression. It is the
    preferred way to "manually" create indexed sum expressions, closely
    resembling the normal mathematical notation for sums.

    Arguments:

    - `idx`: The index symbol over which the sum runs, as an {class}`.IdxSym`.
    - `args`: Arguments that describe the values over which `idx` runs.
    - `kwargs`: Keyword arguments, used in addition to `args`.

    Returns an instantiator function that takes an arbitrary `term` that should
    generally contain the `idx` symbol, and returns an indexed sum over that
    `term` with the index range specified by the original `args` and `kwargs`.

    Raises:

    - {exc}`TypeError`: if `args` does not match any of the supported
      specifications of an index range.
    - {exc}`.IndexValueError`: if `args` is a tuple or list with a value that
      contradicts the assumptions of `idx`, e.g. a value of 1/2 for an integer
      index. This is a {exc}`ValueError`. It is raised by the instantiator
      function.

    There is considerable flexibility to specify concise `args` for a variety
    of index ranges. Assume the following setup:

    ```python
    >>> i = IdxSym('i'); j = IdxSym('j')
    >>> ket_i = BasisKet(FockIndex(i), hs=0)
    >>> ket_j = BasisKet(FockIndex(j), hs=0)
    >>> hs0 = LocalSpace('0')

    ```

    Giving `i` as the only argument will sum over the indices of the basis
    states of the Hilbert space of `term`:

    ```python
    >>> s = Sum(i)(ket_i)
    >>> unicode(s)
    '∑_{i ∈ ℌ₀} |i⟩⁽⁰⁾'

    ```

    You may also specify a Hilbert space manually:

    ```python
    >>> Sum(i, hs0)(ket_i) == Sum(i, hs=hs0)(ket_i) == s
    True

    ```

    Note that using {func}`.Sum` is much more readable than the equivalent
    "manual" instantiation:

    ```python
    >>> s == KetIndexedSum.create(
    ...     ket_i, ranges=(IndexOverFockSpace(i, hs=hs0),))
    True

    ```

    By nesting calls to {func}`.Sum`, you can instantiate sums running over
    multiple indices:

    ```python
    >>> unicode( Sum(i)(Sum(j)(ket_i * ket_j.dag())) )
    '∑_{i,j ∈ ℌ₀} |i⟩⟨j|⁽⁰⁾'

    ```

    Giving two integers in addition to the index `i` in `args`, the index will
    run between the two values:

    ```python
    >>> unicode( Sum(i, 1, 10)(ket_i) )
    '∑_{i=1}^{10} |i⟩⁽⁰⁾'
    >>> Sum(i, 1, 10)(ket_i) == Sum(i, 1, to=10)(ket_i)
    True

    ```

    You may also include an optional step width, either as a third integer or
    using the `step` keyword argument.

    ```python
    >>> #unicode( Sum(i, 1, 10, step=2)(ket_i) ) # TODO

    ```

    Lastly, by passing a tuple or list of values, the index will run over all
    the elements in that tuple or list:

    ```python
    >>> unicode( Sum(i, (1, 2, 3))(ket_i) )
    '∑_{i ∈ {1,2,3}} |i⟩⁽⁰⁾'

    ```

    The values may also be symbols, or any other SymPy expression. By default,
    the index is an integer, so its values must be integers, too, and a symbol
    without any assumptions counts as an integer. For example, the adjoint does
    not conjugate the value `x`:

    ```python
    >>> x = symbols('x')
    >>> A = OperatorSymbol('A', hs=0)
    >>> ascii( Sum(i, (x, 2))(i * A).dag().doit() )
    '(x + 2) * A^(0)H'

    ```

    If the values are not integers, or if a symbol may stand for something
    other than an integer, declare the index with `integer=None`:

    ```python
    >>> i = IdxSym('i', integer=None)
    >>> ascii( Sum(i, (x, 2))(i * A).dag().doit() )
    '(conjugate(x) + 2) * A^(0)H'
    >>> ascii( Sum(i, (sympy.I, 2))(i * A).dag().doit() )
    '(2 - I) * A^(0)H'

    ```

    See {class}`.IndexOverList` for details.
    """
    from qalgebra.core.hilbert_space_algebra import LocalSpace
    from qalgebra.core.scalar_algebra import ScalarValue
    from qalgebra.library.spin_algebra import SpinSpace

    dispatch_table = {
        tuple(): _sum_over_fockspace,
        (LocalSpace,): _sum_over_fockspace,
        (SpinSpace,): _sum_over_fockspace,
        (list,): _sum_over_list,
        (tuple,): _sum_over_list,
        (int,): _sum_over_range,
        (int, int): _sum_over_range,
        (int, int, int): _sum_over_range,
    }
    key = tuple((type(arg) for arg in args))
    try:
        idx_range_func = dispatch_table[key]
    except KeyError:
        raise TypeError("No implementation for args of type %s" % str(key))

    def sum(term):
        if isinstance(term, ScalarValue._val_types):
            term = ScalarValue.create(term)
        idx_range = idx_range_func(term, idx, *args, **kwargs)
        return term._indexed_sum_cls.create(term, ranges=(idx_range,))

    return sum


def ensure_local_space(hs, cls=LocalSpace):
    """Ensure that the given `hs` is an instance of {class}`.LocalSpace`.

    Arguments:

    - `hs`: The Hilbert space to check, or a label (string or integer) to
      convert.
    - `cls`: The class to which a string or integer label should be converted.
      Must be a subclass of {class}`.LocalSpace`.

    Returns `hs` unchanged if it already is a {class}`.LocalSpace`, or the
    instance of `cls` that results from the conversion of a label.

    Raises:

    - {exc}`TypeError`: if `hs` is not a {class}`.LocalSpace`, a string, or an
      integer, or if a label cannot be converted to `cls`.

    For example:

    ```python
    >>> srepr(ensure_local_space(0))
    "LocalSpace('0')"
    >>> srepr(ensure_local_space('tls'))
    "LocalSpace('tls')"
    >>> srepr(ensure_local_space(0, cls=LocalSpace))
    "LocalSpace('0')"
    >>> srepr(ensure_local_space(LocalSpace(0)))
    "LocalSpace('0')"
    >>> srepr(ensure_local_space(LocalSpace(0)))
    "LocalSpace('0')"
    >>> srepr(ensure_local_space(LocalSpace(0) * LocalSpace(1)))
    Traceback (most recent call last):
       ...
    TypeError: hs must be an instance of LocalSpace

    ```
    """
    if isinstance(hs, (str, int)):
        try:
            hs = cls(hs)
        except TypeError as exc_info:
            raise TypeError(
                "Cannot convert %s '%s' into a %s instance: %s"
                % (hs.__class__.__name__, hs, cls.__name__, str(exc_info))
            )
    if not isinstance(hs, LocalSpace):
        raise TypeError("hs must be an instance of LocalSpace")
    return hs


def _series_expand_combine_prod(c1, c2, order):
    """Given the result of the `c1._series_expand(...)` and
    `c2._series_expand(...)`, construct the result of
    `(c1*c2)._series_expand(...)`.
    """
    from qalgebra.core.scalar_algebra import Zero

    res = []
    c1 = list(c1)
    c2 = list(c2)
    for n in range(order + 1):
        summands = []
        for k in range(n + 1):
            if not (c1[k].is_zero or c2[n - k].is_zero):
                summands.append(c1[k] * c2[n - k])
        if len(summands) == 0:
            res.append(Zero)
        else:
            res.append(summands[0]._plus_cls.create(*summands))
    return tuple(res)


def _evaluate_at(expr, vals):
    """Insert the values in the dict `vals` for the symbols in `expr`.

    Unlike {meth}`.Expression.substitute`, this does not rename the symbols of
    a derivative.
    """
    if isinstance(expr, QuantumDerivative):
        syms = expr.syms | expr.operand.free_symbols
        new_vals = {s: v for (s, v) in vals.items() if s in syms}
        # For a symbol that is already evaluated, `expr` can only depend on it
        # through the values
        new_vals.update(
            {s: substitute(v, vals) for (s, v) in expr.vals.items()}
        )
        return expr.evaluate_at(new_vals)
    return expr.substitute(vals)


def _check_diff_symbol(sym):
    """Check that `sym` is an object by which SymPy can differentiate."""
    if not isinstance(sym, sympy.Basic):
        raise TypeError("%s needs to be a Sympy symbol" % sym)
    if not sym._diff_wrt:
        raise ValueError(
            "Cannot differentiate with respect to %s, which is not a scalar "
            "symbol" % sym
        )


def _delta_for_elements(s1, s2):
    """Kronecker delta for two symbols that is one if both are the same element
    of an `IndexedBase`.
    """
    from qalgebra.core.scalar_algebra import KroneckerDelta, One, Zero

    if not (isinstance(s1, sympy.Indexed) and isinstance(s2, sympy.Indexed)):
        return Zero
    if s1.base != s2.base or s1.rank != s2.rank:
        return Zero
    delta = One
    for i1, i2 in zip(s1.indices, s2.indices):
        delta *= KroneckerDelta(i1, i2)
    return delta


def _is_symbol(expr):
    return getattr(expr, 'is_symbol', False)


def _substitute_symbol(sym, var_map):
    """Apply `var_map` to a symbol, without converting the value to SymPy,
    except for a {class}`.ScalarValue` that wraps a symbol.
    """
    from qalgebra.core.scalar_algebra import ScalarValue

    if sym not in var_map:
        return substitute(sym, var_map)
    val = var_map[sym]
    if isinstance(val, ScalarValue) and _is_symbol(val.val):
        return val.val
    return val


def _expand_product(factors):
    eops = [o.expand() for o in factors]
    # store tuples of summands of all expanded factors
    eopssummands = [
        eo.operands if isinstance(eo, eo.__class__._plus_cls) else (eo,)
        for eo in eops
    ]
    # iterate over a cartesian product of all factor summands, form product
    # of each tuple and sum over result
    summands = []
    for combo in cartesian_product(*eopssummands):
        summand = combo[0]
        for c in combo[1:]:
            summand *= c
        summands.append(summand)
    ret = summands[0]
    for summand in summands[1:]:
        ret += summand
    if isinstance(ret, ret.__class__._plus_cls):
        return ret.expand()
    else:
        return ret
