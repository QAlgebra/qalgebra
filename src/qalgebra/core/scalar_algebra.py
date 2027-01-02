"""Implementation of the scalar (quantum) algebra."""

import cmath
from abc import ABCMeta
from collections import OrderedDict
from itertools import product as cartesian_product

import numpy
import sympy
from numpy import complex128, float64, int64
from sympy.concrete.delta import _simplify_delta
from sympy.core.function import AppliedUndef

from ..utils.indices import IdxSym, SymbolicLabelBase
from ..utils.numeric import to_python_number
from ..utils.ordering import KeyTuple
from ..utils.singleton import Singleton, singleton_object
from .abstract_quantum_algebra import (
    QuantumDerivative,
    QuantumExpression,
    QuantumIndexedSum,
    QuantumOperation,
    QuantumPlus,
    QuantumTimes,
)
from .algebraic_properties import (
    assoc,
    assoc_indexed,
    collect_scalar_powers,
    collect_scalar_summands,
    convert_to_scalars,
    distribute_minus_sign,
    filter_neutral,
    indexed_sum_over_const,
    indexed_sum_over_kronecker,
    match_replace,
    match_replace_binary,
    orderby,
    split_scalar_power,
)
from .hilbert_space_algebra import TrivialSpace

__all__ = [
    'Scalar',
    'ScalarValue',
    'ScalarExpression',
    'Zero',
    'One',
    'ScalarPlus',
    'ScalarTimes',
    'ScalarIndexedSum',
    'ScalarPower',
    'ScalarDerivative',
    'sqrt',
    'KroneckerDelta',
]

__private__ = ['is_scalar']

_sympyOne = sympy.sympify(1)


class Scalar(QuantumExpression, metaclass=ABCMeta):
    """Base class for scalars."""

    #: types that may be wrapped by `ScalarValue`
    _val_types = (int, float, complex, sympy.Basic, int64, complex128, float64)

    #: values that cannot be wrapped by `ScalarValue`
    #: (in addition to any non-finite float or complex number)
    _invalid = {sympy.oo, -sympy.oo, sympy.zoo, sympy.nan}

    @property
    def space(self):
        """The Hilbert space, {obj}`.TrivialSpace` by definition."""
        return TrivialSpace

    def conjugate(self):
        """Return the complex conjugate."""
        return self._adjoint()

    @property
    def real(self):
        """Real part."""
        return (self.conjugate() + self) / 2

    @property
    def imag(self):
        """Imaginary part."""
        return (self.conjugate() - self) * (sympy.I / 2)

    def __add__(self, other):
        if _is_array(other):
            return NotImplemented
        if other == 0:
            return self
        return super().__add__(other)

    def __sub__(self, other):
        if _is_array(other):
            return NotImplemented
        if other == 0:
            return self
        return super().__sub__(other)

    def __mul__(self, other):
        if _is_array(other):
            return NotImplemented
        if other == 1:
            return self
        elif other == 0:
            return Zero
        return super().__mul__(other)

    def __floordiv__(self, other):
        _check_divisor(other)
        if other is One:
            return self // 1  # Note: 3.5 // 1 == 3.0 != 3.5; -> NOT self
        try:
            # noinspection PyUnresolvedReferences
            return super().__floordiv__(other)
        except AttributeError:
            return NotImplemented

    def __truediv__(self, other):
        if _is_array(other):
            return NotImplemented
        _check_divisor(other)
        if other == 1:
            return self
        elif other == self:
            return One
        if isinstance(other, ScalarValue):
            other = other.val
        if isinstance(other, (float, complex, complex128, float64)):
            return (ScalarValue(1 / to_python_number(other))) * self
        elif isinstance(other, (int, sympy.Basic, int64)):
            return (ScalarValue(_sympyOne / other)) * self
        return super().__truediv__(other)

    def __mod__(self, other):
        _check_divisor(other)
        if other is One:
            return self % 1  # Note: 3.5 % 1 == 0.5; -> NOT Zero
        try:
            # noinspection PyUnresolvedReferences
            return super().__mod__(other)
        except AttributeError:
            return NotImplemented

    def __pow__(self, other):
        if _is_array(other):
            return NotImplemented
        return super().__pow__(other)

    def __radd__(self, other):
        if other == 0:
            return self
        return super().__radd__(other)

    def __rsub__(self, other):
        if other == 0:
            return -self
        return super().__rsub__(other)

    def __rmul__(self, other):
        if other == 1:
            return self
        elif other == 0:
            return Zero
        return super().__rmul__(other)

    def __rfloordiv__(self, other):
        if other == 0:
            return Zero
        try:
            # noinspection PyUnresolvedReferences
            return super().__rfloordiv__(other)
        except AttributeError:
            return NotImplemented

    def __rtruediv__(self, other):
        if other == 0:
            if self != 0:
                return Zero
        elif other == 1:
            return ScalarPower.create(self, -1)
        elif is_scalar(other):
            return other * ScalarPower.create(self, -1)
        try:
            # noinspection PyUnresolvedReferences
            return super().__rtruediv__(other)
        except AttributeError:
            return NotImplemented

    def __rmod__(self, other):
        if other == 0:
            return Zero
        try:
            # noinspection PyUnresolvedReferences
            return super().__rmod__(other)
        except AttributeError:
            return NotImplemented

    def __rpow__(self, other):
        if other == 0:
            return Zero
        elif other == 1:
            return One
        elif is_scalar(other):
            return ScalarPower.create(other, self)
        else:
            return NotImplemented


class ScalarValue(Scalar):
    """Wrapper around a numeric or symbolic value.

    The wrapped value may be of any of the following types:

    ```python
    >>> for t in ScalarValue._val_types:
    ...     print(t)
    <class 'int'>
    <class 'float'>
    <class 'complex'>
    <class 'sympy.core.basic.Basic'>
    <class 'numpy.int64'>
    <class 'numpy.complex128'>
    <class 'numpy.float64'>

    ```

    A numpy number is converted to the equal Python number.

    A {class}`.ScalarValue` behaves exactly like its wrapped value in all
    algebraic contexts:

    ```python
    >>> 5 * ScalarValue.create(2)
    10

    ```

    Any unknown attributes or methods will be forwarded to the wrapped value to
    ensure complete "duck-typing":

    ```python
    >>> alpha = ScalarValue(sympy.symbols('alpha', positive=True))
    >>> alpha.is_positive   # same as alpha.val.is_positive
    True
    >>> ScalarValue(5).is_positive
    Traceback (most recent call last):
      ...
    AttributeError: 'int' object has no attribute 'is_positive'

    ```

    Arguments:

    - `val`: The value to wrap.

    Raises:

    - {exc}`TypeError`: if `val` is not of a supported type.
    """

    @classmethod
    def create(cls, val):
        """Instantiate the {class}`.ScalarValue` while recognizing {obj}`.Zero`
        and {obj}`.One`.

        {class}`.Scalar` instances as `val` (including
        {class}`.ScalarExpression` instances) are left unchanged. This makes
        {meth}`.ScalarValue.create` a safe method for converting unknown
        objects to {class}`.Scalar`.

        Raises:

        - {exc}`ValueError`: if `val` is infinite or not a number.
        - {exc}`TypeError`: if `val` is not of a supported type.
        """
        number = val.val if isinstance(val, ScalarValue) else val
        if number in cls._invalid or (
            # This includes the numpy types. Note that nan != nan
            isinstance(number, (float, complex))
            and not cmath.isfinite(number)
        ):
            raise ValueError("Invalid value %r" % number)
        if isinstance(val, sympy.Float):
            # SymPy floats do not compare equal to integers
            if val == 0.0:
                return Zero
            elif val == 1.0:
                return One
        if val == 0:
            return Zero
        elif val == 1:
            return One
        elif isinstance(val, Scalar):
            return val
        else:
            # We instantiate ScalarValue directly to avoid the overhead of
            # super().create(). Thus, there is no caching for scalars (which is
            # probably a good thing)
            return cls(val)

    def __init__(self, val):
        if not isinstance(val, self._val_types):
            raise TypeError(
                "val must be one of "
                + ", ".join(["%s" % t for t in self._val_types])
            )
        val = to_python_number(val)
        self._val = val
        super().__init__(val)

    def __getattr__(self, name):
        if name == '__sympy__':
            # if we were to delegate __sympy__ to self.val, the _sympy_
            # conversion method would become inactive, as SymPy would think
            # that self is already a SymPy object
            return None
        return getattr(self.val, name)

    def _diff(self, sym):
        if isinstance(self.val, sympy.Basic):
            for element in self.val.free_symbols:
                if (
                    isinstance(element, sympy.Indexed)
                    and any(sym in i.free_symbols for i in element.indices)
                    and _diff_sympy(self.val, element) != 0
                ):
                    raise ValueError(
                        "Cannot differentiate %s with respect to %s, which is "
                        "an index of %s" % (self, sym, element)
                    )
            return ScalarValue.create(_diff_sympy(self.val, sym))
        else:
            return Zero

    def _simplify_scalar(self, func):
        if isinstance(self.val, sympy.Basic):
            return self.__class__.create(func(self.val))
        else:
            return self

    @property
    def val(self):
        """The wrapped scalar value."""
        return self._val

    @property
    def args(self):
        """Tuple containing the wrapped scalar value as its only element."""
        return (self._val,)

    def _series_expand(self, param, about, order):
        if isinstance(self.val, sympy.Basic):
            if isinstance(about, ScalarExpression):
                # SymPy does not support this expansion point
                return super()._series_expand(param, about, order)
            if about != 0:
                c = self.val.subs({param: about + param})
            else:
                c = self.val
            # SymPy cannot expand a polynomial with floating point exponents
            c = c.replace(
                lambda e: e.is_Pow and e.exp.is_Float and e.exp % 1 == 0,
                lambda e: e.base ** int(e.exp),
            )
            for power in c.atoms(sympy.Pow):
                # SymPy may not terminate for these powers
                base, exponent = power.as_base_exp()
                if exponent.is_number or param not in base.free_symbols:
                    continue
                if base.subs({param: 0}) in (0, sympy.zoo):
                    raise ValueError(
                        "Cannot expand %s about %s=%s, because the orders of "
                        "its terms depend on the symbolic exponent %s"
                        % (self, param, about, exponent)
                    )
            try:
                res = _expand_sympy(c, param, order)
            except ValueError as exc_info:
                raise ValueError(
                    "%s is singular at expansion point %s=%s, or cannot be "
                    "expanded: %s" % (self, param, about, exc_info)
                ) from exc_info
            return tuple([ScalarValue.create(c) for c in res])
        else:
            return tuple([self] + [Zero] * order)

    @property
    def real(self):
        """Real part, as an unwrapped value."""
        if hasattr(self.val, 'real'):
            return self.val.real
        else:
            # SymPy
            return self.val.as_real_imag()[0]

    @property
    def imag(self):
        """Imaginary part, as an unwrapped value."""
        if hasattr(self.val, 'imag'):
            return self.val.imag
        else:
            # SymPy
            return self.val.as_real_imag()[1]

    def _adjoint(self):
        return self.__class__(self.val.conjugate())

    def __eq__(self, other):
        if isinstance(other, ScalarValue):
            return self.val == other.val
        else:
            return to_python_number(self.val == to_python_number(other))

    def __lt__(self, other):
        if isinstance(other, ScalarValue):
            return self.val < other.val
        else:
            return to_python_number(self.val < to_python_number(other))

    def __le__(self, other):
        if isinstance(other, ScalarValue):
            return self.val <= other.val
        else:
            return to_python_number(self.val <= to_python_number(other))

    def __gt__(self, other):
        if isinstance(other, ScalarValue):
            return self.val > other.val
        else:
            return to_python_number(self.val > to_python_number(other))

    def __ge__(self, other):
        if isinstance(other, ScalarValue):
            return self.val >= other.val
        else:
            return to_python_number(self.val >= to_python_number(other))

    def __hash__(self):
        return hash(self.val)

    def __neg__(self):
        return self.create(-self.val)

    def __abs__(self):
        return self.create(abs(self.val))

    def __add__(self, other):
        if isinstance(other, ScalarValue):
            return self.create(self.val + other.val)
        elif isinstance(other, self._val_types):
            return self.create(self.val + to_python_number(other))
        elif not _is_array(other) and other == 1:
            return self.create(self.val + 1)
        else:
            return super().__add__(other)  # other == 0

    def __sub__(self, other):
        if isinstance(other, ScalarValue):
            return self.create(self.val - other.val)
        elif isinstance(other, self._val_types):
            return self.create(self.val - to_python_number(other))
        elif not _is_array(other) and other == 1:
            return self.create(self.val - 1)
        else:
            return super().__sub__(other)  # other == 0

    def __mul__(self, other):
        if isinstance(other, ScalarValue):
            return self.create(self.val * other.val)
        elif isinstance(other, self._val_types):
            return self.create(self.val * to_python_number(other))
        else:
            return super().__mul__(other)  # other == 0, 1

    def __floordiv__(self, other):
        _check_divisor(other)
        if isinstance(other, ScalarValue):
            return self.create(self.val // other.val)
        elif isinstance(other, self._val_types):
            return self.create(self.val // to_python_number(other))
        else:
            return super().__floordiv__(other)  # other == 0, 1

    def __truediv__(self, other):
        _check_divisor(other)
        if isinstance(other, ScalarValue):
            return self.create(self.val / other.val)
        elif isinstance(other, self._val_types):
            return self.create(self.val / to_python_number(other))
        else:
            return super().__truediv__(other)  # other == 0, 1

    def __mod__(self, other):
        _check_divisor(other)
        if isinstance(other, ScalarValue):
            return self.create(self.val % other.val)
        elif isinstance(other, self._val_types):
            return self.create(self.val % to_python_number(other))
        else:
            return super().__mod__(other)  # other == 0, 1

    def __pow__(self, other):
        _check_power(self, other)
        if isinstance(other, ScalarValue):
            return self.create(self.val**other.val)
        elif isinstance(other, self._val_types):
            return self.create(self.val ** to_python_number(other))
        else:
            return super().__pow__(other)  # other == 0, 1

    def __radd__(self, other):
        if other == 1:
            return self.create(1 + self.val)
        elif isinstance(other, self._val_types):
            return self.create(to_python_number(other) + self.val)
        else:
            return super().__radd__(other)  # other == 0

    def __rsub__(self, other):
        if other == 1:
            return self.create(1 - self.val)
        elif isinstance(other, self._val_types):
            return self.create(to_python_number(other) - self.val)
        else:
            return super().__rsub__(other)  # other == 0

    def __rmul__(self, other):
        if isinstance(other, self._val_types):
            return self.create(to_python_number(other) * self.val)
        else:
            return super().__rmul__(other)  # other == 0, 1

    def __rfloordiv__(self, other):
        _check_divisor(self)
        if other == 1:
            return self.create(1 // self.val)
        elif isinstance(other, self._val_types):
            return self.create(to_python_number(other) // self.val)
        else:
            return super().__rfloordiv__(other)  # other == 0

    def __rtruediv__(self, other):
        _check_divisor(self)
        if other == 1:
            return self.create(_sympyOne / sympy.sympify(self.val))
        elif isinstance(other, self._val_types):
            return self.create(
                sympy.sympify(to_python_number(other))
                / sympy.sympify(self.val)
            )
        else:
            return super().__rtruediv__(other)  # other == 0, 1/x -> x^(-1)

    def __rmod__(self, other):
        _check_divisor(self)
        if isinstance(other, self._val_types):
            return self.create(to_python_number(other) % self.val)
        else:
            return super().__rmod__(other)  # other == 0

    def __rpow__(self, other):
        _check_power(other, self)
        if isinstance(other, self._val_types):
            return self.create(to_python_number(other) ** self.val)
        else:
            return super().__rpow__(other)  # other == 0, 1

    def __complex__(self):
        return complex(self.val)

    def __int__(self):
        return int(self.val)

    def __float__(self):
        return float(self.val)

    def _sympy_(self):
        return sympy.sympify(self.val)


class ScalarExpression(Scalar, metaclass=ABCMeta):
    """Base class for scalars with non-scalar arguments.

    For example, a {class}`.BraKet` is a {class}`.Scalar`, but has arguments
    that are states.
    """

    _order_index = 1  # Expression scalars come after ScalarValue

    def __pow__(self, other):
        return ScalarPower.create(self, other)


@singleton_object
class Zero(Scalar, metaclass=Singleton):
    """The neutral element with respect to scalar addition.

    Equivalent to the scalar value zero:

    ```python
    >>> Zero == 0
    True

    ```
    """

    _order_name = 'ScalarValue'  # sort like ScalarValue(0)
    _hash_val = 0

    @property
    def args(self):
        return tuple()

    @property
    def val(self):
        """The equivalent Python value, 0."""
        return self._hash_val

    @property
    def real(self):
        """Real part."""
        return self

    @property
    def imag(self):
        """Imaginary part."""
        return self

    @property
    def _order_key(self):
        return KeyTuple(
            [
                self._order_index,
                self._order_name or self.__class__.__name__,
                self._order_coeff,
                KeyTuple([self.val]),
                self._order_kwargs,
            ]
        )

    def _diff(self, sym):
        return self

    def _adjoint(self):
        return self

    def __abs__(self):
        return self

    __neg__ = __abs__

    def __lt__(self, other):
        if isinstance(other, ScalarValue):
            return self._hash_val < other.val
        else:
            return to_python_number(self._hash_val < to_python_number(other))

    def __le__(self, other):
        if isinstance(other, ScalarValue):
            return self._hash_val <= other.val
        else:
            return to_python_number(self._hash_val <= to_python_number(other))

    def __gt__(self, other):
        if isinstance(other, ScalarValue):
            return self._hash_val > other.val
        else:
            return to_python_number(self._hash_val > to_python_number(other))

    def __ge__(self, other):
        if isinstance(other, ScalarValue):
            return self._hash_val >= other.val
        else:
            return to_python_number(self._hash_val >= to_python_number(other))

    def __add__(self, other):
        if isinstance(other, ScalarValue):
            return other
        elif isinstance(other, self._val_types):
            return ScalarValue.create(other)
        else:
            return super().__add__(other)

    def __sub__(self, other):
        if isinstance(other, ScalarValue):
            return -ScalarValue.create(other)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(-to_python_number(other))
        else:
            return super().__sub__(other)

    def __mul__(self, other):
        try:
            # if possible, keep the type of `other`
            return other._zero
        except AttributeError:
            return self if is_scalar(other) else NotImplemented

    def __floordiv__(self, other):
        _check_divisor(other)
        if isinstance(other, ScalarValue):
            return ScalarValue.create(0 // other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(0 // to_python_number(other))
        else:
            return super().__floordiv__(other)

    def __truediv__(self, other):
        _check_divisor(other)
        if isinstance(other, ScalarValue):
            return ScalarValue.create(0 / other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(0 / to_python_number(other))
        else:
            return super().__truediv__(other)

    def __mod__(self, other):
        _check_divisor(other)
        if isinstance(other, ScalarValue):
            return ScalarValue.create(0 % other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(0 % to_python_number(other))
        else:
            return super().__mod__(other)

    def __pow__(self, other):
        _check_power(self, other)
        if isinstance(other, ScalarValue):
            return ScalarValue.create(0**other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(0 ** to_python_number(other))
        else:
            return super().__pow__(other)

    def __radd__(self, other):
        if isinstance(other, self._val_types):
            return ScalarValue.create(other)
        else:
            return super().__radd__(other)

    __rsub__ = __radd__

    def __rmul__(self, other):
        if isinstance(other, self._val_types):
            return self
        else:
            return super().__rmul__(other)

    def __rfloordiv__(self, other):
        if isinstance(other, self._val_types):
            raise ZeroDivisionError("division or modulo by zero")
        else:
            return super().__rfloordiv__(other)

    def __rtruediv__(self, other):
        raise ZeroDivisionError("integer division or modulo by zero")

    __rmod__ = __rtruediv__

    def __rpow__(self, other):
        return One

    def __complex__(self):
        return 0j

    def __int__(self):
        return 0

    def __float__(self):
        return 0.0

    def _sympy_(self):
        return sympy.sympify(0)


@singleton_object
class One(Scalar, metaclass=Singleton):
    """The neutral element with respect to scalar multiplication.

    Equivalent to the scalar value one:

    ```python
    >>> One == 1
    True

    ```
    """

    _order_name = 'ScalarValue'  # sort like ScalarValue(1)
    _hash_val = 1

    @property
    def args(self):
        return tuple()

    @property
    def val(self):
        """The equivalent Python value, 1."""
        return self._hash_val

    @property
    def real(self):
        """Real part."""
        return self

    @property
    def imag(self):
        """Imaginary part."""
        return Zero

    @property
    def _order_key(self):
        return KeyTuple(
            [
                self._order_index,
                self._order_name or self.__class__.__name__,
                self._order_coeff,
                KeyTuple([self.val]),
                self._order_kwargs,
            ]
        )

    def _diff(self, sym):
        return Zero

    def __lt__(self, other):
        if isinstance(other, ScalarValue):
            return self._hash_val < other.val
        else:
            return to_python_number(self._hash_val < to_python_number(other))

    def __le__(self, other):
        if isinstance(other, ScalarValue):
            return self._hash_val <= other.val
        else:
            return to_python_number(self._hash_val <= to_python_number(other))

    def __gt__(self, other):
        if isinstance(other, ScalarValue):
            return self._hash_val > other.val
        else:
            return to_python_number(self._hash_val > to_python_number(other))

    def __ge__(self, other):
        if isinstance(other, ScalarValue):
            return self._hash_val >= other.val
        else:
            return to_python_number(self._hash_val >= to_python_number(other))

    def _adjoint(self):
        return self

    def __abs__(self):
        return self

    def __neg__(self):
        return ScalarValue(-1)

    def __add__(self, other):
        if isinstance(other, ScalarValue):
            return ScalarValue.create(1 + other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(1 + to_python_number(other))
        elif not _is_array(other) and other == 1:
            return ScalarValue(2)
        else:
            return super().__add__(other)

    def __sub__(self, other):
        if isinstance(other, ScalarValue):
            return ScalarValue.create(1 - other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(1 - to_python_number(other))
        elif not _is_array(other) and other == 1:
            return Zero
        else:
            return super().__sub__(other)

    def __mul__(self, other):
        if isinstance(other, self._val_types):
            return ScalarValue.create(other)
        elif isinstance(other, QuantumExpression):
            return other
        else:
            return NotImplemented

    def __floordiv__(self, other):
        _check_divisor(other)
        if isinstance(other, ScalarValue):
            return ScalarValue.create(1 // other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(1 // to_python_number(other))
        else:
            return super().__floordiv__(other)

    def __truediv__(self, other):
        _check_divisor(other)
        if isinstance(other, ScalarValue):
            return ScalarValue.create(1 / other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(1 / to_python_number(other))
        else:
            return super().__truediv__(other)

    def __mod__(self, other):
        _check_divisor(other)
        if isinstance(other, ScalarValue):
            return ScalarValue.create(1 % other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(1 % to_python_number(other))
        else:
            return super().__mod__(other)

    def __pow__(self, other):
        if isinstance(other, ScalarValue):
            return ScalarValue.create(1**other.val)
        elif isinstance(other, self._val_types):
            return ScalarValue.create(1 ** to_python_number(other))
        else:
            return super().__pow__(other)

    def __radd__(self, other):
        if isinstance(other, self._val_types):
            return ScalarValue.create(to_python_number(other) + 1)
        else:
            return super().__radd__(other)

    def __rsub__(self, other):
        if isinstance(other, self._val_types):
            return ScalarValue.create(to_python_number(other) - 1)
        else:
            return super().__rsub__(other)

    __rtruediv__ = __rmul__ = __rpow__ = __mul__

    def __rfloordiv__(self, other):
        if isinstance(other, self._val_types):
            return ScalarValue.create(to_python_number(other) // 1)
        else:
            return super().__rfloordiv__(other)

    def __rmod__(self, other):
        if isinstance(other, self._val_types):
            return ScalarValue.create(to_python_number(other) % 1)
        else:
            return super().__rmod__(other)

    def __complex__(self):
        return complex(1)

    def __int__(self):
        return 1

    def __float__(self):
        return 1.0

    def _sympy_(self):
        return _sympyOne


class ScalarPlus(QuantumPlus, Scalar):
    """Sum of scalars.

    Generally, {class}`.ScalarValue` instances are combined directly:

    ```python
    >>> alpha = ScalarValue.create(sympy.symbols('alpha'))
    >>> print(srepr(alpha + 1))
    ScalarValue(Add(Symbol('alpha'), Integer(1)))

    ```

    An unevaluated {class}`.ScalarPlus` remains only for
    {class}`.ScalarExpression` instances:

    ```python
    >>> braket = KetSymbol('Psi', hs=0).dag() * KetSymbol('Phi', hs=0)
    >>> print(srepr(braket + 1, indented=True))
    ScalarPlus(
        One,
        BraKet(
            KetSymbol(
                'Psi',
                hs=LocalSpace(
                    '0')),
            KetSymbol(
                'Phi',
                hs=LocalSpace(
                    '0'))))

    ```
    """

    _neutral_element = Zero
    _binary_rules = OrderedDict()
    simplifications = [
        assoc,
        convert_to_scalars,
        orderby,
        collect_scalar_summands,
        orderby,  # combined terms have a new coefficient
        match_replace_binary,
    ]

    def conjugate(self):
        """Return the complex conjugate of the sum."""
        return self.__class__.create(*[arg.conjugate() for arg in self.args])

    def __pow__(self, other):
        return ScalarPower.create(self, other)


class ScalarTimes(QuantumTimes, Scalar):
    """Product of scalars.

    Generally, {class}`.ScalarValue` instances are combined directly:

    ```python
    >>> alpha = ScalarValue.create(sympy.symbols('alpha'))
    >>> print(srepr(alpha * 2))
    ScalarValue(Mul(Integer(2), Symbol('alpha')))

    ```

    An unevaluated {class}`.ScalarTimes` remains only for
    {class}`.ScalarExpression` instances:

    ```python
    >>> braket = KetSymbol('Psi', hs=0).dag() * KetSymbol('Phi', hs=0)
    >>> print(srepr(braket * 2, indented=True))
    ScalarTimes(
        ScalarValue(
            2),
        BraKet(
            KetSymbol(
                'Psi',
                hs=LocalSpace(
                    '0')),
            KetSymbol(
                'Phi',
                hs=LocalSpace(
                    '0'))))

    ```
    """

    _neutral_element = One
    _binary_rules = OrderedDict()
    simplifications = [
        assoc,
        orderby,
        collect_scalar_powers,
        orderby,  # a combined power is a different factor
        filter_neutral,
        match_replace_binary,
        distribute_minus_sign,
    ]

    @classmethod
    def create(cls, *operands, **kwargs):
        """Instantiate the product while applying simplification rules.

        Any operand that is not a {class}`.Scalar` is converted to one first.
        """
        converted_operands = []
        for op in operands:
            if not isinstance(op, Scalar):
                op = ScalarValue.create(op)
            converted_operands.append(op)
        return super().create(*converted_operands, **kwargs)

    def conjugate(self):
        """Return the complex conjugate of the product."""
        return self.__class__.create(
            *[arg.conjugate() for arg in reversed(self.args)]
        )

    def __pow__(self, other):
        return ScalarPower.create(self, other)

    def _expand(self):
        eops = [o.expand() for o in self.operands]

        # store tuples of summands of all expanded factors
        def get_summands(x):
            if isinstance(x, self.__class__._plus_cls):
                return x.operands
            elif isinstance(x, ScalarValue) and isinstance(x.val, sympy.Add):
                return x.val.args
            else:
                return (x,)

        eopssummands = [get_summands(eo) for eo in eops]
        # iterate over a cartesian product of all factor summands, form product
        # of each tuple and sum over result
        summands = []
        for combo in cartesian_product(*eopssummands):
            summand = self.__class__._times_cls.create(*combo)
            summands.append(summand)
        ret = self.__class__._plus_cls.create(*summands)
        if isinstance(ret, self.__class__._plus_cls):
            return ret.expand()
        else:
            return ret


class ScalarIndexedSum(QuantumIndexedSum, Scalar):
    """Indexed sum over scalars.

    Arguments:

    - `term`: The {class}`.Scalar` or scalar value to sum over.
    - `ranges`: A tuple of index ranges, e.g. {class}`.IndexOverRange`
      instances.
    """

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

        This internally converts `term` to a {class}`.Scalar` before applying
        any rules.
        """
        if not isinstance(term, Scalar):
            term = ScalarValue.create(term)
        return super().create(term, ranges=ranges)

    def __init__(self, term, *, ranges):
        if not isinstance(term, Scalar):
            term = ScalarValue.create(term)
        super().__init__(term, ranges=ranges)

    def conjugate(self):
        """Return the complex conjugate of the indexed sum."""
        return self.__class__.create(self.term.conjugate(), ranges=self.ranges)

    @property
    def real(self):
        """Real part."""
        return self.__class__.create(self.term.real, ranges=self.ranges)

    @property
    def imag(self):
        """Imaginary part."""
        return self.__class__.create(self.term.imag, ranges=self.ranges)

    def _check_val_type(self, other):
        return isinstance(other, ScalarValue) or isinstance(
            other, Scalar._val_types
        )

    def __mul__(self, other):
        if _is_array(other):
            return NotImplemented
        # For "normal" indexed sums, we prefer to keep scalar factors in front
        # of the sum. For a ScalarIndexedSum, this doesn't make sense, though
        if self._check_val_type(other):
            sum = self
            try:
                idx_syms = [
                    s for s in other.free_symbols if isinstance(s, IdxSym)
                ]
                if len(idx_syms) > 0:
                    sum = self.make_disjunct_indices(*idx_syms)
            except AttributeError:
                pass
            return self.__class__.create(sum.term * other, ranges=sum.ranges)
        elif (
            isinstance(other, QuantumExpression)
            and other._indexed_sum_cls is None
        ):
            # There are no indexed sums over super-operators
            return other._scalar_times_expr_cls.create(self, other)
        else:
            return super().__mul__(other)

    def __rmul__(self, other):
        if self._check_val_type(other):
            sum = self
            try:
                idx_syms = [
                    s for s in other.free_symbols if isinstance(s, IdxSym)
                ]
                if len(idx_syms) > 0:
                    sum = self.make_disjunct_indices(*idx_syms)
            except AttributeError:
                pass
            return self.__class__.create(other * sum.term, ranges=sum.ranges)
        else:
            return super().__rmul__(other)

    def __pow__(self, other):
        if other == 0:
            return self._one
        elif other == 1:
            return self
        else:
            other = to_python_number(other)
            try:
                other_is_int = other == int(other)
            except TypeError:
                other_is_int = False
            if other_is_int:
                if other > 1:
                    res = self
                    for _ in range(other - 1):
                        res = res * self
                    return res
                else:
                    assert other < 1
                    return 1 / self ** (-other)
            else:
                return ScalarPower.create(self, other)


class ScalarPower(QuantumOperation, Scalar):
    r"""A scalar raised to a power.

    Generally, {class}`.ScalarValue` instances are exponentiated directly:

    ```python
    >>> alpha = ScalarValue.create(sympy.symbols('alpha'))
    >>> print(srepr(alpha**2))
    ScalarValue(Pow(Symbol('alpha'), Integer(2)))

    ```

    An unevaluated {class}`.ScalarPower` remains only for
    {class}`.ScalarExpression` instances, see e.g. {func}`.sqrt`.

    Arguments:

    - `b`: The base ({class}`.Scalar`).
    - `e`: The exponent ({class}`.Scalar`).

    As in SymPy, a power $b^e$ is the principal value $\exp(e \log b)$. The
    exponents in a power of a power are multiplied only if this is correct for
    any complex base, e.g. if the outer exponent is an integer:

    ```python
    >>> braket = KetSymbol('Psi', hs=0).dag() * KetSymbol('Phi', hs=0)
    >>> sqrt(braket) ** 2 == braket
    True
    >>> sqrt(braket**2) == braket
    False

    ```

    The complex conjugate of a power is always written as

    $$
    (b^e)^* = (b^*)^{e^*}
    $$

    If $e$ is not an integer, this assumes that $b$ is not a negative real
    number. There, the principal value is discontinuous: for $b = -4$ and
    $e = 1/2$, the conjugate of $b^e = 2i$ is $-2i$, but the right-hand side is
    $2i$. To avoid this, substitute the value of $b$ before taking the
    conjugate:

    ```python
    >>> sqrt(braket).conjugate() == sqrt(braket.conjugate())
    True
    >>> print(ascii(sqrt(braket).substitute({braket: -4}).conjugate()))
    -2*I

    ```
    """

    _rules = OrderedDict()
    simplifications = [convert_to_scalars, match_replace, split_scalar_power]

    def __init__(self, b, e):
        self._base = b
        self._exp = e
        super().__init__(b, e)

    @property
    def base(self):
        """The base of the power."""
        return self._base

    @property
    def exp(self):
        """The exponent."""
        return self._exp

    def __pow__(self, other):
        return ScalarPower.create(self, other)

    def _adjoint(self):
        return self.__class__.create(
            self._base.conjugate(), self._exp.conjugate()
        )

    def _expand(self):
        try:
            n = int(self.exp)
        except (TypeError, ValueError):
            return self
        if n != self.exp or n < 2:
            return self
        base = self.base.expand()
        if not isinstance(base, ScalarPlus):
            return base**n
        res = base
        for _ in range(n - 1):
            # `ScalarTimes.create` would combine equal factors to a power
            res = ScalarTimes(res, base).expand()
        return res

    def _diff(self, sym):
        if sym in self.exp.free_symbols:
            # The explicit derivative would contain the logarithm of the base,
            # which is not part of the algebra
            return self.__class__._derivative_cls(self, derivs={sym: 1})
        inner = self.base._diff(sym)
        if inner != 0:
            return (
                self.exp * ScalarPower.create(self.base, self.exp - 1) * inner
            )
        else:
            return Zero

    def _series_expand(self, param, about, order):
        if param not in self.free_symbols:
            return (self,) + (Zero,) * order
        if param in self.exp.free_symbols:
            b = self.base.series_expand(param, about, 0)
            self._check_nonzero_base(b[0], param, about)
            return super()._series_expand(param, about, order)
        if _has_integer_value(self.exp) and _is_positive_number(self.exp):
            # delegate to the _series_expand for ScalarTimes
            prod_ops = [self.base for _ in range(int(self.exp))]
            self_as_product = ScalarTimes(*prod_ops)
            return self_as_product.series_expand(param, about, order)
        # The derivative fulfills base * self' = exp * base' * self. Inserting
        # the series for `base` and `self` gives a recursive relation for the
        # coefficients of `self`.
        b = self.base.series_expand(param, about, order)
        self._check_nonzero_base(b[0], param, about)
        res = [b[0] ** self.exp]
        for n in range(1, order + 1):
            summands = [
                (k * self.exp - (n - k)) * b[k] * res[n - k]
                for k in range(1, n + 1)
            ]
            res.append(ScalarPlus.create(Zero, *summands) / (n * b[0]))
        return tuple(res)

    def _check_nonzero_base(self, base, param, about):
        """Raise a {exc}`ValueError` if `base`, the value of the base at the
        expansion point, is zero.
        """
        if base.is_zero:
            raise ValueError(
                "%s is singular at expansion point %s=%s."
                % (self, param, about)
            )


class ScalarDerivative(QuantumDerivative, Scalar):
    """Symbolic partial derivative of a scalar.

    See {class}`.QuantumDerivative`.
    """

    def __pow__(self, other):
        return ScalarPower.create(self, other)


def KroneckerDelta(i, j, simplify=True):
    """Kronecker delta symbol.

    Returns {obj}`.One` (`i` equals `j`), {obj}`.Zero` (`i` and `j` are
    non-symbolic and unequal), or a {class}`.ScalarValue` wrapping SymPy's
    {class}`~sympy.functions.special.tensor_functions.KroneckerDelta`.

    ```python
    >>> i, j = IdxSym('i'), IdxSym('j')
    >>> KroneckerDelta(i, i)
    One
    >>> KroneckerDelta(1, 2)
    Zero
    >>> KroneckerDelta(i, j)
    KroneckerDelta(i, j)

    ```

    By default, the Kronecker delta is returned in a simplified form, e.g.:

    ```python
    >>> KroneckerDelta((i+1)/2, (j+1)/2)
    KroneckerDelta(i, j)

    ```

    This may be suppressed by setting `simplify` to False:

    ```python
    >>> KroneckerDelta((i+1)/2, (j+1)/2, simplify=False)
    KroneckerDelta(i/2 + 1/2, j/2 + 1/2)

    ```

    Raises:

    - {exc}`TypeError`: if `i` or `j` is not an integer or SymPy expression.
      There is no automatic sympification of `i` and `j`.
    """
    from qalgebra.core.scalar_algebra import One, ScalarValue

    if not isinstance(i, (int, sympy.Basic)):
        raise TypeError(
            "i is not an integer or sympy expression: %s" % type(i)
        )
    if not isinstance(j, (int, sympy.Basic)):
        raise TypeError(
            "j is not an integer or sympy expression: %s" % type(j)
        )
    if i == j:
        return One
    else:
        delta = sympy.KroneckerDelta(i, j)
        if simplify:
            delta = _simplify_delta(delta)
        return ScalarValue.create(delta)


def sqrt(scalar):
    """Square root of a {class}`.Scalar` or scalar value.

    This always returns a {class}`.Scalar`, and uses a symbolic square root if
    possible (i.e., for non-floats):

    ```python
    >>> sqrt(2)
    sqrt(2)

    >>> sqrt(2.0)
    1.414213...

    >>> sqrt(-4.0)
    2j

    ```

    For a {class}`.ScalarExpression` argument, it returns a
    {class}`.ScalarPower` instance:

    ```python
    >>> braket = KetSymbol('Psi', hs=0).dag() * KetSymbol('Phi', hs=0)
    >>> nrm = sqrt(braket * braket.dag())
    >>> print(srepr(nrm, indented=True))
    ScalarPower(
        ScalarTimes(
            BraKet(
                KetSymbol(
                    'Phi',
                    hs=LocalSpace(
                        '0')),
                KetSymbol(
                    'Psi',
                    hs=LocalSpace(
                        '0'))),
            BraKet(
                KetSymbol(
                    'Psi',
                    hs=LocalSpace(
                        '0')),
                KetSymbol(
                    'Phi',
                    hs=LocalSpace(
                        '0')))),
        ScalarValue(
            Rational(1, 2)))

    ```

    Raises:

    - {exc}`TypeError`: if `scalar` is neither a {class}`.Scalar` nor a scalar
      value.
    """
    if isinstance(scalar, ScalarValue):
        scalar = scalar.val
    if scalar == 1:
        return One
    elif scalar == 0:
        return Zero
    elif isinstance(scalar, (float, float64)) and scalar < 0:
        # For a negative float, `numpy.sqrt` returns nan
        return ScalarValue.create(cmath.sqrt(scalar))
    elif isinstance(scalar, (float, complex, complex128, float64)):
        return ScalarValue.create(numpy.sqrt(scalar))
    elif isinstance(scalar, (int, sympy.Basic, int64)):
        return ScalarValue.create(sympy.sqrt(scalar))
    elif isinstance(scalar, Scalar):
        return scalar ** (_sympyOne / 2)
    else:
        raise TypeError("Unknown type of scalar: %r" % type(scalar))


def is_scalar(scalar):
    """Check if `scalar` is a {class}`.Scalar` or a scalar value.

    Specifically, whether `scalar` is an instance of {class}`.Scalar` or an
    instance of a numeric or symbolic type that could be wrapped in
    {class}`.ScalarValue`.

    For internal use only.
    """
    return isinstance(scalar, Scalar) or isinstance(scalar, Scalar._val_types)


def _has_integer_value(scalar):
    """Check if `scalar` is known to have an integer value.

    This includes floating point numbers such as 2.0, and symbols that are
    declared as an integer.
    """
    val = scalar.val if hasattr(scalar, 'val') else scalar
    if isinstance(val, sympy.Basic) and not val.is_number:
        return bool(val.is_integer)
    try:
        remainder = val - int(val)
    except (TypeError, ValueError):
        return False
    # SymPy floats do not compare equal to integers
    return bool(remainder == 0 or remainder == 0.0)


def _is_positive_number(scalar):
    """Check if `scalar` is a positive number (not symbolic)."""
    val = scalar.val if hasattr(scalar, 'val') else scalar
    if isinstance(val, sympy.Basic) and not val.is_number:
        return False
    try:
        return bool(val > 0)
    except TypeError:
        return False


def _is_real_fraction(scalar):
    """Check if `scalar` is a real number between (excluding) -1 and 1."""
    val = scalar.val if hasattr(scalar, 'val') else scalar
    if isinstance(val, sympy.Basic) and not val.is_number:
        return False
    try:
        return bool(-1 < val < 1)
    except TypeError:
        return False


def _diff_sympy(expr, sym):
    """Differentiate a SymPy expression for a real change of `sym`.

    SymPy only knows the derivative of the complex conjugate, of the real and
    imaginary part, and of the sign if `sym` was declared as real or imaginary.

    An element `t[j]` of an `IndexedBase` is independent of any other element
    `t[i]`, unlike in SymPy.
    """
    if isinstance(sym, sympy.Indexed):
        elements = {s for s in expr.atoms(sympy.Indexed) if s != sym}
        if any(s.base == sym.base for s in elements):
            x = sympy.Dummy('x', **sym.assumptions0)
            return _diff_sympy(expr.subs(sym, x), x).subs(x, sym)
    if sym.is_extended_real or sym.is_imaginary:
        return expr.diff(sym)

    def is_complex_sign(e):
        return (
            isinstance(e, sympy.sign)
            and sym in e.free_symbols
            and not (e.args[0].is_extended_real or e.args[0].is_imaginary)
        )

    def is_unevaluated(e):
        return (
            isinstance(e, sympy.Derivative)
            and e.variable_count == ((sym, 1),)
            and isinstance(e.expr, (sympy.conjugate, sympy.re, sympy.im))
        )

    def normalize(e):
        return e.args[0] / sympy.Abs(e.args[0])

    res = expr.replace(is_complex_sign, normalize).diff(sym)
    # The derivative of an absolute value contains the sign
    res = res.replace(is_complex_sign, normalize)
    # These functions commute with the derivative for a real change of `sym`
    return res.replace(
        is_unevaluated,
        lambda e: e.expr.func(_diff_sympy(e.expr.args[0], sym)),
    )


def _expand_sympy(expr, param, order):
    """Calculate the coefficients of a power series of a SymPy expression.

    Arguments:

    - `expr`: The SymPy expression, as a function of the distance from the
      expansion point.
    - `param`: The symbol in `expr` for that distance, which is assumed to be
      real.
    - `order`: The maximum order of the expansion.

    Returns a list of `order + 1` coefficients. Raises a {exc}`ValueError` if
    the expansion does not exist, or if SymPy cannot find it.

    Calling {func}`sympy.series.series.series` without a limit for the order
    may never return. Also, SymPy assumes a positive distance, which is wrong
    for an expression such as `Abs(param)`. Therefore, this uses the
    derivatives of `expr` if they exist. Otherwise, e.g. for `sin(x) / x`, it
    compares the expansions on both sides of the expansion point.
    """
    if expr.is_polynomial(param):
        coeffs = sympy.Poly(expr, param).all_coeffs()[::-1]
        return (coeffs + [sympy.S.Zero] * (order + 1))[: order + 1]
    if param.is_real is False:
        for func in expr.atoms(
            sympy.Abs,
            sympy.arg,
            sympy.conjugate,
            sympy.im,
            sympy.re,
            sympy.sign,
        ):
            if param in func.free_symbols:
                raise ValueError("%s is not a real symbol" % param)
    x = sympy.Dummy('x', real=True)
    expr = _eval_floor(expr.subs(param, x), x)
    for delta in expr.atoms(sympy.DiracDelta):
        if delta.args[0].subs(x, 0) in (0, 0.0):
            raise ValueError("%s is not a regular function" % delta)
    if not expr.has(sympy.Piecewise):
        coeffs = _expand_by_derivatives(expr, x, order)
        if coeffs is not None:
            return coeffs
    distance = sympy.Dummy('x', positive=True)
    one_sided_coeffs = []
    for side in (expr.subs(x, distance), expr.subs(x, -distance)):
        side = _resolve_signs(side, distance, order)
        for cond in side.atoms(sympy.core.relational.Relational):
            if (cond.lhs - cond.rhs).subs(distance, 0) in (0, 0.0):
                raise ValueError("cannot evaluate the condition %s" % cond)
        coeffs = _expand_by_derivatives(side, distance, order)
        if coeffs is None:
            coeffs = _expand_by_series(side, distance, order)
        one_sided_coeffs.append(coeffs)
    for n, (right, left) in enumerate(zip(*one_sided_coeffs)):
        if sympy.simplify(right - (-1) ** n * left) != 0:
            raise ValueError("the expansions on the two sides are different")
    return one_sided_coeffs[0]


def _eval_floor(expr, x):
    """Replace `floor` and related functions by their value around `x=0`.

    Raises a {exc}`ValueError` if the function is not constant around `x=0`.
    """
    if expr.has(sympy.ceiling, sympy.frac, sympy.Mod):
        expr = expr.rewrite(sympy.floor)
    for func in expr.atoms(sympy.floor):
        arg = func.args[0]
        arg0 = arg.subs(x, 0)
        re, im = arg0.as_real_imag()
        if x in arg.free_symbols and (
            arg0.is_finite is False
            or re.is_integer
            or (im.is_integer and not arg.is_real)
        ):
            raise ValueError("%s is not continuous" % func)
    return expr.replace(sympy.floor, lambda arg: sympy.floor(arg.subs(x, 0)))


def _resolve_signs(expr, x, order):
    """Rewrite the absolute value or sign of any term that is zero at `x=0`.

    The result is valid for infinitesimal positive `x`.
    """

    def resolve(e):
        arg = e.args[0]
        if x not in arg.free_symbols or arg.subs(x, 0) not in (0, 0.0):
            return e
        if arg.is_extended_real:
            coeffs = _expand_by_derivatives(arg, x, order + 1)
            if coeffs is None:
                coeffs = _expand_by_series(arg, x, order + 1)
            for coeff in coeffs:
                if coeff != 0:  # leading order
                    sign = sympy.sign(coeff)
                    break
            else:
                raise ValueError("the sign of %s is unknown" % arg)
            abs_val = sign * arg
        else:
            abs_val = sympy.sqrt(arg * sympy.conjugate(arg))
            sign = arg / abs_val
        if isinstance(e, sympy.Abs):
            return abs_val
        elif isinstance(e, sympy.sign):
            return sign
        else:
            return (1 + sign) / 2

    return expr.replace(
        lambda e: isinstance(e, (sympy.Abs, sympy.sign, sympy.Heaviside)),
        resolve,
    )


def _expand_by_derivatives(expr, x, order):
    """Calculate the coefficients of a Taylor series of `expr` about `x=0`.

    Returns None unless `expr` and its first `order + 1` derivatives are all
    regular. This includes one more derivative than required for the
    coefficients, so that the remainder has the correct order.
    """
    res = []
    for n in range(order + 2):
        for func in expr.atoms(sympy.sign, sympy.Heaviside, sympy.DiracDelta):
            if func.args[0].subs(x, 0) in (0, 0.0):
                return None  # discontinuity
        # Away from the peak, a delta function is zero. A symbol stands for
        # any generic value.
        expr = expr.replace(sympy.DiracDelta, lambda *args: sympy.S.Zero)
        try:
            val = expr.subs(x, 0)
        except TypeError:
            return None  # comparison with an invalid number
        val = val.replace(
            lambda e: isinstance(e, sympy.Integral)
            and any(len(lim) == 3 and lim[1] == lim[2] for lim in e.limits),
            lambda e: sympy.S.Zero,
        )
        if x in val.free_symbols or val.has(
            sympy.nan,
            sympy.zoo,
            sympy.oo,
            -sympy.oo,
            sympy.AccumBounds,
        ):
            return None
        for deriv in val.atoms(sympy.Derivative):
            if not isinstance(deriv.expr, AppliedUndef):
                return None  # SymPy does not know the derivative
        res.append(sympy.factor_terms(val / sympy.factorial(n)))
        # SymPy cannot differentiate the sign of a complex number
        expr = expr.replace(
            lambda e: isinstance(e, sympy.sign)
            and not e.args[0].is_extended_real,
            lambda e: e.args[0] / sympy.Abs(e.args[0]),
        ).diff(x)
    return res[:-1]


def _expand_by_series(expr, x, order):
    """Calculate the coefficients from a SymPy series about `x=0`.

    Raises a {exc}`ValueError` if there is no expansion in integer powers.
    """
    for func in expr.atoms(sympy.arg, sympy.atan2, sympy.log):
        # SymPy may not terminate for `arg` and `atan2`, and ignores a
        # logarithmic singularity inside another function
        if x in func.free_symbols and not (
            isinstance(func, sympy.log)
            and func.args[0].subs(x, 0).is_zero is False
        ):
            raise ValueError("the series of %s is unknown" % func)
    try:
        series = sympy.series(expr, x, 0, order + 1)
        remainder = series.getO()
        remainder_order = None if remainder is None else remainder.getn()
    except Exception as exc_info:
        # There is no common type for exceptions from SymPy
        raise ValueError(
            "SymPy cannot calculate the series (%s: %s)"
            % (type(exc_info).__name__, exc_info)
        ) from exc_info
    if remainder_order is not None and remainder_order < order + 1:
        raise ValueError("there is a term of order %s" % remainder_order)
    res = [sympy.S.Zero] * (order + 1)
    for term in sympy.Add.make_args(series.removeO().expand()):
        coeff, n = term.as_coeff_exponent(x)
        if x in coeff.free_symbols or coeff.has(
            sympy.nan, sympy.zoo, sympy.oo, -sympy.oo, sympy.AccumBounds
        ):
            raise ValueError("there is a term that is not a power")
        if not (n.is_integer and n.is_nonnegative):
            raise ValueError("there is a term of order %s" % n)
        if n <= order:
            res[int(n)] += coeff
    return res


def _is_array(obj):
    """Check if `obj` is a {class}`.Matrix` or a numpy array.

    In an operation with a scalar on the left, these must be handled by their
    own reflected methods, which act elementwise. In particular, a numpy array
    must not be compared to a number, as the comparison is elementwise, too.
    """
    from .matrix_algebra import Matrix

    return isinstance(obj, (Matrix, numpy.ndarray))


def _check_divisor(divisor):
    """Raise a {exc}`ZeroDivisionError` if the scalar `divisor` is zero.

    Without this check, the result would depend on the type of the zero: SymPy
    and NumPy return an infinite or undefined value, or even zero.
    """
    # SymPy floats do not compare equal to integers
    if is_scalar(divisor) and (divisor == 0 or divisor == 0.0):
        raise ZeroDivisionError("division or modulo by zero")


def _check_power(base, exponent):
    """Raise a {exc}`ZeroDivisionError` for a negative power of zero."""
    if isinstance(exponent, ScalarValue):
        exponent = exponent.val
    if isinstance(exponent, Scalar._val_types):
        if sympy.re(exponent).is_extended_negative:
            _check_divisor(base)


Scalar._zero = Zero
Scalar._one = One
Scalar._base_cls = Scalar
Scalar._scalar_times_expr_cls = ScalarTimes
Scalar._plus_cls = ScalarPlus
Scalar._times_cls = ScalarTimes
Scalar._adjoint_cls = lambda scalar: scalar.conjugate()
Scalar._adjoint_cls.create = Scalar._adjoint_cls  # mock Expression
Scalar._indexed_sum_cls = ScalarIndexedSum
Scalar._derivative_cls = ScalarDerivative
