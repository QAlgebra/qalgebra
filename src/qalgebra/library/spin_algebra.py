"""Definitions for an algebra on spin (angular momentum) Hilbert spaces, both
for integer and half-integer spin.
"""

from abc import ABCMeta
from collections import OrderedDict

import attr
import sympy
from sympy import SympifyError, sqrt, sympify

from ..core.hilbert_space_algebra import LocalSpace
from ..core.operator_algebra import LocalOperator, PseudoInverse
from ..core.state_algebra import BasisKet
from ..utils.indices import SpinIndex

__all__ = [
    'SpinSpace',
    'SpinBasisKet',
    'SpinOperator',
    'Jz',
    'Jplus',
    'Jminus',
]
__private__ = ['Jpjmcoeff', 'Jzjmcoeff', 'Jmjmcoeff']


class SpinSpace(LocalSpace):
    """A Hilbert space for an integer or half-integer spin system.

    For a given spin $N$, the resulting Hilbert space has dimension $2 N + 1$
    with levels labeled from $-N$ to $+N$ (as strings).

    For an integer spin:

    ```python
    >>> hs = SpinSpace(label=0, spin=1)
    >>> hs.dimension
    3
    >>> hs.basis_labels
    ('-1', '0', '+1')

    ```

    For a half-integer spin:

    ```python
    >>> hs = SpinSpace(label=0, spin=sympy.Rational(3, 2))
    >>> hs.spin
    3/2
    >>> hs.dimension
    4
    >>> hs.basis_labels
    ('-3/2', '-1/2', '+1/2', '+3/2')

    ```

    For convenience, you may also give `spin` as a tuple or a string:

    ```python
    >>> hs = SpinSpace(label=0, spin=(3, 2))
    >>> assert hs == SpinSpace(label=0, spin=sympy.Rational(3, 2))
    >>> hs = SpinSpace(label=0, spin='3/2')
    >>> assert hs == SpinSpace(label=0, spin=(3, 2))

    ```

    You may use custom labels, e.g.:

    ```python
    >>> hs = SpinSpace(label='s', spin='1/2', basis=('-', '+'))
    >>> hs.basis_labels
    ('-', '+')

    ```

    The labels "up" and "down" are recognized and printed as the appropriate
    arrow symbols:

    ```python
    >>> hs = SpinSpace(label='s', spin='1/2', basis=('down', 'up'))
    >>> unicode(BasisKet('up', hs=hs))
    '|↑⟩⁽ˢ⁾'
    >>> unicode(BasisKet('down', hs=hs))
    '|↓⟩⁽ˢ⁾'

    ```

    Arguments:

    - `label`: The label (subscript) of the Hilbert space, as a `str`, `int`,
      or {class}`.StrLabel`.
    - `spin`: The spin quantum number, as a number, a string, or a tuple of
      numerator and denominator.
    - `basis`: A tuple of labels for the basis states, ordered from the lowest
      to the highest level. If None, the labels are the spin quantum numbers.
    - `local_identifiers`: See {class}`.LocalSpace`.
    - `order_index`: See {class}`.LocalSpace`.

    Raises:

    - {exc}`ValueError`: if `spin` is not an integer or half-integer greater
      than zero, or if `basis` is `('up', 'down')` or `('+', '-')`, which is
      the wrong order.
    """

    _basis_label_types = (str, SpinIndex)  # acceptable types for labels

    def __init__(
        self,
        label,
        *,
        spin,
        basis=None,
        local_identifiers=None,
        order_index=None,
    ):
        if isinstance(spin, tuple):
            spin = sympy.sympify(spin[0]) / spin[1]
        else:
            spin = sympy.sympify(spin)
        self._spin = spin
        if not (2 * spin).is_integer:
            raise ValueError(
                "spin %s must be an integer or half-integer" % spin
            )
        try:
            dimension = int(2 * spin) + 1
        except TypeError:
            raise ValueError(
                "spin %s must be an integer or half-integer" % spin
            )
        if dimension <= 1:
            raise ValueError("spin %s must be greater than zero" % spin)
        bottom = -spin
        default_basis = tuple(
            [SpinIndex._static_render(bottom + n) for n in range(dimension)]
        )
        if basis is None:
            basis = default_basis
        else:
            basis = tuple([str(basis_label) for basis_label in basis])
            # sometimes people don't think and use some of the "canonical" TLS
            # labels in the wrong order. We can catch it, so why not?
            if basis == ('up', 'down') or basis == ('+', '-'):
                raise ValueError(
                    "Invalid basis: you've switched %s and %s" % basis
                )
        super().__init__(
            label=label,
            basis=basis,
            dimension=dimension,
            local_identifiers=local_identifiers,
            order_index=order_index,
        )

        # rewrite the kwargs from super()
        self._kwargs = OrderedDict(
            [
                ('spin', self._spin),
                ('basis', self._basis),
                ('local_identifiers', self._sorted_local_identifiers),
                ('order_index', self._order_index),
            ]
        )
        self._minimal_kwargs = self._kwargs.copy()
        # The defaults are recognized by value, so that they are also dropped
        # when re-instantiating from the full `kwargs`
        if self._basis == default_basis:
            del self._minimal_kwargs['basis']
        if len(self._sorted_local_identifiers) == 0:
            del self._minimal_kwargs['local_identifiers']
        if self._order_index == float('inf'):
            del self._minimal_kwargs['order_index']

    def next_basis_label_or_index(self, label_or_index, n=1):
        """Return the label of the basis state that follows the given one.

        More generally, if `n` is given, return the label of the `n`'th next
        basis state; `n` may also be negative to obtain the labels of previous
        basis states. Returns a `str` label if `label_or_index` is a `str` or
        `int`, or a {class}`.SpinIndex` if `label_or_index` is a
        {class}`.SpinIndex`.

        Arguments:

        - `label_or_index`: If `int`, the zero-based index of a basis state; if
          `str`, the label of a basis state; if {class}`.SpinIndex`, a symbolic
          label.
        - `n`: The increment (`int`).

        Raises:

        - {exc}`IndexError`: if going beyond the last or first basis state, or
          if `label_or_index` is an `int` that is not the index of any basis
          state. This is not checked for a {class}`.SpinIndex`.
        - {exc}`ValueError`: if `label_or_index` is a `str` that is not the
          label of any basis state in the Hilbert space.
        - {exc}`TypeError`: if `label_or_index` is not an `int`, a `str`, or a
          {class}`.SpinIndex`.

        Unlike {meth}`.LocalSpace.next_basis_label_or_index`, this method never
        returns an integer index, which would not be accepted when
        instantiating a {class}`.BasisKet` for a {class}`.SpinSpace`.
        """
        if isinstance(label_or_index, int):
            new_index = label_or_index + n
            for index in (label_or_index, new_index):
                if index < 0:
                    raise IndexError("index %d < 0" % index)
                if index >= self.dimension:
                    raise IndexError(
                        "index %d out of range for basis %s"
                        % (index, self._basis)
                    )
            return self.basis_labels[new_index]
        elif isinstance(label_or_index, str):
            label_index = self.basis_labels.index(label_or_index)
            new_index = label_index + n
            if (new_index < 0) or (new_index >= len(self._basis)):
                raise IndexError(
                    "index %d out of range for basis %s"
                    % (new_index, self._basis)
                )
            return self.basis_labels[new_index]
        elif isinstance(label_or_index, SpinIndex):
            return attr.evolve(label_or_index, expr=label_or_index.expr + n)
        else:
            raise TypeError(
                "Invalid type for label_or_index: %s"
                % label_or_index.__class__.__name__
            )

    @property
    def spin(self) -> sympy.Rational:
        """The spin quantum number associated with the {class}`.SpinSpace`.

        This is a SymPy integer or half-integer.
        """
        return self._spin

    @property
    def multiplicity(self) -> int:
        """The multiplicity of the Hilbert space, $2 S + 1$.

        This is equivalent to the dimension:

        ```python
        >>> hs = SpinSpace('s', spin=sympy.Rational(3, 2))
        >>> hs.multiplicity == 4 == hs.dimension
        True

        ```
        """
        return int(2 * self._spin) + 1


def SpinBasisKet(*numer_denom, hs):
    """Constructor for a {class}`.BasisKet` for a {class}`.SpinSpace`.

    For a half-integer spin system:

    ```python
    >>> hs = SpinSpace('s', spin=(3, 2))
    >>> assert SpinBasisKet(1, 2, hs=hs) == BasisKet("+1/2", hs=hs)

    ```

    For an integer spin system:

    ```python
    >>> hs = SpinSpace('s', spin=1)
    >>> assert SpinBasisKet(1, hs=hs) == BasisKet("+1", hs=hs)

    ```

    The arguments are the spin quantum number also for a Hilbert space with a
    custom `basis`:

    ```python
    >>> hs_custom = SpinSpace('s', spin=(1, 2), basis=('down', 'up'))
    >>> assert SpinBasisKet(1, 2, hs=hs_custom) == BasisKet("up", hs=hs_custom)

    ```

    Note that `BasisKet(1, hs=hs)` with an integer index (which would
    hypothetically refer to `BasisKet("0", hs=hs)`) is not allowed for spin
    systems:

    ```python
    >>> BasisKet(1, hs=hs)
    Traceback (most recent call last):
        ...
    TypeError: label_or_index must be an instance of one of str, SpinIndex; not int

    ```

    Arguments:

    - `numer_denom`: For an integer spin, the quantum number of the basis state
      as a single positional argument. For a half-integer spin, the numerator
      and the denominator of the quantum number as two positional arguments,
      where the denominator must be 2.
    - `hs`: The {class}`.SpinSpace` in which the basis state is defined.

    Raises:

    - {exc}`TypeError`: if `hs` is not a {class}`.SpinSpace`, or if the wrong
      number of positional arguments is given.
    - {exc}`ValueError`: if any of the positional arguments are out of range
      for the given `hs`, or if they are not the quantum number of any state.
    """
    try:
        spin_numer, spin_denom = hs.spin.as_numer_denom()
    except AttributeError:
        raise TypeError(
            "hs=%s for SpinBasisKet must be a SpinSpace instance" % hs
        )
    assert spin_denom in (1, 2)
    if spin_denom == 1:  # integer spin
        if len(numer_denom) != 1:
            raise TypeError(
                "SpinBasisKet requires exactly one positional argument for an "
                "integer-spin Hilbert space"
            )
        numer = numer_denom[0]
        if numer < -spin_numer or numer > spin_numer:
            raise ValueError(
                "spin quantum number %s must be in range (%s, %s)"
                % (numer, -spin_numer, spin_numer)
            )
        quantum_number = sympify(numer)
    else:  # half-integer spin
        if len(numer_denom) != 2:
            raise TypeError(
                "SpinBasisKet requires exactly two positional arguments for a "
                "half-integer-spin Hilbert space"
            )
        numer, denom = numer_denom
        numer = int(numer)
        denom = int(denom)
        if denom != 2:
            raise ValueError(
                "The second positional argument (denominator of the spin "
                "quantum number) must be 2, not %s" % denom
            )
        if numer < -spin_numer or numer > spin_numer:
            raise ValueError(
                "spin quantum number %s/%s must be in range (%s/2, %s/2)"
                % (numer, denom, -spin_numer, spin_numer)
            )
        quantum_number = sympy.Rational(numer, denom)
    index = quantum_number + hs.spin
    if not index.is_Integer:
        raise ValueError(
            "%s is not the quantum number of any state in a Hilbert space "
            "with spin %s" % (quantum_number, hs.spin)
        )
    return BasisKet(hs.basis_labels[int(index)], hs=hs)


class SpinOperator(LocalOperator, metaclass=ABCMeta):
    """Base class for operators in a spin space.

    Arguments:

    - `args`: The positional arguments of the operator, see
      {class}`.LocalOperator`.
    - `hs`: The {class}`.SpinSpace` on which the operator acts.

    Raises:

    - {exc}`TypeError`: if `hs` is not a {class}`.SpinSpace`.
    """

    _hs_cls = SpinSpace

    def __init__(self, *args, hs):
        super().__init__(*args, hs=hs)
        if not isinstance(self.space, SpinSpace):
            raise TypeError(
                "hs %s must be an instance of SpinSpace" % self.space
            )


class Jz(SpinOperator):
    r"""Spin (angular momentum) operator in the z-direction.

    $\Op{J}_z$ is the $z$ component of a general spin operator acting on a
    particular {class}`.SpinSpace` `hs` with well-defined spin quantum number
    $s$. It is Hermitian:

    ```python
    >>> hs = SpinSpace(1, spin=(1, 2))
    >>> print(ascii(Jz(hs=hs).adjoint()))
    J_z^(1)

    ```

    {class}`.Jz`, {class}`.Jplus`, and {class}`.Jminus` satisfy the angular
    momentum commutator algebra:

    ```python
    >>> print(ascii((Jz(hs=hs) * Jplus(hs=hs) -
    ...              Jplus(hs=hs)*Jz(hs=hs)).expand()))
    J_+^(1)

    >>> print(ascii((Jz(hs=hs) * Jminus(hs=hs) -
    ...              Jminus(hs=hs)*Jz(hs=hs)).expand()))
    -J_-^(1)

    >>> print(ascii((Jplus(hs=hs) * Jminus(hs=hs)
    ...              - Jminus(hs=hs)*Jplus(hs=hs)).expand()))
    2 * J_z^(1)
    >>> Jplus(hs=hs).dag() == Jminus(hs=hs)
    True
    >>> Jminus(hs=hs).dag() == Jplus(hs=hs)
    True

    ```

    Printers should represent this operator with the default identifier:

    ```python
    >>> Jz._identifier
    'J_z'

    ```

    A custom identifier may be defined using the `local_identifiers` argument
    of `hs`.

    Arguments:

    - `hs`: The {class}`.SpinSpace` on which the operator acts.
    """

    _identifier = 'J_z'

    def __init__(self, *, hs):
        super().__init__(hs=hs)

    def _adjoint(self):
        return self

    def _pseudo_inverse(self):
        return PseudoInverse(self)


class Jplus(SpinOperator):
    r"""Raising operator of a spin space.

    $\Op{J}_{+} = \Op{J}_x + i \Op{J}_y$ is the raising ladder operator of a
    general spin operator acting on a particular {class}`.SpinSpace` `hs` with
    well-defined spin quantum number $s$. Its adjoint is the lowering operator:

    ```python
    >>> hs = SpinSpace(1, spin=(1, 2))
    >>> print(ascii(Jplus(hs=hs).adjoint()))
    J_-^(1)

    ```

    {class}`.Jz`, {class}`.Jplus`, and {class}`.Jminus` satisfy the angular
    momentum commutator algebra, see {class}`.Jz`.

    Printers should represent this operator with the default identifier:

    ```python
    >>> Jplus._identifier
    'J_+'

    ```

    A custom identifier may be defined using the `local_identifiers` argument
    of `hs`.

    Arguments:

    - `hs`: The {class}`.SpinSpace` on which the operator acts.
    """

    _identifier = 'J_+'

    def __init__(self, *, hs):
        super().__init__(hs=hs)

    def _adjoint(self):
        return Jminus(hs=self.space)

    def _pseudo_inverse(self):
        return PseudoInverse(self)


class Jminus(SpinOperator):
    r"""Lowering operator of a spin space.

    $\Op{J}_{-} = \Op{J}_x - i \Op{J}_y$ is the lowering ladder operator of a
    general spin operator acting on a particular {class}`.SpinSpace` `hs` with
    well-defined spin quantum number $s$. Its adjoint is the raising operator:

    ```python
    >>> hs = SpinSpace(1, spin=(1, 2))
    >>> print(ascii(Jminus(hs=hs).adjoint()))
    J_+^(1)

    ```

    {class}`.Jz`, {class}`.Jplus`, and {class}`.Jminus` satisfy the angular
    momentum commutator algebra, see {class}`.Jz`.

    Printers should represent this operator with the default identifier:

    ```python
    >>> Jminus._identifier
    'J_-'

    ```

    A custom identifier may be defined using the `local_identifiers` argument
    of `hs`.

    Arguments:

    - `hs`: The {class}`.SpinSpace` on which the operator acts.
    """

    _identifier = 'J_-'

    def __init__(self, *, hs):
        super().__init__(hs=hs)

    def _adjoint(self):
        return Jplus(hs=self.space)

    def _pseudo_inverse(self):
        return PseudoInverse(self)


def _spin_quantum_number(ls, m, shift) -> sympy.Expr:
    """The quantum number $m$ for a label, an index, or a number `m`.

    See `Jpjmcoeff` for the arguments and exceptions.
    """
    assert isinstance(ls, SpinSpace)
    if isinstance(m, str):
        return ls.basis_labels.index(m) - ls.spin
    elif isinstance(m, SpinIndex):
        return m.expr
    elif isinstance(m, int) and shift:
        assert 0 <= m < ls.dimension
        return m - ls.spin
    try:
        quantum_number = sympify(m, strict=True)
    except SympifyError:
        quantum_number = None
    if not isinstance(quantum_number, sympy.Expr):
        raise TypeError("Invalid type for m: %s" % m.__class__.__name__)
    return quantum_number


def Jpjmcoeff(ls, m, shift=False) -> sympy.Expr:
    r"""Coefficient for the application of $\Op{J}_{+}$ ({class}`.Jplus`) to a
    basis state.

    Returns the prefactor in

    $$
    \Op{J}_{+} \ket{s, m} = \sqrt{s (s+1) - m (m+1)} \ket{s, m+1}
    $$

    where the spin quantum number $s$ is implied by the size of the Hilbert
    space `ls`: there are $2s+1$ eigenstates with $m = -s, -s+1, \dots, s$.

    Arguments:

    - `ls`: The {class}`.SpinSpace` in which the $\Op{J}_{+}$ operator acts.
    - `m`: If `str`, the label of the basis state of `ls` to which the operator
      is applied. If {class}`.SpinIndex`, the symbolic label of the basis
      state. If `int` together with `shift=True`, the zero-based index of the
      basis state. Otherwise, directly the quantum number $m$, as a number or a
      SymPy expression.
    - `shift`: If True, for an integer value of `m`, treat `m` as the
      zero-based index of the basis state (i.e., shift `m` down by $s$ to
      obtain the quantum number $m$).

    Raises:

    - {exc}`ValueError`: if `m` is a `str` that is not the label of any basis
      state of `ls`.
    - {exc}`TypeError`: if `m` cannot be interpreted as a label, an index, or a
      quantum number.
    """
    m = _spin_quantum_number(ls, m, shift)
    s = ls.spin
    return sqrt(s * (s + 1) - m * (m + 1))


def Jzjmcoeff(ls, m, shift=False) -> sympy.Expr:
    r"""Eigenvalue of the $\Op{J}_z$ ({class}`.Jz`) operator for a basis state.

    Returns the prefactor in

    $$
    \Op{J}_{z} \ket{s, m} = m \ket{s, m}
    $$

    See `Jpjmcoeff` for the arguments.
    """
    return _spin_quantum_number(ls, m, shift)


def Jmjmcoeff(ls, m, shift=False) -> sympy.Expr:
    r"""Coefficient for the application of $\Op{J}_{-}$ ({class}`.Jminus`) to a
    basis state.

    Returns the prefactor in

    $$
    \Op{J}_{-} \ket{s, m} = \sqrt{s (s+1) - m (m-1)} \ket{s, m-1}
    $$

    See `Jpjmcoeff` for the arguments.
    """
    m = _spin_quantum_number(ls, m, shift)
    s = ls.spin
    return sqrt(s * (s + 1) - m * (m - 1))
