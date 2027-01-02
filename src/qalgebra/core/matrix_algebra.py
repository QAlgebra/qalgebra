"""Matrices of expressions."""

import numpy as np
import sympy
from sympy import I, Symbol, sympify

from .abstract_algebra import Expression, substitute, type_signature
from .abstract_quantum_algebra import QuantumExpression
from .exceptions import NoConjugateMatrix, NonSquareMatrix
from .hilbert_space_algebra import ProductSpace, TrivialSpace
from .operator_algebra import adjoint
from .scalar_algebra import _check_divisor, is_scalar

__all__ = [
    'Matrix',
    'block_matrix',
    'diagm',
    'hstackm',
    'identity_matrix',
    'vstackm',
    'zerosm',
]

__private__ = []  # anything not in __all__ must be in __private__


class Matrix:
    """Matrix of expressions.

    Arguments:

    - `m`: The entries of the matrix, as a two-dimensional numpy array, a
      nested list, or another {class}`.Matrix`. One-dimensional data is
      converted to a matrix with a single column.

    Two matrices are equal if they have the same shape and equal elements. A
    matrix can also be compared with a two-dimensional numpy array or a nested
    list. It is never equal to a single element, such as a number or an
    operator.

    The `*` operator is the matrix product for two matrices. An operation of a
    matrix with a numpy array is elementwise, with broadcasting. It results in
    a {class}`.Matrix`, no matter on which side of the operator the array is.

    Raises:

    - {exc}`ValueError`: if `m` has more than two dimensions.

    Attributes:

    - `matrix`: The two-dimensional numpy array of the entries.
    """

    matrix = None
    _hash = None

    # For an array on the left, numpy must call the reflected methods of the
    # matrix (`__radd__`, ..., `__eq__`), instead of treating the matrix as a
    # scalar. The value must be larger than that of any numpy class.
    # Setting `__array_ufunc__ = None` would do the same, but would also make
    # functions such as `numpy.conjugate` fail for a matrix.
    __array_priority__ = 1000

    def __init__(self, m):
        if isinstance(m, np.ndarray):
            self.matrix = m
        elif isinstance(m, Matrix):
            self.matrix = np.array(m.matrix)
        else:
            self.matrix = np.array(m)
        if len(self.matrix.shape) < 2:
            self.matrix = self.matrix.reshape((self.matrix.shape[0], 1))
        if len(self.matrix.shape) > 2:
            raise ValueError("Must have a shape of length 2")

    @property
    def shape(self):
        """The shape of the matrix `(nrows, ncols)`."""
        return self.matrix.shape

    @property
    def block_structure(self):
        """The block-diagonal structure of a square matrix.

        This is a tuple of integers (the sizes of the blocks) that sum up to
        the full dimension.

        Raises:

        - {exc}`AttributeError`: if the matrix is not square.
        """
        n, m = self.shape
        if n != m:
            raise AttributeError(
                "block_structure only defined for square matrices"
            )
        for k in range(1, n):
            if (self.matrix[:k, k:] == 0).all() and (
                self.matrix[k:, :k] == 0
            ).all():
                return (k,) + self[k:, k:].block_structure
        return (n,)

    def _get_blocks(self, block_structure):
        """Split the matrix into a tuple of blocks.

        A square matrix is split into its diagonal blocks, and a matrix with a
        single column is split into consecutive groups of rows. The
        `block_structure` is a tuple of block sizes, as in
        {attr}`.Matrix.block_structure`.

        Raises:

        - {exc}`ValueError`: if `block_structure` does not sum up to the number
          of rows, if a square matrix is not block-diagonal with the given
          structure, or if the matrix has any other shape.
        """
        n, m = self.shape
        if not sum(block_structure) == n:
            raise ValueError()
        if n == m:
            if not len(block_structure):
                return ()
            j = block_structure[0]

            if (self.matrix[:j, j:] == 0).all() and (
                self.matrix[j:, :j] == 0
            ).all():
                return (self[:j, :j],) + self[j:, j:]._get_blocks(
                    block_structure[1:]
                )
            else:
                raise ValueError()
        elif m == 1:
            if not len(block_structure):
                return ()
            else:
                return (self[: block_structure[0], :],) + self[
                    block_structure[0] :, :
                ]._get_blocks(block_structure[1:])
        else:
            raise ValueError()

    @property
    def is_zero(self):
        """True if all elements of the matrix are zero."""
        for o in self.matrix.ravel():
            try:
                if not o.is_zero:
                    return False
            except AttributeError:
                if not o == 0:
                    return False
        return True

    @property
    def _type_signature(self):
        return (Matrix, type_signature(tuple(self.matrix.ravel())))

    def __hash__(self):
        if not self._hash:
            self._hash = hash(
                (tuple(self.matrix.ravel()), self.matrix.shape, Matrix)
            )
        return self._hash

    def __reduce__(self):
        # The stored hash is only valid in this process
        return Matrix, (self.matrix,)

    def __eq__(self, other):
        if isinstance(other, Matrix):
            other = other.matrix
        elif isinstance(other, list):
            other = np.array(other, dtype=object)
        if not isinstance(other, np.ndarray):
            # numpy would compare all elements with `other`
            return NotImplemented
        if other.shape != self.shape:
            # numpy would broadcast the elements, or raise an exception
            return False
        return bool(np.all(self.matrix == other))

    def __add__(self, other):
        if isinstance(other, Matrix):
            return Matrix(self.matrix + other.matrix)
        else:
            return Matrix(self.matrix + other)

    def __radd__(self, other):
        return Matrix(other + self.matrix)

    def __mul__(self, other):
        if isinstance(other, Matrix):
            return Matrix(self.matrix.dot(other.matrix))
        else:
            return Matrix(self.matrix * other)

    def __rmul__(self, other):
        return Matrix(other * self.matrix)

    def __sub__(self, other):
        return self + (-1) * other

    def __rsub__(self, other):
        return (-1) * self + other

    def __neg__(self):
        return (-1) * self

    def __truediv__(self, other):
        if is_scalar(other):
            _check_divisor(other)
            return self * (sympify(1) / other)
        raise NotImplementedError(
            "Can't divide matrix %s by %s" % (self, other)
        )

    def transpose(self):
        """Return the transpose matrix."""
        return Matrix(self.matrix.T)

    def conjugate(self):
        """Return the element-wise conjugate matrix.

        This is defined only if all the entries in the matrix have a defined
        conjugate (i.e., they have a `conjugate` method). This is *not* the
        case for a matrix of operators. In such a case, only an element-wise
        {func}`.adjoint` would be applicable, but this is mathematically
        different from a complex conjugate.

        Raises:

        - {exc}`.NoConjugateMatrix`: if any entries have no `conjugate` method.
        """
        try:
            return Matrix(np.conjugate(self.matrix))
        except (AttributeError, TypeError):
            raise NoConjugateMatrix(
                "Matrix %s contains entries that have no defined "
                "conjugate" % str(self)
            )

    @property
    def real(self):
        """Element-wise real part.

        Raises:

        - {exc}`.NoConjugateMatrix`: if entries have no `conjugate` method and
          no other way to determine the real part.

        A mathematically equivalent way to obtain a real matrix from a complex
        matrix `M` is

        ```python
        (M.conjugate() + M) / 2
        ```

        However, the result may not be identical to `M.real`, as the latter
        tries to convert elements of the matrix to real values directly, if
        possible, and only uses the conjugate as a fallback.
        """

        def re(val):
            if hasattr(val, 'real'):
                return val.real
            elif hasattr(val, 'as_real_imag'):
                return val.as_real_imag()[0]
            elif hasattr(val, 'conjugate'):
                return (val.conjugate() + val) / 2
            else:
                raise NoConjugateMatrix(
                    "Matrix entry %s contains has no defined "
                    "conjugate" % str(val)
                )

        # Note: Do NOT use self.matrix.real! This will give wrong results, as
        # numpy thinks of objects (Operators) as real, even if they have no
        # defined real part
        return self.element_wise(re)

    @property
    def imag(self):
        """Element-wise imaginary part.

        Raises:

        - {exc}`.NoConjugateMatrix`: if entries have no `conjugate` method and
          no other way to determine the imaginary part.

        A mathematically equivalent way to obtain the imaginary part of a
        complex matrix `M` is

        ```python
        (M - M.conjugate()) / (I * 2)
        ```

        with the same caveats as for {attr}`.Matrix.real`.
        """

        def im(val):
            if hasattr(val, 'imag'):
                return val.imag
            elif hasattr(val, 'as_real_imag'):
                return val.as_real_imag()[1]
            elif hasattr(val, 'conjugate'):
                return (val - val.conjugate()) / (2 * I)
            else:
                raise NoConjugateMatrix(
                    "Matrix entry %s contains has no defined "
                    "conjugate" % str(val)
                )

        # Note: Do NOT use self.matrix.real! This will give wrong results, as
        # numpy thinks of objects (Operators) as real, even if they have no
        # defined real part
        return self.element_wise(im)

    @property
    def T(self):
        """Alias for {meth}`.Matrix.transpose`."""
        return self.transpose()

    def adjoint(self):
        """Return the adjoint of the matrix.

        This is the transpose of the matrix, with the Hermitian adjoint of all
        elements.
        """
        return self.T.element_wise(adjoint)

    dag = adjoint
    """Alias for {meth}`.Matrix.adjoint`."""

    def trace(self):
        """Return the trace of the matrix, i.e., the sum of its diagonal
        elements.

        Raises:

        - {exc}`.NonSquareMatrix`: if the matrix is not square.
        """
        if self.shape[0] == self.shape[1]:
            return sum(self.matrix[k, k] for k in range(self.shape[0]))
        raise NonSquareMatrix(repr(self))

    @property
    def H(self):
        """Alias for {meth}`.Matrix.adjoint`."""
        return self.adjoint()

    def __getitem__(self, item_id):
        item = self.matrix.__getitem__(item_id)
        if isinstance(item, np.ndarray):
            return Matrix(item)
        return item

    def element_wise(self, func, *args, **kwargs):
        """Apply a function to each matrix element.

        Arguments:

        - `func`: A function to be applied to each element. It must take the
          element as its first argument.
        - `args`: Additional positional arguments to be passed to `func`.
        - `kwargs`: Additional keyword arguments to be passed to `func`.

        Returns a new {class}`.Matrix` of the same shape with the results of
        `func`.
        """
        s = self.shape
        emat = [func(o, *args, **kwargs) for o in self.matrix.ravel()]
        return Matrix(np.array(emat).reshape(s))

    def series_expand(self, param: Symbol, about, order: int):
        """Expand the matrix as a truncated power series in a scalar parameter.

        Every element of the matrix must have a `series_expand` method, see
        {meth}`.QuantumExpression.series_expand`.

        Arguments:

        - `param`: Expansion parameter.
        - `about`: Point about which to expand, as a scalar.
        - `order`: Maximum order of the expansion (non-negative).

        Returns a tuple of length `order + 1`, where the entries are the
        expansion coefficients, each of them a {class}`.Matrix`.
        """
        s = self.shape
        emats = zip(
            *[
                o.series_expand(param, about, order)
                for o in self.matrix.ravel()
            ]
        )
        return tuple((Matrix(np.array(em).reshape(s)) for em in emats))

    def expand(self):
        """Expand each matrix element distributively.

        Returns a new {class}`.Matrix` with the expanded elements.
        """
        return self.element_wise(
            lambda o: o.expand() if isinstance(o, QuantumExpression) else o
        )

    def substitute(self, var_map):
        """Perform a substitution in all elements of the matrix.

        This is equivalent to applying {func}`.substitute` element-wise.

        Arguments:

        - `var_map`: Dictionary with entries of the form `{expr:
          substitution}`. If the matrix itself is a key in `var_map`, the
          corresponding value is returned.

        Returns a new {class}`.Matrix` with the substitutions applied.
        """
        if self in var_map:
            return var_map[self]
        else:
            return self.element_wise(substitute, var_map=var_map)

    @property
    def free_symbols(self):
        """Set of free symbols, across all elements."""
        ret = set()
        for o in self.matrix.ravel():
            try:
                ret = ret | o.free_symbols
            except AttributeError:
                pass
        return ret

    @property
    def space(self):
        """Combined Hilbert space of all matrix elements.

        This is {obj}`.TrivialSpace` if none of the elements have an associated
        Hilbert space.
        """
        arg_spaces = [
            o.space for o in self.matrix.ravel() if hasattr(o, 'space')
        ]
        if len(arg_spaces) == 0:
            return TrivialSpace
        else:
            return ProductSpace.create(*arg_spaces)

    def simplify_scalar(self, func=sympy.simplify):
        """Simplify all scalar expressions appearing in the matrix.

        Returns a new {class}`.Matrix` in which `func` has been applied to all
        SymPy elements and to all scalar coefficients of quantum expressions.
        """

        def element_simplify(v):
            if isinstance(v, sympy.Basic):
                return func(v)
            elif isinstance(v, QuantumExpression):
                return v.simplify_scalar(func=func)
            else:
                return v

        return self.element_wise(element_simplify)

    def _repr_latex_(self):
        from qalgebra import latex

        return "$" + latex(self) + "$"


def hstackm(matrices):
    """Generalize {func}`numpy.hstack` to {class}`.Matrix` objects."""
    return Matrix(np.hstack(tuple(m.matrix for m in matrices)))


def vstackm(matrices):
    """Generalize {func}`numpy.vstack` to {class}`.Matrix` objects."""
    arr = np.vstack(tuple(m.matrix for m in matrices))
    #    print(tuple(m.matrix.dtype for m in matrices))
    #    print(arr.dtype)
    return Matrix(arr)


def diagm(v, k=0):
    """Generalize the diagonal matrix creation capabilities of
    {func}`numpy.diag` to {class}`.Matrix` objects.

    Arguments:

    - `v`: The sequence of elements on the diagonal.
    - `k`: The index of the diagonal, with 0 for the main diagonal, a positive
      integer for a diagonal above it, or a negative integer for a diagonal
      below it.
    """
    return Matrix(np.diag(v, k))


def block_matrix(A, B, C, D):
    r"""Generate the block matrix with the given quadrants.

    The result is the matrix

    $$
    \begin{pmatrix} A & B \\ C & D \end{pmatrix}
    $$

    Arguments:

    - `A`: {class}`.Matrix` of shape `(n, m)`.
    - `B`: {class}`.Matrix` of shape `(n, k)`.
    - `C`: {class}`.Matrix` of shape `(l, m)`.
    - `D`: {class}`.Matrix` of shape `(l, k)`.

    Returns the combined {class}`.Matrix` of shape `(n + l, m + k)`.
    """
    return vstackm((hstackm((A, B)), hstackm((C, D))))


def identity_matrix(N):
    """Generate the `N`-dimensional identity {class}`.Matrix`."""
    return diagm(np.ones(N, dtype=int))


def zerosm(shape, *args, **kwargs):
    """Generalize {func}`numpy.zeros` to {class}`.Matrix` objects."""
    return Matrix(np.zeros(shape, *args, **kwargs))
