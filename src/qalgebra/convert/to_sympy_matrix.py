"""Conversion of QAlgebra expressions to SymPy matrices.

For small Hilbert spaces, this facilitates some analytic treatments, such as
decomposition into a basis.
"""

import mpmath
import sympy
from sympy.physics.quantum import TensorProduct as tensor

from ..core.abstract_algebra import Operation
from ..core.indexed_operations import IndexedSum
from ..core.operator_algebra import (
    Adjoint,
    IdentityOperator,
    LocalOperator,
    LocalSigma,
    NullSpaceProjector,
    Operator,
    OperatorPlus,
    OperatorTimes,
    PseudoInverse,
    ScalarTimesOperator,
    ZeroOperator,
)
from ..core.scalar_algebra import Scalar
from ..library.fock_operators import Create, Destroy, Displace, Phase, Squeeze
from ..library.spin_algebra import (
    Jminus,
    Jmjmcoeff,
    Jpjmcoeff,
    Jplus,
    Jz,
    Jzjmcoeff,
)

__all__ = ['convert_to_sympy_matrix']
__private__ = ['SympyCreate', 'basis_state']


def basis_state(i, n):
    """Column vector for a basis state.

    Returns an `n` x 1 `sympy.Matrix` representing the `i`'th eigenstate of an
    `n`-dimensional Hilbert space (`i` >= 0).
    """
    v = sympy.zeros(n, 1)
    v[i] = 1
    return v


def SympyCreate(n):
    """Creation operator for a Hilbert space of dimension `n`.

    Returns an instance of `sympy.Matrix`.
    """
    a = sympy.zeros(n)
    for i in range(1, n):
        a += sympy.sqrt(i) * basis_state(i, n) * basis_state(i - 1, n).H
    return a


def _convert_scalar(expr):
    """Convert a {class}`.Scalar` or scalar value to a SymPy expression."""
    if isinstance(expr, Operation):
        # Writing out the indexed sums may leave a plain `ScalarValue`
        expr = expr.doit(classes=[IndexedSum])
    if isinstance(expr, Operation):
        raise ValueError(
            "Cannot convert scalar '%s' of type %s to SymPy, because it "
            "contains a state or a derivative" % (expr, type(expr))
        )
    return sympy.sympify(expr)


def _convert_explicit(expr, full_space):
    """Convert the explicit form of an unevaluated expression.

    Unlike for {func}`.convert_to_sympy_matrix`, the result is a matrix even if
    `expr` is the {obj}`.ZeroOperator`, so that it can be added to others.
    """
    if expr is ZeroOperator:
        return sympy.zeros(full_space.dimension)
    return convert_to_sympy_matrix(expr, full_space)


def _matrix_exp(matrix):
    """The exponential of a `sympy.Matrix`.

    This is an analytic calculation via the Jordan normal form, unless the
    entries of `matrix` are numbers that include a floating point number.
    """
    floats = matrix.atoms(sympy.Float)
    if not floats or not all(entry.is_number for entry in matrix):
        return matrix.exp()
    with mpmath.workprec(max(number._prec for number in floats)):
        result = mpmath.expm(sympy.lambdify((), matrix, 'mpmath')())
        return sympy.Matrix(
            matrix.rows,
            matrix.cols,
            [sympy.sympify(x) if x else sympy.S.Zero for x in result],
        )


def convert_to_sympy_matrix(expr, full_space=None):
    r"""Convert a QAlgebra expression to an explicit SymPy matrix.

    Returns an $n \times n$ instance of `sympy.Matrix`, where $n$ is the
    dimension of `full_space`. The entries of the matrix may contain symbols.
    As an exception, the {obj}`.ZeroOperator` is converted to the number 0.

    A {class}`.Scalar` is converted to its value times the identity in
    `full_space`. Like for the {obj}`.IdentityOperator`, this is a
    $1 \times 1$ matrix if `full_space` is not given. States cannot be
    converted. This includes any {class}`.BraKet`, on its own or in the
    coefficient of an operator.

    The rows and columns follow the order of the basis states in the Hilbert
    space. For a {class}`.SpinSpace` with spin $s$, this is the order from the
    lowest to the highest level: the diagonal of {class}`.Jz` runs from $-s$ to
    $+s$.

    The matrices of {class}`.Displace` and {class}`.Squeeze` are the matrix
    exponentials of their truncated generators. For a numerical amplitude that
    includes a floating point number, the entries are floating point numbers
    with the precision of the amplitude. For any other amplitude, e.g., an
    integer, a `sympy.Rational`, or a symbol, the entries are analytic
    expressions. Calculating these is only feasible for small Hilbert spaces:
    for {class}`.Displace` with an integer amplitude, it takes several seconds
    for dimension 5, and more than a minute for dimension 6.

    Arguments:

    - `expr`: A QAlgebra expression
    - `full_space`: The {class}`.HilbertSpace` in which `expr` is defined. If
      not given, `expr.space` is used. The Hilbert space must have a
      well-defined basis.

    Raises:

    - {exc}`.BasisNotSetError`: if `full_space` does not have a defined basis
    - {exc}`ValueError`: if `expr` is not in `full_space`, or if `expr` cannot
      be converted
    - {exc}`.InfiniteSumError`: if `expr` contains an indexed sum with
      infinitely many terms, or with too many terms to write out
    - {exc}`NotImplementedError`: if `expr` contains a {class}`.PseudoInverse`
      or {class}`.NullSpaceProjector`, or if SymPy cannot calculate the matrix
      exponential for {class}`.Displace` or {class}`.Squeeze`, e.g., for a
      symbolic amplitude in a Hilbert space with a large dimension
    """
    if full_space is None:
        full_space = expr.space
    if not expr.space.is_tensor_factor_of(full_space):
        raise ValueError("expr must be in full_space")
    if isinstance(expr, Scalar):
        return _convert_scalar(expr) * sympy.eye(full_space.dimension)
    elif isinstance(expr, IndexedSum):
        # The product of an indexed sum of scalars with an operator may be an
        # indexed sum of operators
        explicit_sum = expr.doit(classes=[IndexedSum], recursive=False)
        return _convert_explicit(explicit_sum, full_space)
    elif expr is IdentityOperator:
        return sympy.eye(full_space.dimension)
    elif expr is ZeroOperator:
        return 0
    elif isinstance(expr, LocalOperator):
        n = full_space.dimension
        if full_space != expr.space:
            all_spaces = full_space.local_factors
            own_space_index = all_spaces.index(expr.space)
            factors = [
                sympy.eye(s.dimension) for s in all_spaces[:own_space_index]
            ]
            factors.append(convert_to_sympy_matrix(expr, expr.space))
            factors.extend(
                [
                    sympy.eye(s.dimension)
                    for s in all_spaces[own_space_index + 1 :]
                ]
            )
            return tensor(*factors)
        if isinstance(expr, Create):
            return SympyCreate(n)
        elif isinstance(expr, Destroy):
            return SympyCreate(n).H
        elif isinstance(expr, Jz):
            result = sympy.zeros(n)
            for i in range(n):
                result[i, i] = Jzjmcoeff(expr.space, i, shift=True)
            return result
        elif isinstance(expr, Jplus):
            result = sympy.zeros(n)
            for i in range(n - 1):
                result[i + 1, i] = Jpjmcoeff(expr.space, i, shift=True)
            return result
        elif isinstance(expr, Jminus):
            result = sympy.zeros(n)
            for i in range(1, n):
                result[i - 1, i] = Jmjmcoeff(expr.space, i, shift=True)
            return result
        elif isinstance(expr, Phase):
            phi = _convert_scalar(expr.phase)
            result = sympy.zeros(n)
            for i in range(n):
                result[i, i] = sympy.exp(sympy.I * i * phi)
            return result
        elif isinstance(expr, Displace):
            alpha = _convert_scalar(expr.displacement)
            a = SympyCreate(n)
            return _matrix_exp(alpha * a - alpha.conjugate() * a.H)
        elif isinstance(expr, Squeeze):
            eta = _convert_scalar(expr.squeezing_factor)
            a = SympyCreate(n)
            return _matrix_exp(
                (eta / 2) * a**2 - (eta.conjugate() / 2) * (a.H) ** 2
            )
        elif isinstance(expr, LocalSigma):
            ket = basis_state(expr.index_j, n)
            bra = basis_state(expr.index_k, n).H
            return ket * bra
        else:
            raise ValueError(
                "Cannot convert '%s' of type %s" % (str(expr), type(expr))
            )
    elif isinstance(expr, Operator) and isinstance(expr, Operation):
        if isinstance(expr, OperatorPlus):
            s = convert_to_sympy_matrix(expr.operands[0], full_space)
            for op in expr.operands[1:]:
                s += convert_to_sympy_matrix(op, full_space)
            return s
        elif isinstance(expr, OperatorTimes):
            # if any factor acts non-locally, we need to expand distributively.
            # An indexed sum of multiples of the identity is not in any local
            # space either.
            if any(len(op.space) != 1 for op in expr.operands):
                se = expr.expand()
                if se != expr:
                    return _convert_explicit(se, full_space)
                # a factor that cannot be split into local operators, such as
                # an indexed sum
                result = sympy.eye(full_space.dimension)
                for op in expr.operands:
                    result *= convert_to_sympy_matrix(op, full_space)
                return result
            all_spaces = full_space.local_factors
            by_space = []
            ck = 0
            for ls in all_spaces:
                # group factors by associated local space
                ls_ops = [
                    convert_to_sympy_matrix(o, o.space)
                    for o in expr.operands
                    if o.space == ls
                ]
                if len(ls_ops):
                    # compute factor associated with local space
                    by_space.append(ls_ops[0])
                    for ls_op in ls_ops[1:]:
                        by_space[-1] *= ls_op
                    ck += len(ls_ops)
                else:
                    # if trivial action, take identity matrix
                    by_space.append(sympy.eye(ls.dimension))
            assert ck == len(expr.operands)
            # combine local factors in tensor product
            if len(by_space) == 1:
                return by_space[0]
            else:
                return tensor(*by_space)
        elif isinstance(expr, Adjoint):
            return convert_to_sympy_matrix(expr.operand, full_space).H
        elif isinstance(expr, PseudoInverse):
            raise NotImplementedError(
                'Cannot convert PseudoInverse to sympy matrix'
            )
        elif isinstance(expr, NullSpaceProjector):
            raise NotImplementedError(
                'Cannot convert NullSpaceProjector to sympy'
            )
        elif isinstance(expr, ScalarTimesOperator):
            return _convert_scalar(expr.coeff) * convert_to_sympy_matrix(
                expr.term, full_space
            )
        else:
            raise ValueError(
                "Cannot convert '%s' of type %s" % (str(expr), type(expr))
            )
    else:
        raise ValueError(
            "Cannot convert '%s' of type %s" % (str(expr), type(expr))
        )
