"""Conversion of QAlgebra expressions to QuTiP objects."""

import re
from functools import reduce

from numpy import arange
from numpy import cos as np_cos
from numpy import diag as np_diag
from numpy import sin as np_sin
from scipy.linalg import pinv, svd
from scipy.sparse import csr_matrix
from sympy import symbols
from sympy.utilities.lambdify import lambdify

from ..core.abstract_algebra import Operation
from ..core.abstract_quantum_algebra import QuantumDerivative
from ..core.exceptions import AlgebraError
from ..core.hilbert_space_algebra import TrivialSpace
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
    OperatorTrace,
    PseudoInverse,
    ScalarTimesOperator,
    ZeroOperator,
)
from ..core.scalar_algebra import (
    Scalar,
    ScalarDerivative,
    ScalarIndexedSum,
    ScalarPlus,
    ScalarPower,
    ScalarTimes,
    ScalarValue,
    is_scalar,
)
from ..core.state_algebra import (
    BasisKet,
    Bra,
    BraKet,
    CoherentStateKet,
    KetBra,
    KetPlus,
    OperatorTimesKet,
    ScalarTimesKet,
    State,
    TensorKet,
    TrivialKet,
    ZeroKet,
)
from ..core.super_operator_algebra import (
    IdentitySuperOperator,
    ScalarTimesSuperOperator,
    SPost,
    SPre,
    SuperAdjoint,
    SuperOperator,
    SuperOperatorPlus,
    SuperOperatorTimes,
    SuperOperatorTimesOperator,
    ZeroSuperOperator,
)
from ..library.fock_operators import Create, Destroy, Displace, Phase, Squeeze
from ..library.spin_algebra import Jminus, Jplus, Jz

try:
    import qutip
except ImportError:
    # we want QAlgebra to be importable even if qutip is not installed. In this
    # case, an exception will occur when any of the qutip conversion routines
    # are called
    pass


DENSE_DIMENSION_LIMIT = 1000

__all__ = ['convert_to_qutip']


def convert_to_qutip(expr, full_space=None, mapping=None):
    """Convert a QAlgebra expression to a QuTiP object.

    Arguments:

    - `expr`: A QAlgebra expression
    - `full_space`: The {class}`.HilbertSpace` in which `expr` is defined. If
      not given, `expr.space` is used. The Hilbert space must have a
      well-defined basis.
    - `mapping`: A dictionary that maps any (sub-)expression to either a
      `qutip.Qobj` directly, or to a callable that will convert the expression
      into a `qutip.Qobj`. Useful for, e.g., supplying objects for symbols.
      A composite (sub-)expression must appear as a whole in `expr`, e.g.,
      `A + B` in `(A + B) * C`, but not in `A + B + C`.
      The `qutip.Qobj` must have one tensor factor for each local factor of the
      Hilbert space of the (sub-)expression. It is extended to `full_space`
      with an identity for each additional factor. An object that is only
      used as a term in a sum may also have all the tensor factors of
      `full_space` already.
      A {class}`.Scalar`, or a SymPy symbol in a scalar, is mapped to a number,
      or to a callable that returns a number.
      A symbolic derivative, such as an {class}`.OperatorDerivative`, can only
      be converted if the derivative or its adjoint is in the `mapping`. An
      object for the operand does not determine the derivative.

    Returns a `qutip.Qobj`.

    A {class}`.Scalar` is converted to its numerical value times the identity
    in `full_space`. Like for the {obj}`.IdentityOperator`, `full_space` must
    be given. A {class}`.BraKet`, including one in the coefficient of an
    operator, state, or superoperator, is evaluated as the inner product of the
    converted states, in the Hilbert space of these states.

    The rows and columns follow the order of the basis states in the Hilbert
    space. For a {class}`.SpinSpace` with spin $s$, this is the order from the
    lowest to the highest level: the diagonal of {class}`.Jz` runs from $-s$ to
    $+s$. Note that this is the reverse of the order in QuTiP's own functions
    for spin systems, such as `qutip.jmat` and `qutip.spin_state`.

    A state in a Hilbert space smaller than `full_space` is extended with an
    identity for each additional factor. The result is not a state, but the
    operator that maps any state of the additional factors to its tensor
    product with the given state. Accordingly, the {obj}`.TrivialKet` is
    converted to the identity in `full_space`. The {obj}`.ZeroKet` is converted
    to a state with only zeros in `full_space`. For both, `full_space` must be
    given.

    A {class}`.CoherentStateKet` is converted by applying the matrix of
    {class}`.Displace` in the truncated Hilbert space to the vacuum state. The
    result is normalized, but its coefficients differ from those of
    {meth}`.CoherentStateKet.to_fock_representation` if the dimension is too
    small for the amplitude. The same truncation applies to a {class}`.BraKet`
    of coherent states.

    Raises:

    - {exc}`ValueError`: if `expr` is not in `full_space`, if `expr` cannot be
      converted, e.g., because of a symbol or derivative that is not in
      `mapping`, or if an object from `mapping` has the wrong number of tensor
      factors
    - {exc}`TypeError`: if `expr` contains a scalar that is not numerical,
      e.g., because of a symbol that is not in `mapping`, or if the `mapping`
      for a scalar coefficient does not give a number
    - {exc}`.AlgebraError`: if `full_space` is the {obj}`.TrivialSpace`
    - {exc}`.InfiniteSumError`: if `expr` contains an indexed sum with
      infinitely many terms, or with too many terms to write out
    - {exc}`NotImplementedError`: if `expr` contains an
      {class}`.OperatorTrace`, or a {class}`.PseudoInverse` or
      {class}`.NullSpaceProjector` in a Hilbert space with a dimension larger
      than 1000
    """
    if full_space is None:
        full_space = expr.space
    # The zero state is in any Hilbert space
    ket = expr.ket if isinstance(expr, Bra) else expr
    if ket is not ZeroKet and not expr.space.is_tensor_factor_of(full_space):
        raise ValueError(
            "expr '%s' must be in full_space %s" % (expr, full_space)
        )
    if full_space == TrivialSpace:
        raise AlgebraError(
            "Cannot convert object in TrivialSpace to qutip. "
            "You may pass a non-trivial `full_space`"
        )
    if mapping is not None:
        if expr in mapping:
            ret = _get_mapped_object(expr, mapping)
            if isinstance(ret, qutip.Qobj) or not isinstance(expr, Scalar):
                return _extend_to_full_space(ret, expr.space, full_space)
            expr = ScalarValue.create(ret)
    if isinstance(expr, Scalar):
        return _convert_scalar(expr, mapping) * convert_to_qutip(
            IdentityOperator, full_space
        )
    elif isinstance(expr, QuantumDerivative):
        adjoint = _get_mapped_adjoint(expr, mapping)
        return convert_to_qutip(adjoint, full_space, mapping=mapping).dag()
    elif isinstance(expr, IndexedSum):
        # The product of an indexed sum of scalars with an operator or state
        # may be an indexed sum of operators or states
        explicit_sum = expr.doit(classes=[IndexedSum], recursive=False)
        return convert_to_qutip(explicit_sum, full_space, mapping=mapping)
    elif expr is IdentityOperator:
        local_spaces = full_space.local_factors
        if len(local_spaces) == 0:
            raise ValueError(
                "full_space %s does not have local factors" % full_space
            )
        else:
            return qutip.tensor(
                *[qutip.qeye(s.dimension) for s in local_spaces]
            )
    elif expr is ZeroOperator:
        return qutip.tensor(
            *[
                qutip.Qobj(csr_matrix((s.dimension, s.dimension)))
                for s in full_space.local_factors
            ]
        )
    elif isinstance(expr, LocalOperator):
        return _convert_local_operator_to_qutip(expr, full_space, mapping)
    elif isinstance(expr, Operator) and isinstance(expr, Operation):
        return _convert_operator_operation_to_qutip(expr, full_space, mapping)
    elif isinstance(expr, OperatorTrace):
        raise NotImplementedError('Cannot convert OperatorTrace to ' 'qutip')
        # actually, this is perfectly doable in principle, but requires a bit
        # of work
    elif isinstance(expr, State):
        return _convert_ket_to_qutip(expr, full_space, mapping)
    elif isinstance(expr, SuperOperator):
        return _convert_superoperator_to_qutip(expr, full_space, mapping)
    else:
        raise ValueError(
            "Cannot convert '%s' of type %s" % (str(expr), type(expr))
        )


def _convert_scalar(expr, mapping):
    """Evaluate a {class}`.Scalar` or scalar value to a complex number.

    Any {class}`.BraKet` is evaluated from the converted states.
    """
    if mapping and expr in mapping:
        expr = _get_mapped_number(expr, mapping)
    if isinstance(expr, ScalarPlus):
        return sum(_convert_scalar(o, mapping) for o in expr.operands)
    elif isinstance(expr, ScalarTimes):
        return reduce(
            lambda a, b: a * b,
            [_convert_scalar(o, mapping) for o in expr.operands],
        )
    elif isinstance(expr, ScalarPower):
        # Adding zero turns an imaginary part of -0.0 into 0.0, which matters
        # for the root of a negative number
        base = _convert_scalar(expr.base, mapping) + 0j
        return base ** _convert_scalar(expr.exp, mapping)
    elif isinstance(expr, ScalarIndexedSum):
        len(expr)  # side-effect: raise InfiniteSumError
        return sum((_convert_scalar(o, mapping) for o in expr.terms), 0j)
    elif isinstance(expr, BraKet):
        # The states have to be in their own space: extending them to a larger
        # space would multiply the result with the dimension of that space
        bra = _convert_tensor_factor(expr.bra, expr.space, mapping).full()
        ket = _convert_tensor_factor(expr.ket, expr.space, mapping).full()
        if bra.shape[0] != 1 or bra.shape[::-1] != ket.shape:
            raise ValueError(
                "Cannot evaluate '%s' from objects with shapes %s and %s"
                % (expr, bra.shape, ket.shape)
            )
        return complex((bra @ ket)[0, 0])
    elif isinstance(expr, ScalarDerivative):
        adjoint = _get_mapped_adjoint(expr, mapping)
        return complex(_convert_scalar(adjoint, mapping)).conjugate()
    elif isinstance(expr, Operation):
        raise ValueError(
            "Cannot convert '%s' of type %s" % (str(expr), type(expr))
        )
    value = expr
    if mapping and is_scalar(expr):
        value = ScalarValue.create(expr)
        value = value.substitute(
            {
                symbol: _get_mapped_number(symbol, mapping)
                for symbol in value.free_symbols
                if symbol in mapping
            }
        )
    try:
        return complex(value)
    except TypeError:
        raise TypeError("Scalar '%s' is not numerical" % expr)


def _get_mapped_object(expr, mapping):
    """The object for `expr` in the `mapping`.

    This is a `qutip.Qobj`, or, for a scalar, possibly a number. A callable is
    applied to `expr`.
    """
    obj = mapping[expr]
    if isinstance(obj, qutip.Qobj) or (is_scalar(expr) and is_scalar(obj)):
        return obj
    assert callable(obj)
    return obj(expr)


def _get_mapped_number(expr, mapping):
    """The number for a scalar or symbol `expr` in the `mapping`."""
    number = _get_mapped_object(expr, mapping)
    if not is_scalar(number) or isinstance(number, Operation):
        raise TypeError(
            "Scalar '%s' must be mapped to a number, not %s"
            % (expr, type(number))
        )
    return number


def _get_mapped_adjoint(derivative, mapping):
    """The adjoint of a `derivative` that is not in the `mapping` itself.

    The adjoint of a derivative is the derivative of the adjoint operand, not
    an {class}`.Adjoint`. Raises a {exc}`ValueError` if it is not in the
    `mapping` either.
    """
    adjoint = derivative.adjoint()
    if mapping and adjoint in mapping:
        return adjoint
    raise ValueError(
        "Cannot convert the derivative '%s' of type %s. You may pass a "
        "`mapping` that contains this derivative"
        % (derivative, type(derivative))
    )


def _contains_mapped_operation(expr, mapping):
    """Whether the `mapping` applies to `expr`, or to any of its operands.

    This is only for an {class}`.Operation`, which might not survive when
    `expr` is expanded. The operands are checked recursively.
    """
    if not mapping or not isinstance(expr, Operation):
        return False
    return expr in mapping or any(
        _contains_mapped_operation(operand, mapping)
        for operand in expr.operands
    )


def _count_tensor_factors(obj):
    """The number of tensor factors of a `qutip.Qobj`."""
    # The dimensions of a superoperator are nested one level deeper. For a
    # state, one of the two dimensions may be collapsed to [1].
    dims = obj.dims[0] if obj.issuper else obj.dims
    return max(len(d) for d in dims)


def _convert_tensor_factor(expr, full_space, mapping):
    """Convert a factor of a tensor product in `full_space` to QuTiP.

    Returns the converted `expr` in its own space. Raises a {exc}`ValueError`
    if the `mapping` gives an object with the wrong number of tensor factors,
    e.g., because it is already in the `full_space`. An object for a local
    space may have an internal tensor structure, if its size matches the
    dimension of the space.
    """
    obj = convert_to_qutip(expr, expr.space, mapping=mapping)
    if expr.space == full_space:
        return obj
    if _count_tensor_factors(obj) != len(expr.space):
        if len(expr.space) == 1 and max(obj.shape) == expr.space._dimension:
            return obj
        raise ValueError(
            "Cannot use object with dimensions %s for '%s' in a product: it "
            "must be in space %s" % (obj.dims, expr, expr.space)
        )
    return obj


def _extend_to_full_space(obj, space, full_space):
    """Extend a `qutip.Qobj` in `space` with identities to `full_space`.

    The local factors of `space` do not have to be adjacent in `full_space`. An
    `obj` that already has all the factors of `full_space` is returned
    unchanged.
    """
    if space == full_space:
        return obj
    own_spaces = space.local_factors
    all_spaces = full_space.local_factors
    n_factors = _count_tensor_factors(obj)
    if n_factors == len(all_spaces):
        return obj
    if n_factors != len(own_spaces):
        raise ValueError(
            "Cannot extend object with dimensions %s from space %s to "
            "full_space %s" % (obj.dims, space, full_space)
        )
    if obj.isbra:
        return _extend_to_full_space(obj.dag(), space, full_space).dag()
    other_spaces = tuple(s for s in all_spaces if s not in own_spaces)
    identities = [qutip.qeye(s.dimension) for s in other_spaces]
    # We append the identities, and then reorder
    order = [(own_spaces + other_spaces).index(s) for s in all_spaces]
    if obj.issuper:
        n = len(all_spaces)
        return qutip.super_tensor(
            obj, *[qutip.to_super(identity) for identity in identities]
        ).permute([order, [n + i for i in order]])
    if obj.isket:
        # QuTiP can only reorder square operators, so we extend |obj⟩⟨0|, and
        # then apply it to |0⟩
        zeros = [qutip.basis(d, 0) for d in obj.dims[0]]
        op = obj * qutip.tensor(*zeros).dag()
        factors = zeros + identities
        return _extend_to_full_space(op, space, full_space) * qutip.tensor(
            *[factors[i] for i in order]
        )
    return qutip.tensor(obj, *identities).permute(order)


def _convert_local_operator_to_qutip(expr, full_space, mapping):
    """Convert a {class}`.LocalOperator` instance to QuTiP."""
    n = full_space.dimension
    if full_space != expr.space:
        all_spaces = full_space.local_factors
        own_space_index = all_spaces.index(expr.space)
        return qutip.tensor(
            *(
                [qutip.qeye(s.dimension) for s in all_spaces[:own_space_index]]
                + [convert_to_qutip(expr, expr.space, mapping=mapping)]
                + [
                    qutip.qeye(s.dimension)
                    for s in all_spaces[own_space_index + 1 :]
                ]
            )
        )
    if isinstance(expr, Create):
        return qutip.create(n)
    elif isinstance(expr, Jz):
        # QuTiP orders the basis of a spin system from the highest to the
        # lowest level, whereas the basis of a SpinSpace is from the lowest to
        # the highest level. Reversing the order of both rows and columns
        # changes the sign of J_z, and exchanges J_+ and J_-.
        return -qutip.jmat((n - 1) / 2.0, "z")
    elif isinstance(expr, Jplus):
        return qutip.jmat((n - 1) / 2.0, "-")
    elif isinstance(expr, Jminus):
        return qutip.jmat((n - 1) / 2.0, "+")
    elif isinstance(expr, Destroy):
        return qutip.destroy(n)
    elif isinstance(expr, Phase):
        arg = _convert_scalar(expr.phase, mapping) * arange(n)
        d = np_cos(arg) + 1j * np_sin(arg)
        return qutip.Qobj(np_diag(d))
    elif isinstance(expr, Displace):
        return qutip.displace(n, _convert_scalar(expr.displacement, mapping))
    elif isinstance(expr, Squeeze):
        # QuTiP defines the squeezing factor with the opposite sign
        return qutip.squeeze(
            n, -_convert_scalar(expr.squeezing_factor, mapping)
        )
    elif isinstance(expr, LocalSigma):
        j = expr.j
        k = expr.k
        if isinstance(j, str):
            j = expr.space.basis_labels.index(j)
        if isinstance(k, str):
            k = expr.space.basis_labels.index(k)
        ket = qutip.basis(n, j)
        bra = qutip.basis(n, k).dag()
        return ket * bra
    else:
        raise ValueError(
            "Cannot convert '%s' of type %s" % (str(expr), type(expr))
        )


def _convert_operator_operation_to_qutip(expr, full_space, mapping):
    if isinstance(expr, OperatorPlus):
        return sum(
            (
                convert_to_qutip(op, full_space, mapping=mapping)
                for op in expr.operands
            ),
            0,
        )
    elif isinstance(expr, OperatorTimes):
        # if any factor acts non-locally, we need to expand distributively.
        # An indexed sum of multiples of the identity is not in any local space
        # either.
        if any(len(op.space) != 1 for op in expr.operands):
            if not _contains_mapped_operation(expr, mapping):
                se = expr.expand()
                if se != expr:
                    return convert_to_qutip(se, full_space, mapping=mapping)
            # a factor that cannot be split into local operators, such as a
            # symbol or a sum in the `mapping`
            factors = [
                convert_to_qutip(o, full_space, mapping=mapping)
                for o in expr.operands
            ]
            return reduce(lambda a, b: a * b, factors)
        all_spaces = full_space.local_factors
        by_space = []
        ck = 0
        for ls in all_spaces:
            # group factors by associated local space
            ls_ops = [
                _convert_tensor_factor(o, full_space, mapping)
                for o in expr.operands
                if o.space == ls
            ]
            if len(ls_ops):
                # compute factor associated with local space
                by_space.append(reduce(lambda a, b: a * b, ls_ops, 1))
                ck += len(ls_ops)
            else:
                # if trivial action, take identity matrix
                by_space.append(qutip.qeye(ls.dimension))
        assert ck == len(expr.operands)
        # combine local factors in tensor product
        return qutip.tensor(*by_space)
    elif isinstance(expr, Adjoint):
        return convert_to_qutip(
            expr.operand, full_space, mapping=mapping
        ).dag()
    elif isinstance(expr, ScalarTimesOperator):
        return _convert_scalar(expr.coeff, mapping) * convert_to_qutip(
            expr.term, full_space=full_space, mapping=mapping
        )
    elif isinstance(expr, KetBra):
        kq = convert_to_qutip(expr.ket, expr.space, mapping=mapping)
        bq = convert_to_qutip(expr.bra, expr.space, mapping=mapping)
        return _extend_to_full_space(kq * bq, expr.space, full_space)
    elif isinstance(expr, SuperOperatorTimesOperator):
        sop = convert_to_qutip(expr.sop, full_space, mapping=mapping)
        return sop(convert_to_qutip(expr.op, full_space, mapping=mapping))
    elif isinstance(expr, PseudoInverse):
        mo = convert_to_qutip(
            expr.operand, full_space=full_space, mapping=mapping
        )
        if full_space.dimension <= DENSE_DIMENSION_LIMIT:
            return qutip.Qobj(pinv(mo.full()), dims=mo.dims, isherm=mo.isherm)
        raise NotImplementedError(
            "Only implemented for smaller state " "spaces"
        )
    elif isinstance(expr, NullSpaceProjector):
        mo = convert_to_qutip(
            expr.operand, full_space=full_space, mapping=mapping
        )
        if full_space.dimension <= DENSE_DIMENSION_LIMIT:
            arr = mo.full()
            # compute Singular Value Decomposition
            U, s, Vh = svd(arr)
            tol = 1e-8 * s[0]
            zero_svs = s < tol
            Vhzero = Vh[zero_svs, :]
            PKarr = Vhzero.conjugate().transpose().dot(Vhzero)
            return qutip.Qobj(PKarr, dims=mo.dims, isherm=True)
        raise NotImplementedError(
            "Only implemented for smaller state " "spaces"
        )
    else:
        raise ValueError(
            "Cannot convert '%s' of type %s" % (str(expr), type(expr))
        )


def _convert_ket_to_qutip(expr, full_space, mapping):
    n = full_space.dimension
    if isinstance(expr, Bra):
        return convert_to_qutip(expr.ket, full_space, mapping=mapping).dag()
    if expr is ZeroKet:
        return qutip.zero_ket([s.dimension for s in full_space.local_factors])
    if expr is TrivialKet:
        # The tensor product of no states, extended to the `full_space`
        return convert_to_qutip(IdentityOperator, full_space)
    if full_space != expr.space and len(expr.space) == 1:
        all_spaces = full_space.local_factors
        own_space_index = all_spaces.index(expr.space)
        factors = (
            [qutip.qeye(s.dimension) for s in all_spaces[:own_space_index]]
            + [convert_to_qutip(expr, expr.space, mapping=mapping)]
            + [
                qutip.qeye(s.dimension)
                for s in all_spaces[own_space_index + 1 :]
            ]
        )
        return qutip.tensor(*factors)
    elif isinstance(expr, KetPlus):
        return sum(
            (
                convert_to_qutip(op, full_space, mapping=mapping)
                for op in expr.operands
            ),
            0,
        )
    elif isinstance(expr, TensorKet):
        if any(len(op.space) > 1 for op in expr.operands):
            if not _contains_mapped_operation(expr, mapping):
                se = expr.expand()
                if se != expr:
                    return convert_to_qutip(se, full_space, mapping=mapping)
            # a factor that cannot be split into local states, such as a symbol
            # or a sum in the `mapping`
            ket = qutip.tensor(
                *[
                    _convert_tensor_factor(o, full_space, mapping)
                    for o in expr.operands
                ]
            )
            spaces = [s for o in expr.operands for s in o.space.local_factors]
            order = [spaces.index(s) for s in expr.space.local_factors]
            return _extend_to_full_space(
                ket.permute(order), expr.space, full_space
            )
        factors = {
            o.space: _convert_tensor_factor(o, full_space, mapping)
            for o in expr.operands
        }
        return qutip.tensor(
            *[
                factors[s] if s in factors else qutip.qeye(s.dimension)
                for s in full_space.local_factors
            ]
        )
    elif isinstance(expr, ScalarTimesKet):
        return _convert_scalar(expr.coeff, mapping) * convert_to_qutip(
            expr.term, full_space, mapping=mapping
        )
    elif isinstance(expr, OperatorTimesKet):
        return convert_to_qutip(
            expr.operator, full_space, mapping=mapping
        ) * convert_to_qutip(expr.ket, full_space, mapping=mapping)
    elif isinstance(expr, BasisKet):
        return qutip.basis(expr.space.dimension, expr.index)
    elif isinstance(expr, CoherentStateKet):
        # The displacement operator applied to the vacuum, like the
        # conversion of `Displace`
        return qutip.coherent(
            n, _convert_scalar(expr.ampl, mapping), method='operator'
        )
    else:
        raise ValueError(
            "Cannot convert '%s' of type %s" % (str(expr), type(expr))
        )


def _convert_superoperator_to_qutip(expr, full_space, mapping):
    if expr is IdentitySuperOperator:
        return qutip.spre(
            qutip.tensor(
                *[qutip.qeye(s.dimension) for s in full_space.local_factors]
            )
        )
    elif expr is ZeroSuperOperator:
        return qutip.spre(
            convert_to_qutip(ZeroOperator, full_space, mapping=mapping)
        )
    if isinstance(expr, SuperOperatorPlus):
        return sum(
            (
                convert_to_qutip(op, full_space, mapping=mapping)
                for op in expr.operands
            ),
            0,
        )
    elif isinstance(expr, SuperOperatorTimes):
        ops_qutip = [
            convert_to_qutip(o, full_space, mapping=mapping)
            for o in expr.operands
        ]
        return reduce(lambda a, b: a * b, ops_qutip, 1)
    elif isinstance(expr, ScalarTimesSuperOperator):
        return _convert_scalar(expr.coeff, mapping) * convert_to_qutip(
            expr.term, full_space, mapping=mapping
        )
    elif isinstance(expr, SPre):
        return qutip.spre(
            convert_to_qutip(expr.operands[0], full_space, mapping)
        )
    elif isinstance(expr, SPost):
        return qutip.spost(
            convert_to_qutip(expr.operands[0], full_space, mapping)
        )
    elif isinstance(expr, SuperAdjoint):
        return convert_to_qutip(
            expr.operand, full_space, mapping=mapping
        ).dag()
    else:
        raise ValueError(
            "Cannot convert '%s' of type %s" % (str(expr), type(expr))
        )


def _time_dependent_to_qutip(
    op,
    full_space=None,
    time_symbol=symbols("t", real=True),
    convert_as='pyfunc',
):
    """Convert a possibly time-dependent operator for use in QuTiP.

    Returns the nested-list structure required by QuTiP if `op` depends on
    `time_symbol`, and a `qutip.Qobj` otherwise.
    """
    if full_space is None:
        full_space = op.space
    if time_symbol in op.free_symbols:
        op = op.expand()
        if isinstance(op, OperatorPlus):
            result = []
            for o in op.operands:
                if time_symbol not in o.free_symbols:
                    if len(result) == 0:
                        result.append(
                            convert_to_qutip(o, full_space=full_space)
                        )
                    else:
                        result[0] += convert_to_qutip(o, full_space=full_space)
            for o in op.operands:
                if time_symbol in o.free_symbols:
                    result.append(
                        _time_dependent_to_qutip(
                            o, full_space, time_symbol, convert_as
                        )
                    )
            return result
        elif isinstance(op, ScalarTimesOperator) and isinstance(
            op.coeff, ScalarValue
        ):
            if convert_as == 'pyfunc':
                func_no_args = lambdify(time_symbol, op.coeff.val)
                if {time_symbol} == op.coeff.free_symbols:

                    def func(t, args):
                        # args are ignored for increased efficiency, since we
                        # know there are no free symbols except t
                        return func_no_args(t)

                else:

                    def func(t, args):
                        return func_no_args(t).subs(args)

                coeff = func
            elif convert_as == 'str':
                # a bit of a hack to replace imaginary unit
                # TODO: we can probably use one of the sympy code generation
                # routines, or lambdify with 'numexpr' to implement this in a
                # more robust way
                coeff = re.sub("I", "(1.0j)", str(op.coeff.val))
            else:
                raise ValueError(
                    (
                        "Invalid value '%s' for `convert_as`, must "
                        "be one of 'str', 'pyfunc'"
                    )
                    % convert_as
                )
            return [convert_to_qutip(op.term, full_space), coeff]
        else:
            raise ValueError(
                "op cannot be expressed in qutip. It must have "
                "the structure op = sum_i f_i(t) * op_i"
            )
    else:
        return convert_to_qutip(op, full_space=full_space)
