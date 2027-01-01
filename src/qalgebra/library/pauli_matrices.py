"""Constructors for Pauli-matrix operators on any two levels of a system."""

from sympy import I

from ..core.hilbert_space_algebra import LocalSpace
from ..core.operator_algebra import LocalProjector, LocalSigma

__all__ = ['PauliX', 'PauliY', 'PauliZ']


def _get_pauli_args(local_space, states):
    if isinstance(local_space, (str, int)):
        local_space = LocalSpace(local_space)
    if states is None:
        if local_space.has_basis:
            states = local_space.basis_labels[0:2]
        else:
            states = (0, 1)
    return local_space, states


def PauliX(local_space, states=None):
    r"""Pauli-type X-operator on an arbitrary two-level system.

    $$
    \hat{\sigma}_x = \begin{pmatrix}
        0 & 1 \\
        1 & 0
    \end{pmatrix}
    $$

    Arguments:

    - `local_space`: The associated {class}`.LocalSpace`. For a `str` or `int`,
      a {class}`.LocalSpace` with a matching label will be created.
    - `states`: A tuple with the labels (`int` or `str`) of the two basis
      states on which the operator acts. If None, the two lowest levels are
      used.

    Returns an {class}`.Operator`, as a linear combination of
    {class}`.LocalSigma` instances.
    """
    local_space, states = _get_pauli_args(local_space, states)
    g, e = states
    return LocalSigma.create(g, e, hs=local_space) + LocalSigma.create(
        e, g, hs=local_space
    )


def PauliY(local_space, states=None):
    r"""Pauli-type Y-operator on an arbitrary two-level system.

    $$
    \hat{\sigma}_y = \begin{pmatrix}
        0 & -i \\
        i & 0
    \end{pmatrix}
    $$

    See {func}`.PauliX` for the arguments.
    """
    local_space, states = _get_pauli_args(local_space, states)
    g, e = states
    return I * (
        -LocalSigma.create(g, e, hs=local_space)
        + LocalSigma.create(e, g, hs=local_space)
    )


def PauliZ(local_space, states=None):
    r"""Pauli-type Z-operator on an arbitrary two-level system.

    $$
    \hat{\sigma}_z = \begin{pmatrix}
        1 & 0 \\
        0 & -1
    \end{pmatrix}
    $$

    See {func}`.PauliX` for the arguments.
    """
    local_space, states = _get_pauli_args(local_space, states)
    g, e = states
    return LocalProjector(g, hs=local_space) - LocalProjector(
        e, hs=local_space
    )
