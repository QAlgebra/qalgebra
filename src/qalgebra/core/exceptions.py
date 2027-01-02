"""Exceptions and Errors raised by QAlgebra."""

__all__ = [
    'AlgebraException',
    'AlgebraError',
    'InfiniteSumError',
    'IndexValueError',
    'CannotSimplify',
    'BasisNotSetError',
    'UnequalSpaces',
    'OverlappingSpaces',
    'SpaceTooLargeError',
    'CannotSymbolicallyDiagonalize',
    'NonSquareMatrix',
    'NoConjugateMatrix',
]


class AlgebraException(Exception):
    """Base class for all algebraic exceptions.

    These are used only for internal signaling, and should never be raised to a
    user.
    """


class AlgebraError(ValueError):
    """Base class for all algebraic errors."""


class InfiniteSumError(AlgebraError):
    """Raised when expanding a sum with infinitely many (or too many) terms."""


class IndexValueError(AlgebraError):
    """Raised when the value of an index contradicts its assumptions.

    For example, {class}`.IndexOverList` raises this exception for an index
    that is declared as an integer, if one of the values is 1/2.
    """


class CannotSimplify(AlgebraException):
    """Raised when a rule cannot further simplify an expression."""


class BasisNotSetError(AlgebraError):
    """Raised if the basis or dimension of a Hilbert space is unavailable."""


class UnequalSpaces(AlgebraError):
    """Raised when objects fail to be in the same Hilbert space.

    This happens, for example, when trying to add two states from different
    Hilbert spaces.
    """


class OverlappingSpaces(AlgebraError):
    """Raised when objects fail to be in separate Hilbert spaces.

    This happens, for example, when trying to form the tensor product of two
    states from the same Hilbert space.
    """


class SpaceTooLargeError(AlgebraError):
    """Raised when an operator acts outside the Hilbert space of a state.

    Specifically, the Hilbert space of an operator that is applied to a state
    must be a tensor factor of (or equal to) the Hilbert space of the state.
    """


class CannotSymbolicallyDiagonalize(AlgebraException):
    """Raised when a matrix cannot be diagonalized analytically.

    Signals that a fallback to numerical diagonalization is required.
    """


class NonSquareMatrix(AlgebraError):
    """Raised when a {class}`.Matrix` fails to be square."""


class NoConjugateMatrix(AlgebraError):
    """Raised when entries of a {class}`.Matrix` have no defined conjugate."""
