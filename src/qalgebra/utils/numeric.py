"""Tools for working with different types of numbers."""

from numpy import bool_, complex128, float64, int64

__all__ = []

__private__ = ["to_python_number"]


def to_python_number(val):
    """Convert a numpy number or boolean to the equal Python object.

    The numbers of numpy differ from Python numbers in some operations: for
    example, the root of a negative float is not a number, a large integer
    overflows, and the conversion of a complex number to a float ignores the
    imaginary part.

    This applies to the types `int64`, `float64`, `complex128`, and `bool`. Any
    other object is returned unchanged.
    """
    if isinstance(val, (int64, float64, complex128, bool_)):
        return val.item()
    return val
