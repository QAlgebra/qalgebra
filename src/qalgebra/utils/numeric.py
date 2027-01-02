"""Tools for working with different types of numbers."""

import sympy
from numpy import bool_, complex128, float64, int64

__all__ = []

__private__ = ["to_python_number", "to_python_int"]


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


def to_python_int(val):
    """Convert a number with an integer value to the equal Python `int`.

    This includes floating point numbers with an integer value, such as `3.0`,
    and the numbers of numpy and SymPy. Any other object is returned unchanged.
    """
    val = to_python_number(val)
    try:
        int_val = int(val)
    except (TypeError, ValueError, OverflowError):
        return val
    if isinstance(val, sympy.Float):
        # Unlike other types of numbers, a SymPy float is not equal to the
        # corresponding integer
        return int_val if val % 1 == 0 else val
    return int_val if val == int_val else val
