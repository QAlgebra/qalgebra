"""Class decorator for adding properties for arguments."""

from functools import partial

__all__ = []
__private__ = ['properties_for_args']


def properties_for_args(cls, arg_names='_arg_names'):
    """Add a property to `cls` for every name in a class attribute.

    The `arg_names` argument is the name of the class attribute that contains
    the list of property names.

    It is assumed that for every name `<arg_name>` in that list, there is an
    instance attribute `self._<arg_name>`, which is returned by the property.
    The decorator also adds a class attribute `_has_properties_for_args` that
    may be used to ensure that a class is decorated.
    """
    from qalgebra.core.scalar_algebra import Scalar

    scalar_args = False
    if hasattr(cls, '_scalar_args'):
        scalar_args = cls._scalar_args
    for arg_name in getattr(cls, arg_names):

        def get_arg(self, name):
            val = getattr(self, "_%s" % name)
            if scalar_args:
                assert isinstance(val, Scalar)
            return val

        prop = property(partial(get_arg, name=arg_name))
        doc = "The `%s` argument" % arg_name
        if scalar_args:
            doc += ", as a {class}`.Scalar` instance."
        else:
            doc += "."
        prop.__doc__ = doc
        setattr(cls, arg_name, prop)
    cls._has_properties_for_args = True
    return cls
