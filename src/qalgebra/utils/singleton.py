"""Tools for declaring constant algebraic objects as singletons.

Constant algebraic objects are best implemented as singletons (i.e., they only
exist as a single object). This module provides the means to declare
singletons:

- The {class}`.Singleton` metaclass ensures that every class based on it
  produces the same object every time it is instantiated.
- The {func}`.singleton_object` class decorator converts a singleton class
  definition into the actual singleton object.

Singletons in QAlgebra should use both of these.
"""

from abc import ABCMeta

from .numeric import to_python_number

__all__ = ['singleton_object', 'Singleton', 'SingletonType']

__private__ = []


def singleton_object(cls):
    """Class decorator that replaces a class with the actual singleton object.

    The class definition must have a {class}`.Singleton` metaclass. The
    decorator ensures that the resulting object can still be "instantiated"
    (i.e., called), returning the same object. It also ensures that the object
    can be pickled, is hashable, and has the correct string representation (the
    name of the singleton).

    If the class defines a `_hash_val` class attribute, the hash of the
    singleton will be the hash of that value, and the singleton will compare
    equal to that value. Otherwise, the singleton will have a unique hash and
    compare equal only to itself.
    """
    assert isinstance(cls, Singleton), (
        cls.__name__ + " must use Singleton metaclass"
    )

    def self_instantiate(self):
        return self

    cls.__call__ = self_instantiate
    if hasattr(cls, '_hash_val'):
        cls.__hash__ = lambda self: hash(cls._hash_val)
        cls.__eq__ = lambda self, other: to_python_number(
            other == cls._hash_val
        )
    else:
        cls.__hash__ = lambda self: hash(cls)
        cls.__eq__ = lambda self, other: other is self
    cls.__repr__ = lambda self: cls.__name__
    cls.__reduce__ = lambda self: cls.__name__
    obj = cls()
    obj.__name__ = cls.__name__
    obj.__qualname__ = cls.__qualname__
    return obj


class Singleton(ABCMeta):
    """Metaclass for singletons.

    Any instantiation of a singleton class yields the exact same object, e.g.:

    ```python
    >>> class MyClass(metaclass=Singleton):
    ...     pass
    >>> a = MyClass()
    >>> b = MyClass()
    >>> a is b
    True

    ```

    You can check that an object is a singleton using {class}`.SingletonType`:

    ```python
    >>> isinstance(a, SingletonType)
    True

    ```
    """

    _instances = {}

    def __call__(cls, *args, **kwargs):
        if cls not in cls._instances:
            cls._instances[cls] = super().__call__(*args, **kwargs)
        return cls._instances[cls]

    @classmethod
    def __instancecheck__(mcs, instance):
        if instance.__class__ is mcs:
            return True
        else:
            return isinstance(instance.__class__, mcs)


class SingletonType(metaclass=Singleton):
    """A dummy type for checking whether an object is a singleton.

    ```python
    isinstance(obj, SingletonType)
    ```
    """
