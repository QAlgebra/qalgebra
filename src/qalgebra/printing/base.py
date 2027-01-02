"""Base class for printers."""

from numpy import complex128
from sympy.core.basic import Basic as SympyBasic
from sympy.printing.printer import Printer as SympyPrinter

from ..core.abstract_algebra import type_signature
from ..core.scalar_algebra import One, Scalar, ScalarValue, Zero
from ..utils.indices import StrLabel
from ._render_head_repr import render_head_repr
from .sympy import SympyStrPrinter

__all__ = []
__private__ = ['QalgebraBasePrinter']


class _CachedStr(str):
    """A string that the printer itself stored in the cache."""

    signature = None  # the `type_signature` of the printed expression


class QalgebraBasePrinter(SympyPrinter):
    """Base class for all QAlgebra expression printers.

    Arguments:

    - `cache`: A dict that maps expressions to strings, or None. It may be
      given during instantiation to use pre-defined strings for specific
      expressions. The cache will be updated as the printer is used.
    - `settings`: A dict of settings, or None

    Class attributes:

    - `sympy_printer_cls`: The class that will be instantiated to print SymPy
      expressions
    - `_default_settings`: Dictionary with the default value of all settings.
      Note that only settings for which there are defaults defined here (or in
      the `sympy_printer_cls`) are accepted when instantiating the printer.
    - `_allow_caching`: A flag that may be set to False to completely disable
      caching
    - `printmethod`: Name of a method that expressions may define to print
      themselves, or None

    Attributes:

    - `cache`: Dictionary where the result of any call to `doprint` is stored.
      When `doprint` is called for an expression that is already in `cache`,
      the result from the cache is returned. Numbers and other scalar values
      are stored with a key that includes their type, as they may be printed
      differently even if they are equal (e.g., `1` and {obj}`.One` in
      {func}`.srepr`). For any other expression, a result that was stored by a
      printer is used only if the numbers in the expression have the same types
      as in the expression that was printed.
    - `_sympy_printer`: The {class}`sympy.printing.printer.Printer` instance
      that will be used to print any SymPy expression
    - `_print_level`: The recursion depth of `doprint` (>= 1 inside any of the
      `_print*` methods)

    Raises:

    - {exc}`TypeError`: if any key in `settings` is not defined in the
      `_default_settings` of either the printer or the `sympy_printer_cls`
    """

    sympy_printer_cls = SympyStrPrinter

    _default_settings = {}
    # note that subclasses should always define their own _default_settings

    _allow_caching = True

    printmethod = None

    def __init__(self, cache=None, settings=None):
        # This would be more elegant if we declared this as **settings, but we
        # want to closely mirror the SymPy implementation. The frontend-facing
        # routines, e.g. init_printing or ascii do flatten out the settings
        self.cache = {}
        if cache is not None:
            self.cache = cache
        sympy_settings = {}
        qalgebra_settings = {}
        if settings is not None:
            for key in settings:
                key_ok = False
                if key in self.sympy_printer_cls._default_settings:
                    key_ok = True
                    sympy_settings[key] = settings[key]
                if key in self._default_settings:
                    key_ok = True
                    qalgebra_settings[key] = settings[key]
                if not key_ok:
                    raise TypeError(
                        "%s is not a valid setting for either %s or %s"
                        % (
                            key,
                            self.__class__.__name__,
                            self.sympy_printer_cls.__name__,
                        )
                    )
        self._sympy_printer = self.sympy_printer_cls(settings=sympy_settings)
        super().__init__(settings=qalgebra_settings)

    def _render_str(self, string):
        if isinstance(string, StrLabel):
            string = string._render(string.expr)
        return str(string)

    def emptyPrinter(self, expr):
        """Render expressions for which there is no other print method.

        This is the fallback for expressions that neither know how to print
        themselves, nor for which the printer has a suitable `_print*` method.
        """
        return render_head_repr(expr)

    @staticmethod
    def _isinstance(expr, classname):
        """Check whether `expr` is an instance of the class named `classname`.

        This is like the builtin {func}`isinstance`, but it takes the
        `classname` as a string, instead of the class directly. This is useful
        for when we don't want to import the class for which we want to check.
        Also, remember that printers choose the rendering method based on the
        class name, so this is ok.
        """
        for cls in type(expr).__mro__:
            if cls.__name__ == classname:
                return True
        return False

    def _cache_key(self, expr):
        """The key under which to store the result for `expr` in the cache."""
        if isinstance(expr, ScalarValue) or expr is One or expr is Zero:
            return (type(expr), type(expr.val), expr)
        elif isinstance(expr, Scalar._val_types):
            return (type(expr), expr)
        elif isinstance(expr, tuple):
            return (type(expr), *[self._cache_key(v) for v in expr])
        else:
            return expr

    def _get_from_cache(self, expr):
        """Get the result of `doprint` from the internal cache.

        Returns a tuple of a boolean (whether `expr` is in the cache) and the
        cached result (or None).
        """
        # The reason this method is separated out from `doprint` is that
        # printers that use indentation, e.g. IndentedSReprPrinter, need to
        # override how caching is handled, applying variable indentation even
        # for cached results
        try:
            # A cache given by the user has the expressions themselves as keys
            for key in (expr, self._cache_key(expr)):
                if key in self.cache:
                    res = self.cache[key]
                    if not isinstance(res, _CachedStr):
                        return True, res
                    if res.signature == type_signature(expr):
                        return True, str(res)
        except TypeError:
            # expr is unhashable
            pass
        return False, None

    def _write_to_cache(self, expr, res):
        """Store the result of `doprint` in the internal cache."""
        # Will be overwritten by printers that use indentation, see
        # _get_from_cache
        res = _CachedStr(res)
        res.signature = type_signature(expr)
        try:
            self.cache[self._cache_key(expr)] = res
        except TypeError:
            # expr is unhashable
            pass

    def _print_SCALAR_TYPES(self, expr, *args, **kwargs):
        """Render scalars."""
        adjoint = kwargs.get('adjoint', False)
        if adjoint:
            expr = expr.conjugate()
        if isinstance(expr, SympyBasic):
            self._sympy_printer._print_level = self._print_level + 1
            res = self._sympy_printer.doprint(expr)
        else:  # numeric type
            if isinstance(expr, complex128):
                # Conversion to `int` would ignore the imaginary part. An
                # integer in an array of complex numbers prints as an integer
                if expr.imag == 0 and expr.real.is_integer():
                    expr = expr.real
                else:
                    expr = complex(expr)
            try:
                if int(expr) == expr:
                    # In Python, objects that evaluate equal (e.g. 2.0 == 2)
                    # have the same hash. We want to normalize this, so that we
                    # get consistent results when printing with a cache
                    expr = int(expr)
            except TypeError:
                pass
            if adjoint:
                kwargs = {
                    key: val
                    for (key, val) in kwargs.items()
                    if key != 'adjoint'
                }
            res = self._print(expr, *args, **kwargs)
        return res

    def doprint(self, expr, *args, **kwargs):
        """Return the printer's representation for `expr` (as a string).

        The representation is obtained by the first applicable of the following
        methods:

        1. Take the result from the printer's `cache`.
        2. If `expr` is a SymPy object, delegate to the
           {meth}`~sympy.printing.printer.Printer.doprint` method of the SymPy
           printer in the `_sympy_printer` attribute.
        3. Let `expr` print itself, if it has the method named in
           `printmethod`.
        4. Take the best fitting `_print_*` method of the printer.
        5. As a fallback, delegate to `emptyPrinter`.

        Any extra `args` or `kwargs` are passed to the internal `_print`
        method, and disable caching.
        """
        allow_caching = self._allow_caching
        is_cached = False
        if len(args) > 0 or len(kwargs) > 0:
            # we don't want to cache "custom" rendering, such as the adjoint of
            # the actual expression (kwargs['adjoint'] is True). Otherwise, we
            # might return cached values for args/kwargs that are different
            # from those for which the expression was originally cached.
            allow_caching = False

        if allow_caching:
            is_cached, res = self._get_from_cache(expr)
        if not is_cached:
            if isinstance(expr, Scalar._val_types):
                res = self._print_SCALAR_TYPES(expr, *args, **kwargs)
            elif isinstance(expr, str):
                return self._render_str(expr)
            else:
                # the _print method, inherited from SympyPrinter implements the
                # internal dispatcher for (3-5)
                res = self._str(self._print(expr, *args, **kwargs))
            if allow_caching:
                self._write_to_cache(expr, res)
        return res
