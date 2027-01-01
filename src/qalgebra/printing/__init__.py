"""Printing system for QAlgebra expressions and related objects."""

import configparser
import importlib
import logging
import sys
from collections import defaultdict
from contextlib import contextmanager
from functools import partial

from sympy.core._print_helpers import Printable as SympyPrintable
from sympy.interactive.printing import init_printing as sympy_init_printing
from sympy.printing.printer import Printer as SympyPrinter

from .asciiprinter import QalgebraAsciiPrinter
from .base import QalgebraBasePrinter
from .dot import dotprint
from .latexprinter import QalgebraLatexPrinter
from .sreprprinter import IndentedSReprPrinter, QalgebraSReprPrinter
from .treeprinting import print_tree, tree
from .unicodeprinter import QalgebraUnicodePrinter

__all__ = [
    'init_printing',
    'configure_printing',
    'ascii',
    'unicode',
    'latex',
    'tex',
    'srepr',
    'dotprint',
    'tree',
    'print_tree',
]

__private__ = []


_MISSING = object()  # marks an attribute that was not set


def _freeze_attr(freeze, obj, attr):
    """Record the current value of an attribute of `obj` in `freeze`.

    The `freeze` is a defaultdict of dicts, or None to record nothing. Only
    the first value is recorded for any attribute. This must be called before
    each change that {func}`.configure_printing` has to undo.
    """
    if freeze is not None:
        freeze[obj].setdefault(attr, vars(obj).get(attr, _MISSING))


def _restore_attrs(freeze):
    """Undo all changes to the attributes recorded by `_freeze_attr`."""
    for obj, attr_map in freeze.items():
        for attr, val in attr_map.items():
            if val is not _MISSING:
                setattr(obj, attr, val)
            elif attr in vars(obj):
                delattr(obj, attr)


def _freeze_ipython_formatters(freeze):
    """Record the display formatters that SymPy changes in IPython.

    Like `_freeze_attr`, this must be called before SymPy's `init_printing`.
    Without a running IPython shell, it only records the attributes of SymPy's
    base class for printable objects.
    """
    if freeze is None:
        return
    for attr in ['_repr_latex_', '_repr_png_', '_repr_svg_']:
        _freeze_attr(freeze, SympyPrintable, attr)
    ipython = sys.modules.get('IPython')
    shell = None if ipython is None else ipython.get_ipython()
    if shell is not None:
        for formatter in shell.display_formatter.formatters.values():
            # SymPy modifies the dict in place, so the frozen dict must be
            # replaced. Traits are not in the `vars` used by `_freeze_attr`.
            type_printers = formatter.type_printers
            freeze[formatter].setdefault('type_printers', type_printers)
            formatter.type_printers = type_printers.copy()


def _printer_cls(label, class_address, require_base=QalgebraBasePrinter):
    module_name, class_name = class_address.rsplit(".", 1)
    try:
        mod = importlib.import_module(module_name)
        cls = getattr(mod, class_name)
    except (ImportError, AttributeError):
        raise ValueError("%s '%s' does not exist" % (label, class_address))
    try:
        if require_base is not None:
            if not issubclass(cls, require_base):
                raise ValueError(
                    "%s '%s' must be a subclass of %s"
                    % (label, class_address, require_base.__name__)
                )
    except TypeError:
        raise ValueError("%s '%s' must be a class" % (label, class_address))
    else:
        return cls


def init_printing(*, reset=False, init_sympy=True, **kwargs):
    """Initialize the printing system.

    This determines the behavior of the {func}`.ascii`, {func}`.unicode`, and
    {func}`.latex` functions, as well as the `__str__` and `__repr__` of any
    {class}`.Expression`.

    The routine may be called in one of two forms. First,

    ```text
    init_printing(
        str_format=<str_fmt>, repr_format=<repr_fmt>,
        caching=<use_caching>, **settings)
    ```

    provides a simplified, "manual" setup with the parameters below. Second,

    ```text
    init_printing(inifile=<path_to_file>)
    ```

    allows for more detailed settings through a config file, see the
    {ref}`notes on using an INI file <ini_file_printing>`. The `inifile`
    argument cannot be combined with `str_format`, `repr_format`, `caching`, or
    any `settings`.

    Arguments:

    - `reset`: If True, discard the settings from any earlier call
    - `init_sympy`: Whether to also call SymPy's
      {func}`~sympy.interactive.printing.init_printing` routine
    - `str_format`: Format for the `__str__` representation of an
      {class}`.Expression`. One of `'ascii'`, `'unicode'`, `'latex'`,
      `'srepr'`, `'indsrepr'` ("indented {func}`.srepr`"), or `'tree'`. The
      string representation will be affected by the settings for the
      corresponding print routine, e.g., {func}`.unicode` for
      `str_format='unicode'`.
    - `repr_format`: Like `str_format`, but for `__repr__`. This is what gets
      displayed in an interactive (I)Python session.
    - `caching`: By default, the printing functions ({func}`.ascii`,
      {func}`.unicode`, {func}`.latex`) cache their result for any expression
      and sub-expression. This is both for efficiency and to give the ability
      to supply custom strings for sub-expressions by passing a `cache`
      parameter to the printing functions. Initializing the printing system
      with `caching=False` disables this possibility.
    - `settings`: Any setting understood by any of the printing routines
    - `inifile`: Path of an INI file with the settings

    If `str_format` or `repr_format` are not given, they will be set to
    `'unicode'` if the current terminal is known to support UTF-8 (according to
    `sys.stdout.encoding`), and `'ascii'` otherwise.

    Generally, {func}`.init_printing` should be called only once at the
    beginning of a script or notebook. If it is called multiple times, any
    settings accumulate. To avoid this and to reset the printing system to the
    defaults, you may pass `reset=True`. In a Jupyter notebook, expressions are
    rendered graphically via LaTeX, using the settings as they affect the
    {func}`.latex` printer.

    Use {func}`.configure_printing` to temporarily change the printing system
    from what was configured in {func}`.init_printing`.
    """
    # The keyword argument `_freeze` (internal use in `configure_printing`
    # only) is a dict that receives the original value of every attribute that
    # is changed here, see `_freeze_attr`. It is filled in place, so that the
    # changes can be undone even if there is an exception.
    logger = logging.getLogger(__name__)
    _freeze = kwargs.pop('_freeze', None)
    _freeze_attr(_freeze, SympyPrinter, '_global_settings')
    # The settings are modified in place, so the frozen dict must be replaced
    SympyPrinter._global_settings = (
        {} if reset else SympyPrinter._global_settings.copy()
    )
    if init_sympy:
        _freeze_attr(_freeze, sys, 'displayhook')
        _freeze_ipython_formatters(_freeze)
        if kwargs.get('repr_format', '') == 'unicode':
            sympy_init_printing(use_unicode=True)
        elif kwargs.get('repr_format', '') == 'ascii':
            sympy_init_printing(use_unicode=False)
        else:
            sympy_init_printing()  # let sympy decide by itself
    if 'inifile' in kwargs:
        if len(kwargs) != 1:
            raise TypeError(
                "The `inifile` argument cannot be combined with any "
                "other keyword arguments"
            )
        logger.debug(
            "Initializating printing from INI file %s", kwargs['inifile']
        )
        _init_printing_from_file(kwargs['inifile'], _freeze=_freeze)
    else:
        logger.debug(
            "Initializating printing with direct settings: %s", repr(kwargs)
        )
        _init_printing(_freeze=_freeze, **kwargs)


def _init_printing(
    str_format=None,
    repr_format=None,
    caching=True,
    ascii_printer='qalgebra.printing.asciiprinter.QalgebraAsciiPrinter',
    ascii_sympy_printer='qalgebra.printing.sympy.SympyStrPrinter',
    ascii_settings=None,
    unicode_printer='qalgebra.printing.unicodeprinter.QalgebraUnicodePrinter',
    unicode_sympy_printer='qalgebra.printing.sympy.SympyUnicodePrinter',
    unicode_settings=None,
    latex_printer='qalgebra.printing.latexprinter.QalgebraLatexPrinter',
    latex_sympy_printer='qalgebra.printing.sympy.SympyLatexPrinter',
    latex_settings=None,
    _freeze=None,
    **settings,
):
    # Note: the *_printer args are undocumented, it's preferable to use them
    # through an INI file only
    logger = logging.getLogger(__name__)
    # Putting the settings in the _global_settings dict for SympyPrinter makes
    # sure that any setting that is acceptable to any Printer that is newly
    # instantiated is used automatically. Settings in _global_settings that are
    # not in the _default_settings of a Printer will be silently ignored.
    SympyPrinter.set_global_settings(**settings)
    # Note that this is the *only* mechanism by which we handle the settings;
    # no settings are passed to any specific Printer below -- Printer-specific
    # settings are possible only when using an INI file.

    _freeze_attr(_freeze, QalgebraBasePrinter, '_allow_caching')
    QalgebraBasePrinter._allow_caching = caching

    print_map = {
        # print fct     printer cls     sympy printer class           settings
        'ascii': (ascii_printer, ascii_sympy_printer, ascii_settings),
        'unicode': (unicode_printer, unicode_sympy_printer, unicode_settings),
        'latex': (latex_printer, latex_sympy_printer, latex_settings),
    }

    for name in print_map.keys():

        print_func = _PRINT_FUNC[name]
        qalgebra_printer_address, sympy_printer_address, settings = print_map[
            name
        ]
        if settings is None:
            settings = {}

        _freeze_attr(_freeze, print_func, '_printer_cls')
        _freeze_attr(_freeze, print_func, 'printer')
        print_func._printer_cls = _printer_cls(
            name + '_printer', qalgebra_printer_address
        )
        _freeze_attr(_freeze, print_func._printer_cls, 'sympy_printer_cls')
        print_func._printer_cls.sympy_printer_cls = _printer_cls(
            name + '_sympy_printer',
            sympy_printer_address,
            require_base=SympyPrinter,
        )
        # instantiation of sympy_printer happens in init-routine (which is why
        # the sympy_printer_cls must be set first!)
        print_func.printer = print_func._printer_cls(settings=settings)

    # set up the __str__ and __repr__ printers
    try:
        has_unicode = "UTF-8" in sys.stdout.encoding.upper()
    except (AttributeError, TypeError):
        has_unicode = False
    logger.debug("Terminal supports unicode: %s (autodetect)", has_unicode)
    if repr_format == 'unicode':
        has_unicode = True
    _PRINT_FUNC['tree'] = partial(tree, unicode=has_unicode)
    if str_format is None:
        str_format = 'unicode' if has_unicode else 'ascii'
        logger.debug("Setting __str__ format to %s", str_format)
    try:
        str_func = _PRINT_FUNC[str_format]
    except KeyError:
        raise ValueError(
            "str_format must be one of %s" % ", ".join(_PRINT_FUNC.keys())
        )
    if repr_format is None:
        repr_format = 'unicode' if has_unicode else 'ascii'
        logger.debug("Setting __repr__ format to %s" % repr_format)
    try:
        repr_func = _PRINT_FUNC[repr_format]
    except KeyError:
        raise ValueError(
            "repr_format must be one of %s" % ", ".join(_PRINT_FUNC.keys())
        )
    from qalgebra.core.abstract_algebra import Expression

    _freeze_attr(_freeze, Expression, '__str__')
    _freeze_attr(_freeze, Expression, '__repr__')
    _freeze_attr(_freeze, Expression, '_repr_latex_')
    Expression.__str__ = lambda self: str_func(self)
    Expression.__repr__ = lambda self: repr_func(self)
    Expression._repr_latex_ = lambda self: "$" + latex(self) + "$"


def _init_printing_from_file(inifile, _freeze=None):
    config = configparser.ConfigParser(interpolation=None)
    config.BOOLEAN_STATES = {
        'true': True,
        'True': True,
        'false': False,
        'False': False,
    }
    config.read(inifile)
    kwargs = defaultdict(dict)
    for section in config.sections():
        if section == 'DEFAULT':
            continue
        allowed_sections = ['global', 'ascii', 'unicode', 'latex']
        if section not in allowed_sections:
            raise ValueError(
                "Invalid section %s in %s. Allowed sections are %s"
                % (section, inifile, ", ".join(allowed_sections))
            )
        for key, val in config[section].items():
            if val in config.BOOLEAN_STATES:
                val = config.BOOLEAN_STATES[val]
            if section == 'global':
                kwargs[key] = val
            else:
                if key == 'printer':
                    kwargs["%s_printer" % section] = val
                elif key == 'sympy_printer':
                    kwargs["%s_sympy_printer" % section] = val
                else:
                    kwargs["%s_settings" % section][key] = val
    _init_printing(_freeze=_freeze, **dict(kwargs))


@contextmanager
def configure_printing(**kwargs):
    """Context manager for temporarily changing the printing system.

    This takes the same parameters as {func}`.init_printing`. For example:

    ```python
    >>> A = OperatorSymbol('A', hs=1); B = OperatorSymbol('B', hs=1)
    >>> with configure_printing(show_hs_label=False):
    ...     print(ascii(A + B))
    A + B
    >>> print(ascii(A + B))
    A^(1) + B^(1)

    ```
    """
    freeze = defaultdict(dict)
    try:
        init_printing(_freeze=freeze, **kwargs)
        yield
    finally:
        _restore_attrs(freeze)


def ascii(expr, *, cache=None, **settings):
    """Return an ASCII representation of the given object or expression.

    Arguments:

    - `expr`: Expression to print
    - `cache`: Dictionary to use for caching, or None. It maps expressions to
      strings.
    - `show_hs_label`: Whether to show a label for the Hilbert space of `expr`.
      By default (`show_hs_label=True`), the label is shown as a superscript.
      It can be shown as a subscript with `show_hs_label='subscript'` or
      suppressed entirely (`show_hs_label=False`).
    - `sig_as_ketbra`: Whether to render instances of {class}`.LocalSigma` as a
      ket-bra (default), or as an operator symbol

    Examples:

    ```python
    >>> A = OperatorSymbol('A', hs=1); B = OperatorSymbol('B', hs=1)
    >>> ascii(A + B)
    'A^(1) + B^(1)'
    >>> ascii(A + B, cache={A: 'A', B: 'B'})
    'A + B'
    >>> ascii(A + B, show_hs_label='subscript')
    'A_(1) + B_(1)'
    >>> ascii(A + B, show_hs_label=False)
    'A + B'
    >>> ascii(LocalSigma(0, 1, hs=1))
    '|0><1|^(1)'
    >>> ascii(LocalSigma(0, 1, hs=1), sig_as_ketbra=False)
    'sigma_0,1^(1)'

    ```

    Note that the accepted parameters and their default values may be changed
    through {func}`.init_printing` or {func}`.configure_printing`.
    """
    try:
        if cache is None and len(settings) == 0:
            return ascii.printer.doprint(expr)
        else:
            printer = ascii._printer_cls(cache, settings)
            return printer.doprint(expr)
    except AttributeError:
        # init_printing was not called. Setting up defaults
        ascii._printer_cls = QalgebraAsciiPrinter
        ascii.printer = ascii._printer_cls()
        return ascii(expr, cache=cache, **settings)


def unicode(expr, *, cache=None, **settings):
    """Return a unicode representation of the given object or expression.

    Arguments:

    - `expr`: Expression to print
    - `cache`: Dictionary to use for caching, or None. It maps expressions to
      strings.
    - `show_hs_label`: Whether to show a label for the Hilbert space of `expr`.
      By default (`show_hs_label=True`), the label is shown as a superscript.
      It can be shown as a subscript with `show_hs_label='subscript'` or
      suppressed entirely (`show_hs_label=False`).
    - `sig_as_ketbra`: Whether to render instances of {class}`.LocalSigma` as a
      ket-bra (default), or as an operator symbol
    - `unicode_sub_super`: Whether to try to use unicode symbols for subscripts
      or superscripts if possible
    - `unicode_op_hats`: Whether to draw unicode hats on single-letter operator
      symbols

    Examples:

    ```python
    >>> A = OperatorSymbol('A', hs=1); B = OperatorSymbol('B', hs=1)
    >>> unicode(A + B)
    'Â⁽¹⁾ + B̂⁽¹⁾'
    >>> unicode(A + B, cache={A: 'A', B: 'B'})
    'A + B'
    >>> unicode(A + B, show_hs_label='subscript')
    'Â₍₁₎ + B̂₍₁₎'
    >>> unicode(A + B, show_hs_label=False)
    'Â + B̂'
    >>> unicode(LocalSigma(0, 1, hs=1))
    '|0⟩⟨1|⁽¹⁾'
    >>> unicode(LocalSigma(0, 1, hs=1), sig_as_ketbra=False)
    'σ̂_0,1^(1)'
    >>> unicode(A + B, unicode_sub_super=False)
    'Â^(1) + B̂^(1)'
    >>> unicode(A + B, unicode_op_hats=False)
    'A⁽¹⁾ + B⁽¹⁾'

    ```

    Note that the accepted parameters and their default values may be changed
    through {func}`.init_printing` or {func}`.configure_printing`.
    """
    try:
        if cache is None and len(settings) == 0:
            return unicode.printer.doprint(expr)
        else:
            printer = unicode._printer_cls(cache, settings)
            return printer.doprint(expr)
    except AttributeError:
        # init_printing was not called. Setting up defaults
        unicode._printer_cls = QalgebraUnicodePrinter
        unicode.printer = unicode._printer_cls()
        return unicode(expr, cache=cache, **settings)


def latex(expr, *, cache=None, **settings):
    r"""Return a LaTeX representation of the given object or expression.

    Arguments:

    - `expr`: Expression to print
    - `cache`: Dictionary to use for caching, or None. It maps expressions to
      strings.
    - `show_hs_label`: Whether to show a label for the Hilbert space of `expr`.
      By default (`show_hs_label=True`), the label is shown as a superscript.
      It can be shown as a subscript with `show_hs_label='subscript'` or
      suppressed entirely (`show_hs_label=False`).
    - `sig_as_ketbra`: Whether to render instances of {class}`.LocalSigma` as a
      ket-bra (default), or as an operator symbol
    - `tex_op_macro`: Format string with the macro to use for operator symbols.
      Must accept `name` as a format key.
    - `tex_textop_macro`: Like `tex_op_macro`, for multi-letter operator names
    - `tex_sop_macro`: Like `tex_op_macro`, for super-operator symbols
    - `tex_textsop_macro`: Like `tex_op_macro`, for multi-letter super-operator
      names
    - `tex_identity_sym`: Macro for the identity symbol
    - `tex_use_braket`: If True, use macros from the [braket
      package](https://ctan.org/pkg/braket). Note that this will not
      automatically render in Jupyter notebooks, but it is recommended when
      generating LaTeX for a document.
    - `tex_frac_for_spin_labels`: Whether to use `\frac` when printing basis
      state labels for spin Hilbert spaces

    Examples:

    ```python
    >>> A = OperatorSymbol('A', hs=1); B = OperatorSymbol('B', hs=1)
    >>> latex(A + B)
    '\\hat{A}^{(1)} + \\hat{B}^{(1)}'
    >>> latex(A + B, cache={A: 'A', B: 'B'})
    'A + B'
    >>> latex(A + B, show_hs_label='subscript')
    '\\hat{A}_{(1)} + \\hat{B}_{(1)}'
    >>> latex(A + B, show_hs_label=False)
    '\\hat{A} + \\hat{B}'
    >>> latex(LocalSigma(0, 1, hs=1))
    '\\left\\lvert 0 \\middle\\rangle\\!\\middle\\langle 1 \\right\\rvert^{(1)}'
    >>> latex(LocalSigma(0, 1, hs=1), sig_as_ketbra=False)
    '\\hat{\\sigma}_{0,1}^{(1)}'
    >>> latex(A + B, tex_op_macro=r'\Op{{{name}}}')
    '\\Op{A}^{(1)} + \\Op{B}^{(1)}'
    >>> CNOT = OperatorSymbol('CNOT', hs=1)
    >>> latex(CNOT)
    '\\text{CNOT}^{(1)}'
    >>> latex(CNOT, tex_textop_macro=r'\Op{{{name}}}')
    '\\Op{CNOT}^{(1)}'

    >>> A = SuperOperatorSymbol('A', hs=1)
    >>> latex(A)
    '\\mathrm{A}^{(1)}'
    >>> latex(A, tex_sop_macro=r'\SOp{{{name}}}')
    '\\SOp{A}^{(1)}'
    >>> Lindbladian = SuperOperatorSymbol('Lindbladian', hs=1)
    >>> latex(Lindbladian)
    '\\mathrm{Lindbladian}^{(1)}'
    >>> latex(Lindbladian, tex_textsop_macro=r'\SOp{{{name}}}')
    '\\SOp{Lindbladian}^{(1)}'

    >>> latex(IdentityOperator)
    '\\mathbb{1}'
    >>> latex(IdentityOperator, tex_identity_sym=r'\identity')
    '\\identity'
    >>> latex(LocalSigma(0, 1, hs=1), tex_use_braket=True)
    '\\Ket{0}\\!\\Bra{1}^{(1)}'

    >>> spin = SpinSpace('s', spin=(1, 2))
    >>> up = SpinBasisKet(1, 2, hs=spin)
    >>> latex(up)
    '\\left\\lvert +1/2 \\right\\rangle^{(s)}'
    >>> latex(up, tex_frac_for_spin_labels=True)
    '\\left\\lvert +\\frac{1}{2} \\right\\rangle^{(s)}'

    ```

    Note that the accepted parameters and their default values may be changed
    through {func}`.init_printing` or {func}`.configure_printing`.
    """
    try:
        if cache is None and len(settings) == 0:
            return latex.printer.doprint(expr)
        else:
            printer = latex._printer_cls(cache=cache, settings=settings)
            return printer.doprint(expr)
    except AttributeError:
        # init_printing was not called. Setting up defaults
        latex._printer_cls = QalgebraLatexPrinter
        latex.printer = latex._printer_cls()
        return latex(expr, cache=cache, **settings)


def tex(expr, *, cache=None, **settings):
    """Alias for {func}`.latex`."""
    return latex(expr, cache=cache, **settings)


def srepr(expr, *, indented=False, cache=None):
    """Render the given expression into a string that can be evaluated.

    Evaluating the string in an appropriate context re-instantiates an
    identical expression. If `indented` is False (default), the resulting
    string is a single line. Otherwise, the result is a multiline string, and
    each positional and keyword argument of each {class}`.Expression` is on a
    separate line, recursively indented to produce a tree-like output. The
    `cache` is a dictionary that maps expressions to strings, and may be used
    to generate more readable expressions.

    For example:

    ```python
    >>> hs = LocalSpace('1')
    >>> A = OperatorSymbol('A', hs=hs); B = OperatorSymbol('B', hs=hs)
    >>> expr = A + B
    >>> srepr(expr)
    "OperatorPlus(OperatorSymbol('A', hs=LocalSpace('1')), OperatorSymbol('B', hs=LocalSpace('1')))"
    >>> eval(srepr(expr)) == expr
    True
    >>> srepr(expr, cache={hs:'hs'})
    "OperatorPlus(OperatorSymbol('A', hs=hs), OperatorSymbol('B', hs=hs))"
    >>> eval(srepr(expr, cache={hs:'hs'})) == expr
    True
    >>> print(srepr(expr, indented=True))
    OperatorPlus(
        OperatorSymbol(
            'A',
            hs=LocalSpace(
                '1')),
        OperatorSymbol(
            'B',
            hs=LocalSpace(
                '1')))
    >>> eval(srepr(expr, indented=True)) == expr
    True

    ```

    The {func}`.print_tree` and {func}`.tree` functions produce an output
    similar to the indented {func}`.srepr`, for interactive use. Their result
    cannot be evaluated and the exact output depends on {func}`.init_printing`.

    The {func}`.dotprint` function provides a way to graphically explore the
    tree structure of an expression.
    """
    if indented:
        printer = IndentedSReprPrinter(cache=cache)
    else:
        printer = QalgebraSReprPrinter(cache=cache)
    return printer.doprint(expr)


# Map acceptable values for `str_format` and `repr`_format in
# `init_printing` to a print function
_PRINT_FUNC = {
    'ascii': ascii,
    'unicode': unicode,
    'latex': latex,
    'tex': latex,
    'srepr': srepr,
    'indsrepr': partial(srepr, indented=True),
    'tree': tree,  # init_printing will modify this for unicode support
}
