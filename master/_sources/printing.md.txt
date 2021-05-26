(printing)=

# The Printing System

## Overview

As a computer algebra framework, QAlgebra puts great emphasis on the appropriate display of expressions, both in the context of a Jupyter notebook (QAlgebra's main "graphical interface") and in the terminal. The display can also be completely customized. The examples on this page assume an interactive session in which all public names were imported with `from qalgebra import *`.

The printing system is modeled closely after the printing system of SymPy (and directly builds on it). Unlike in SymPy, however, the display of an expression always directly reflects its algebraic structure (summands are not reordered, for example).

In a Jupyter notebook, expressions are shown via LaTeX. In an interactive (I)Python terminal, a Unicode rendering is used if the terminal supports Unicode, with a fallback to ASCII. The Unicode rendering can also be requested explicitly:

```python
>>> init_printing(repr_format='unicode')

>>> Create(hs='q_1') * CoherentStateKet(symbols('eta')**2/2, hs='q_1')
â^(q₁)† |α=η²/2⟩^(q₁)

```

These textual renderings can be obtained manually through the {func}`.ascii` and {func}`.unicode` functions.

Unlike in SymPy, the Unicode rendering does not span multiple lines. Also, QAlgebra does not rationalize the denominators of scalar fractions by default, to match the standard notation in quantum mechanics:

```python
>>> (BasisKet(0, hs=1) + BasisKet(1, hs=1)) / sqrt(2)
1/√2 (|0⟩⁽¹⁾ + |1⟩⁽¹⁾)

```

Compare this to the default in SymPy:

```python
>>> import sympy
>>> sympy.pprint((symbols('a') + symbols('b')) / sympy.sqrt(2), use_unicode=True)  # doctest: +NORMALIZE_WHITESPACE
√2⋅(a + b)
──────────
    2

```

With the default settings, the LaTeX renderer that produces the output in the Jupyter notebook uses only TeX macros that [MathJax][] understands. The {func}`.latex` function returns the LaTeX code. When generating code for a paper or report, it is better to customize the output for better readability with a more semantic use of macros, e.g., as

```python
>>> print(latex((BasisKet(0, hs=1) + BasisKet(1, hs=1)) / sqrt(2), tex_use_braket=True))
\frac{1}{\sqrt{2}} \left(\Ket{0}^{(1)} + \Ket{1}^{(1)}\right)

```

In addition to the "mathematical" display of expressions, QAlgebra also has functions to show the exact internal (tree) structure of an expression, either for debugging or for designing algebraic transformations.

The {func}`.srepr` function returns the most direct representation of an expression: a string (possibly with indentation for the tree structure) that evaluates to the exact same expression.

An alternative, specifically for interactive use, is the {func}`.print_tree` function. For a graphical representation of the tree structure, the {func}`.dotprint` function produces a graph in the [DOT language][].

[MathJax]: https://www.mathjax.org
[DOT language]: https://graphviz.org/doc/info/lang.html

## Basic Customization

At the beginning of an interactive session or notebook, the {func}`.init_printing` routine should be called. This routine associates specific printing functions, e.g., {func}`.unicode`, with the `__str__` and `__repr__` representations of an expression. These are what `str(expr)` and `repr(expr)` return; the latter is also the output in an interactive (I)Python session. The initialization also specifies the default settings for each printing function. For example, you could suppress the display of Hilbert space labels:

```python
>>> init_printing(show_hs_label=False, repr_format='unicode')
>>> (BasisKet(0, hs=1) + BasisKet(1, hs=1)) / sqrt(2)
1/√2 (|0⟩ + |1⟩)

```

Or, in a debugging session, you could switch the default representation to the indented form of {func}`.srepr`:

```python
>>> init_printing(repr_format='indsrepr')              # doctest: +SKIP
>>> (BasisKet(0, hs=1) + BasisKet(1, hs=1)) / sqrt(2)  # doctest: +SKIP
ScalarTimesKet(
    ScalarValue(
        Mul(Rational(1, 2), Pow(Integer(2), Rational(1, 2)))),
    KetPlus(
        BasisKet(
            0,
            hs=LocalSpace(
                '1')),
        BasisKet(
            1,
            hs=LocalSpace(
                '1'))))

```

The settings can also be changed *temporarily* via the {func}`.configure_printing` context manager.

If {func}`.init_printing` is called more than once, the settings accumulate. To start again from the default settings, pass the `reset` parameter:

```python
>>> init_printing(repr_format='unicode', reset=True)

```

## Printer Classes

The printing functions {func}`.ascii`, {func}`.unicode`, and {func}`.latex` each delegate to an internal printer object that subclasses `qalgebra.printing.base.QalgebraBasePrinter`. After the initialization, the printer object is available as the attribute `printer` of the printing function, e.g., `ascii.printer`.

For the ultimate control in customizing the printing system, you can implement your own subclasses of `QalgebraBasePrinter`, which is in turn a subclass of {class}`sympy.printing.printer.Printer`. Thus, the overview of [SymPy's printing system][] applies.

The QAlgebra printers conceptually extend the SymPy printers in the following ways:

* QAlgebra printers have support for caching. One reason for this is efficiency. More importantly, a pre-initialized cache can be passed to force certain expressions to be represented by fixed strings. This can make expressions considerably more readable, and aids in generating code from expressions; see the example for {func}`.srepr`.
* Every printer contains a sub-printer in the `_sympy_printer` attribute, instantiated from the `sympy_printer_cls` class attribute. Actual SymPy objects (e.g., scalar coefficients) are delegated to this sub-printer, while the main printer handles all {class}`.Expression` instances. The default sub-printers use classes from {mod}`qalgebra.printing.sympy` that implement some custom printing more in line with the conventions of quantum physics.

When {func}`.init_printing` is called with direct settings as in the previous section, these are used as *global* settings, and affect any printers (including SymPy sub-printers) that are instantiated afterwards.

The settings that are given to a printing function are used for that specific call only. If you define custom classes with different or additional settings and set them up for use with the printing functions (see below), the accepted arguments of the printing functions change accordingly.

[SymPy's printing system]: https://docs.sympy.org/latest/modules/printing.html

(ini_file_printing)=

## Customization through an INI File

While {func}`.init_printing` can simply be called with explicit settings to configure the printing system globally (see above), a more advanced setup can use an INI file. In this case, the path to the file cannot be combined with any other settings:

```python
init_printing(inifile='<path to file>')
```

An INI file can associate custom printer classes with the printing functions, and define the settings for those particular printers (as opposed to just global settings).

The INI file may have the sections `global`, `ascii`, `unicode`, and `latex`. Parameters in the `global` section are equivalent to those that could be passed to {func}`.init_printing` as direct settings. That is, they set up the printing functions to be used for `__str__` and `__repr__`, and set the global options for all printer classes.

The `ascii`, `unicode`, and `latex` sections configure the respective printing functions. To link them to custom printer classes, specify `printer` and `sympy_printer` as the full path to the class that should be used for the main printer and for the sub-printer for SymPy expressions. All other settings in these sections override the settings from `global` for that particular printer.

Consider the following annotated example for an INI file:

```ini
[global]
# The settings in the 'global' section are for all Printer classes (both
# SymPy and QAlgebra). They are equivalent to passing them to init_printing
# directly

# the printing function to use for str(expr)
str_format = ascii
# the printing function to use for repr(expr)
repr_format = unicode
# direct global settings
show_hs_label = False
sig_as_ketbra = False
# note that boolean values must be specified as "True" or "False"

# The three sections below associate the printing functions with particular
# Printer classes, and override the global settings for those particular
# printers

[ascii]
printer = qalgebra.printing.asciiprinter.QalgebraAsciiPrinter
# we use the SymPy StrPrinter here, instead of the default
# qalgebra.printing.sympy.SympyStrPrinter that is customized to not
# rationalize denominators
sympy_printer = sympy.printing.str.StrPrinter
# we override the settings from the 'global' section
show_hs_label = True
sig_as_ketbra = True

[unicode]
printer = qalgebra.printing.unicodeprinter.QalgebraUnicodePrinter
sympy_printer = qalgebra.printing.sympy.SympyUnicodePrinter
show_hs_label = subscript
unicode_op_hats = False

[latex]
printer = qalgebra.printing.latexprinter.QalgebraLatexPrinter
sympy_printer = qalgebra.printing.sympy.SympyLatexPrinter
# string values can be written un-escaped
tex_op_macro = \Op{{{name}}}
tex_use_braket = True
# You can also include options for the sympy_printer
inv_trig_style = full
```
