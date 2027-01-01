# QAlgebra

[![Source code on Github](https://img.shields.io/badge/QAlgebra-qalgebra-blue.svg?logo=github)][Github]
[![PyPI](https://img.shields.io/pypi/v/qalgebra)](https://pypi.python.org/pypi/qalgebra)
[![Documentation](https://img.shields.io/badge/docs-gh--pages-blue.svg)][docs]
[![Docs](https://github.com/QAlgebra/qalgebra/actions/workflows/docs.yml/badge.svg?branch=master)](https://github.com/QAlgebra/qalgebra/actions?query=workflow%3ADocs)
[![Tests](https://github.com/QAlgebra/qalgebra/actions/workflows/test.yml/badge.svg?branch=master)](https://github.com/QAlgebra/qalgebra/actions?query=workflow%3ATests)
[![Coverage](https://codecov.io/gh/QAlgebra/qalgebra/branch/master/graph/badge.svg)](https://codecov.io/gh/QAlgebra/qalgebra)
[![MIT License](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)

QAlgebra is a Python package for symbolic quantum algebra. It extends [SymPy][] with noncommuting operators, states, and superoperators that are defined on explicit Hilbert spaces, and renders expressions in standard quantum-mechanical notation.

Development of QAlgebra happens on [Github][].

You can read the full documentation [online][docs].

## Installation

To install the latest released version of QAlgebra:

```
pip install qalgebra
```

or, if you use [uv](https://docs.astral.sh/uv/):

```
uv add qalgebra
```

To install the latest development version from [Github][]:

```
pip install git+https://github.com/QAlgebra/qalgebra.git@master#egg=qalgebra
```


## Usage

Operators and states are defined on a Hilbert space, and can be combined with each other and with SymPy expressions. For example, this defines the Jaynes-Cummings Hamiltonian for a cavity and a two-level system:

```python
>>> from sympy import symbols
>>> from qalgebra import Destroy, LocalSigma, LocalSpace, unicode
>>> cavity = LocalSpace("c")
>>> tls = LocalSpace("q", basis=("g", "e"))
>>> a = Destroy(hs=cavity)
>>> sigma = LocalSigma("g", "e", hs=tls)
>>> Δ, Θ, g = symbols("Δ, Θ, g", real=True)
>>> H = (
...     Θ * a.dag() * a
...     + Δ * sigma.dag() * sigma
...     + g * (a.dag() * sigma + a * sigma.dag())
... )
>>> print(unicode(H, show_hs_label=False))
Θ â^† â + g (â^† |g⟩⟨e| + â |e⟩⟨g|) + Δ |e⟩⟨e|

```

Algebraic rules, such as the commutation relations of the creation and annihilation operators, are applied automatically:

```python
>>> print(unicode(a * a.dag(), show_hs_label=False))
𝟙 + â^† â

```

In a Jupyter notebook, expressions are shown as rendered LaTeX. See the [documentation][docs] for an overview of the [symbolic algebra][algebra] and the [printing system][printing].

[algebra]: https://qalgebra.github.io/qalgebra/symbolic_algebra.html
[printing]: https://qalgebra.github.io/qalgebra/printing.html

## Development

The project uses [uv](https://docs.astral.sh/uv/) to manage the development environment and [`make`](https://www.gnu.org/software/make/) as a task runner. After cloning the repository, run

```
make develop
```

to create a virtual environment with all development dependencies. Run `make help` for an overview of available targets, and see [CONTRIBUTING.md][] for full contributing guidelines.

To set a debugger breakpoint, use Python's built-in `breakpoint()`. The development environment includes [ipdb](https://github.com/gotcha/ipdb); activate it by setting the environment variable:

```
export PYTHONBREAKPOINT=ipdb.set_trace
```

[docs]: https://qalgebra.github.io/qalgebra/
[SymPy]: https://www.sympy.org
[Github]: https://github.com/QAlgebra/qalgebra
[CONTRIBUTING.md]: https://github.com/QAlgebra/qalgebra/blob/master/CONTRIBUTING.md
