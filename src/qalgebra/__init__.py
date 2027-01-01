"""Main QAlgebra package.

The {mod}`qalgebra` package exposes all of QAlgebra's functionality for easy
interactive or programmative use.

For interactive usage, the package should be initialized as follows:

```python
>>> import qalgebra
>>> qalgebra.init_printing()

```

The package provides a "flat" API. That is, after

```python
>>> import qalgebra

```

all submodules are directly accessible, e.g.

```python
>>> qalgebra.core.operator_algebra.OperatorSymbol
<class 'qalgebra.core.operator_algebra.OperatorSymbol'>

```

Furthermore, every package exports the "public" symbols of any of its
submodules and subpackages (public symbols are those listed in [`__all__`][]):

```python
>>> (qalgebra.core.operator_algebra.OperatorSymbol is
...  qalgebra.core.OperatorSymbol is qalgebra.OperatorSymbol)
True

```

In an interactive context (and only there!), a star import such as

```python
from qalgebra import *
```

may be useful.

[`__all__`]: https://docs.python.org/3/tutorial/modules.html#importing-from-a-package
"""

import importlib
from importlib.metadata import version

import qalgebra._flat_api_tools
import qalgebra._rules

__all__ = ['init_algebra']  # will be extended by _import_submodules

__version__ = version("qalgebra")


def init_algebra(*, default_hs_cls='LocalSpace'):
    """Initialize the algebra system.

    Arguments:

    - `default_hs_cls`: The name (`str`) of the {class}`.LocalSpace` subclass
      that should be used when implicitly creating Hilbert spaces, e.g., in
      {class}`.OperatorSymbol`.
    """
    from qalgebra.core.abstract_quantum_algebra import QuantumExpression
    from qalgebra.core.hilbert_space_algebra import LocalSpace

    default_hs_cls = getattr(
        importlib.import_module('qalgebra'), default_hs_cls
    )
    if issubclass(default_hs_cls, LocalSpace):
        QuantumExpression._default_hs_cls = default_hs_cls
    else:
        raise TypeError("default_hs_cls must be a subclass of LocalSpace")
    # TODO: init_algebra should eventually control which rules QAlgebra uses.


# dynamic initialization

qalgebra._flat_api_tools._import_submodules(__all__, __path__, __name__)

qalgebra._rules._algebraic_rules()
init_algebra()
