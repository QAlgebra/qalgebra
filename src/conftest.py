"""Set up the environment for doctests.

This file is automatically evaluated by pytest. It ensures that we can write
doctests without distracting import statements in the doctest.
"""

import numpy
import pytest
import sympy

import qalgebra


@pytest.fixture(autouse=True)
def set_doctest_env(doctest_namespace):
    """Set up the doctest environment.

    The expected output in docstrings assumes ASCII printing, independent of
    the terminal.
    """
    qalgebra.init_printing(str_format='ascii', repr_format='ascii', reset=True)
    doctest_namespace['numpy'] = numpy
    doctest_namespace['sympy'] = sympy
    doctest_namespace['qalgebra'] = qalgebra
    for attr in qalgebra.__all__:
        doctest_namespace[attr] = getattr(qalgebra, attr)
