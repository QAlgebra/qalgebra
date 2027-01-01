"""Set up the environment for doctests in the documentation.

This file is automatically evaluated by pytest when testing anything in the
docs folder. It ensures that the examples can use all public names of the
package without importing them, and that the printing system is initialized for
each page separately.
"""

collect_ignore = ['conf.py']

import pytest

import qalgebra


@pytest.fixture(autouse=True)
def set_doctest_env(doctest_namespace):
    """Set up the doctest environment.

    Each page starts with unicode printing. Since `init_printing` changes
    global state, it is reset to ASCII printing after each page.
    """
    doctest_namespace['qalgebra'] = qalgebra
    for attr in qalgebra.__all__:
        doctest_namespace[attr] = getattr(qalgebra, attr)
    qalgebra.init_printing(repr_format='unicode', reset=True)
    yield
    qalgebra.init_printing(str_format='ascii', repr_format='ascii', reset=True)
