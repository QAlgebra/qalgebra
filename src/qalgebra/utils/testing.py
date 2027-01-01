"""Collection of routines needed for testing.

This includes proto-fixtures, i.e., routines that should be imported and then
turned into a fixture with the `pytest.fixture` decorator. See the [pytest
documentation](https://docs.pytest.org/en/stable/how-to/fixtures.html).
"""

import os
import shutil

from qalgebra.printing.asciiprinter import QalgebraAsciiPrinter

__all__ = []
__private__ = [
    'QalgebraAsciiTestPrinter',
    'datadir',
    'check_idempotent_create',
]


class QalgebraAsciiTestPrinter(QalgebraAsciiPrinter):
    """A printer subclass for testing."""

    _default_settings = {
        'show_hs_label': True,  # alternatively: False, 'subscript'
        'sig_as_ketbra': True,
    }


def datadir(tmpdir, request):
    """Proto-fixture that provides a test module's data in a temporary folder.

    This looks for a folder with the same name as the test module and, if
    available, copies all contents to a temporary directory so that tests can
    use them freely. Returns the path of the temporary directory as a string.

    In any test, import the `datadir` routine and turn it into a fixture:

    ```python
    >>> import pytest
    >>> import qalgebra.utils.testing
    >>> datadir = pytest.fixture(qalgebra.utils.testing.datadir)

    ```
    """
    # http://stackoverflow.com/questions/29627341/pytest-where-to-store-expected-data
    filename = request.module.__file__
    test_dir, _ = os.path.splitext(filename)

    if os.path.isdir(test_dir):
        shutil.copytree(test_dir, str(tmpdir), dirs_exist_ok=True)

    return str(tmpdir)


def check_idempotent_create(expr):
    """Check that re-creating an expression does not change it."""
    from qalgebra.core.abstract_algebra import Expression

    print("*** CHECKING IDEMPOTENCY of %s" % expr)
    if isinstance(expr, Expression):
        new_expr = expr.create(*expr.args, **expr.kwargs)
        assert new_expr == expr, f"{expr!r} re-creates as {new_expr!r}"
    print("*** IDEMPOTENCY OK")
