# CLAUDE.md

Python package `qalgebra` (in `src/`) for symbolic quantum algebra: operators, states, and superoperators on explicit Hilbert spaces, built on top of [SymPy](https://docs.sympy.org).

## Development

The environment is managed by `uv`; the `Makefile` wraps common tasks (`make help`).

- `make test`: run the suite (pytest via `uv run`, includes doctests in modules and in `*.md`; stops at the first failure)
- `make test-lowest`: run against the lowest supported Python (3.11) and dependencies
- `make lint`: `black-check`, `isort-check`, `flake8`, `pylint`, `check-changelog`
- `make black` / `make isort`: auto-format
- `make docs`: build the Sphinx HTML docs (requires Graphviz; warnings are errors)
- `make changelog`: validate and fill in missing `[#N]` link targets (uses the GitHub API)

Run a single test with `uv run pytest tests/algebra/test_rules.py::test_name`.

Keep `CHANGELOG.md` up to date with every user-facing change; see the "Changelog" section of @CONTRIBUTING.md.

## Architecture

- `core/` defines the algebras. Everything derives from `Expression` and `Operation` (`core/abstract_algebra.py`) and, with an associated Hilbert space, `QuantumExpression` (`core/abstract_quantum_algebra.py`). Expressions are immutable, and are instantiated through the `create` class method, which applies the `simplifications` of the class. `library/` adds specific operators on top of `core/`.
- The rules for pattern-based simplifications (`_rules` and `_binary_rules` of each class) are defined in one place, `_rules.py`, and attached when `qalgebra` is imported.
- `printing/` has one printer class per output format (ASCII, Unicode, LaTeX, and `srepr`), each with a sub-printer for SymPy objects in `printing/sympy.py`.
- The API is "flat": importing `qalgebra` recursively imports all submodules and re-exports the names in their `__all__` from every parent package (`_flat_api_tools.py`). Public names must therefore be unique, and every public name of a module must be listed in `__all__` or `__private__` (checked by `tests/test_flat_api.py`). Packages start from a literal `__all__ = []`, which autodoc2 needs.

## Conventions

- Python code has a line length of 79, and is formatted with black (without string normalization) and isort.
- Docstrings are MyST Markdown, rendered by autodoc2. The format is described in @CONTRIBUTING.md.
- Markdown prose in `.md` files is never hard-wrapped.
- Docstrings and documentation describe the current behavior, never the development history.

See @CONTRIBUTING.md.
