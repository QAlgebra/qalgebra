# Known bugs

These bugs predate the move to the current tooling. All of them were reproduced by running the code, unless marked otherwise.

## Wrong results

- `OperatorTimesKet.series_expand` returns one element per product of terms instead of one per order. `KetBra.series_expand` is reported to have the same problem, but raises `UnequalSpaces` in a simple example.

## Exceptions

- `series_expand` of an indexed sum: `TypeError` (missing `ranges`). The same applies to `QuantumDerivative` (`derivs`, not verified).
- `substitute` for a list or a dict: `TypeError` (unhashable).
- `free_symbols` of a derivative that is evaluated at a plain number: `AttributeError`.
- `OperatorPlusMinusCC.diff`: `AttributeError`.
- `LocalSpace & FullSpace` and `FullSpace.isdisjoint(...)`: `AlgebraError`.
- `convert_to_sympy_matrix` for `Displace` and `Squeeze`: `AttributeError`.
- `convert_to_qutip` for `KetBra`: `ValueError`.

## Not verified

- `algebraic_properties.py`: wrong arguments in calls of helper functions for the sum over Kronecker deltas.
- `spin_algebra.py`: uses `ls.basis`, which does not exist. Some functions return None for invalid types.
- `printing/__init__.py`: `configure_printing` is not undone if `init_printing` was never called.
