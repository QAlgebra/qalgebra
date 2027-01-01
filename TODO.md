# Known bugs

These bugs predate the move to the current tooling. All of them were reproduced by running the code, unless marked otherwise.

## Wrong results

- `convert_to_sympy_matrix` returns wrong matrices for `Jz`, `Jplus`, and `Jminus`. For spin 1, `Jz` is not diagonal. `convert_to_qutip` is correct for the same operators.
- `ScalarIndexedSum.__mul__` and `__rmul__` rename the index in the term, but not in the range: `(2 * i) * Sum(i, 1, 2)(i)` gives `Sum(i, 1, 2)(2 * i * i.prime)`, where `i` should be free and `i.prime` bound. The test `test_scalar_indexed_sum` asserts the current behavior.
- `OperatorTimesKet.series_expand` returns one element per product of terms instead of one per order. `KetBra.series_expand` is reported to have the same problem, but raises `UnequalSpaces` in a simple example.
- `IndexOverFockSpace.piecewise_one` includes the index `dimension`, which is one too many.
- `commutator(A, 0)` and `anti_commutator(A, 0)` treat the zero as a missing argument, and return a superoperator.
- `Pattern.__eq__` ignores the `head`, so `pattern(OperatorSymbol, 1) == pattern(KetSymbol, 1)`.
- `srepr` of a `SpinSpace` omits a custom `basis`.
- `rewrite_with_operator_pm_cc(A - A.dag())` is not rewritten, unlike `A + A.dag()`.
- The LaTeX printer is reported to mix up superscripts and subscripts (`printing/latexprinter.py`, not verified).

## Exceptions

- `series_expand` of an indexed sum: `TypeError` (missing `ranges`). The same applies to `QuantumDerivative` (`derivs`, not verified).
- `substitute` for a list or a dict: `TypeError` (unhashable).
- `free_symbols` of a derivative that is evaluated at a plain number: `AttributeError`.
- `OperatorPlusMinusCC.diff`: `AttributeError`.
- `LocalSpace & FullSpace` and `FullSpace.isdisjoint(...)`: `AlgebraError`.
- `convert_to_sympy_matrix` for `Displace` and `Squeeze`: `AttributeError`.
- `convert_to_qutip` for `KetBra`: `ValueError`.
- `ascii` of a `Sum` with a `step`: `TypeError`.

## Not verified

- `hilbert_space_algebra.py`: an unknown string label gives a `TypeError` instead of the documented `KeyError`.
- `matrix_algebra.py`: `_get_blocks` slices the wrong range for column vectors.
- `algebraic_properties.py`: wrong arguments in calls of helper functions for the sum over Kronecker deltas.
- `spin_algebra.py`: uses `ls.basis`, which does not exist. Some functions return None for invalid types.
- `pattern_matching.py`: `UnboundLocalError` when matching empty arguments.
- `printing/__init__.py`: `configure_printing` is not undone if `init_printing` was never called.
