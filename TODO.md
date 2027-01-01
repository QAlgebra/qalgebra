# Known bugs

All of these bugs were reproduced by running the code, unless marked otherwise. In the examples, `A`, `B`, and `C` are operator symbols, `x` and `y` are SymPy symbols, and `i` and `j` are instances of `IdxSym`.

## Wrong results

- The conversion to QuTiP mixes two orders of the basis of a `SpinSpace`. `Jz`, `Jplus`, and `Jminus` have the state with the largest quantum number first, but `BasisKet` and `LocalSigma` have it last. For spin 1, the matrix of `Jz` multiplied with the vector for `|+1⟩` gives the eigenvalue -1. All other parts of the package, including `convert_to_sympy_matrix`, have the largest quantum number last.
- `PseudoInverse` and `NullSpaceProjector` are differentiated and expanded in a series as if they were linear. The expansion of `PseudoInverse(IdentityOperator + x * B)` in `x` gives the first-order coefficient `PseudoInverse(B)` instead of `-B`.
- Multiplying an indexed sum from the right with an operator or state that contains the index symbol captures the free index: `Sum(i, 0, 2)(A(i)) * B(i)` gives `Sum(i, 0, 2)(A(i) * B(i))`.
- In a product of scalars, `(i.prime * Sum(i, 0, 2)(i)) * i` renames the index to `i.prime`, which is already in use as a free symbol. For the same reason, `(s * s) * i` with `s = Sum(i, 0, 2)(i)` raises a `ValueError`.
- A sum over a `KroneckerDelta` ignores the range of the index: `Sum(i, 0, 2)(KroneckerDelta(i, 5))` gives 1 instead of 0. This is a documented trade-off, see `_RESOLVE_KRONECKER_WITH_PIECEWISE` in `algebraic_properties.py`. The range could be checked if both indices are numbers.
- Eliminating a `KroneckerDelta` with a plain SymPy symbol `n` turns `n` into a fixed part of the label of a symbol. A later `substitute({n: 1})` has no effect.
- The derivative of `A(x, y).diff(x).evaluate_at({x: y**2})` with respect to `y` does not apply the chain rule. If the evaluation point contains `x` itself, the derivative with respect to `x` is zero.
- Substituting `y` by `x` in `A(x, y).diff(x)` gives the derivative of `A(x, x)`, so that `x` has two meanings.
- Comparing two `Matrix` instances of different shapes broadcasts the elements: `Matrix([[1, 1]]) == Matrix([[1]])` is true.
- The printers omit the arguments of a symbol in its adjoint: `C(x).dag()` prints as the adjoint of `C`.
- `OperatorPlusMinusCC(x * B).series_expand(x, 0, 1)` treats `x` as real, even if it is not declared as such. The coefficients that are zero are returned as `0 + c.c.` instead of `ZeroOperator`.
- `SpinSpace` does not check the order of a `basis` that is given as a list. With `basis=['up', 'down']`, the labels are switched.
- `ProductSpace.basis_state` accepts negative indices and counts from the end, whereas `LocalSpace.basis_state` raises an `IndexError`.
- `IndexOverFockSpace.piecewise_one` is 1 for numbers that are not integers.
- `Bra(ZeroKet).is_zero` is false.
- Numbers in a sum of scalars are not combined: `(1 + braket) + 3` is not equal to `braket + 4`.
- A `Pattern` accepts two wildcards that match multiple arguments, and then ignores the first one.

## Exceptions

- Adding anything to an indexed sum from the right raises a `NotImplementedError`, as does the difference of two sums. `A + Sum(...)` works. This also affects the creation of some nested sums over a `KroneckerDelta`.
- Multiplying an indexed sum with a derivative that is evaluated at a point raises a `TypeError`.
- The adjoint of a `StateDerivative` is not a `Bra`. The second-order expansion of a `KetBra` of states that depend on the parameter raises an `OverlappingSpaces` exception.
- `Destroy * LocalSigma`, and `LocalSigma * Create`, raise a `SympifyError` if the `LocalSigma` has a symbolic `FockIndex`.
- Applying `Jplus` or `Jminus` to an indexed sum over all states of a `SpinSpace`, and then calling `doit`, raises a `ValueError` for the term outside of the Hilbert space. That term should be zero.
- Substituting a number for the index in a `SpinIndex` raises a `ValueError` if the `SpinSpace` has a custom `basis`.
- Calling `doit` for a sum over an empty range, e.g. `Sum(i, 2, 1)(i)`, raises an `AttributeError`.
- `TensorKet.create()` without operands raises a `RecursionError`.
- `commutator` and `anti_commutator` with a plain number as the only argument raise an `AttributeError`.
- `ProductSpace.basis_state` raises a `KeyError` instead of a `BasisNotSetError` for a label if a local factor has no basis, and an `AttributeError` for an argument of the wrong type.
- Taking `len` of an `IndexOverFockSpace` for a Hilbert space without a dimension raises a misleading `TypeError`.
- The function `substitute` raises a `TypeError` for a mutable `sympy.Matrix` or a NumPy array.
- `7 // One` raises a `TypeError`, although `7 // ScalarValue(2)` works.
- `unicode(OperatorSymbol('ALPHA', hs=0))` raises a `KeyError`.

In `convert_to_qutip`:

- A `BraKet` raises an exception. The function could return a number, or the number times the identity in `full_space`.
- A superoperator in a `full_space` with additional factors raises a `TypeError`.
- The `mapping` ignores the `full_space`, so a sum of a mapped operator and an operator in another Hilbert space raises a `ValueError`.
- A `CoherentStateKet` is not supported.

## Limitations

- `rewrite_with_operator_pm_cc` only finds pairs of neighboring terms in a sum, and does not rewrite `c * A - conjugate(c) * A.dag()`.
- The printed form of a sum does not show a `step` of -1, and a `step` of zero is accepted.
- The LaTeX printer renders `OperatorSymbol('A1', hs=0)` as `\text{A_{1}}`, which is invalid because LaTeX does not allow `_` inside of `\text`.
- `FullSpace.isdisjoint(TrivialSpace)` is false, whereas `TrivialSpace` is disjoint from every `LocalSpace`.
- `convert_to_sympy_matrix` is very slow for `Displace` and `Squeeze` with a numerical amplitude in larger Hilbert spaces (reported for dimension 6, not verified).
- In IPython and Jupyter, `configure_printing` does not remove the display formatters that SymPy registers (reported, not verified).
