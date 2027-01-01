# Known bugs

All of these bugs were reproduced by running the code. In the examples, `A`, `B`, and `C` are operator symbols, `x` and `y` are SymPy symbols, `k` and `l` are kets in different Hilbert spaces, and `i` and `j` are instances of `IdxSym`.

## Wrong results

- Eliminating a `KroneckerDelta` with a plain SymPy symbol `n` turns `n` into a fixed part of the label of a symbol. A later `substitute({n: 1})` has no effect. For a `FockIndex`, `FockLabel`, or `SpinIndex`, creating the sum raises a `TypeError` or `ValueError`. A solution is not to eliminate the delta in these cases.
- The method `substitute` treats the symbols of a derivative like any other argument. Substituting `y` by `x` in `A(x, y).diff(x)` gives the derivative of `A(x, x)`, so that `x` has two meanings, and substituting `x` by 3 gives a derivative with respect to 3. The expansion of `A(x, y).diff(x)` in `y` about a point that contains `x` is wrong for the same reason. A solution is to allow `evaluate_at` for every symbol that the operand depends on, and to use it in `substitute`.
- The series expansion of a scalar treats a parameter as real if it has no assumptions: `ScalarValue(conjugate(z)).series_expand(z, 0, 1)` gives `(0, 1)`, because SymPy expands `conjugate(z)` as `z`. This also affects `OperatorPlusMinusCC`.
- `OperatorDerivative.create(2 * A(x), derivs={x: 1}, vals={x: 3})` ignores `vals`, and returns the derivative at `x`. This depends on how `substitute` handles derivatives.
- Derivatives and series expansions ignore the symbols in the values of an `IndexOverList`: `Sum(i, (x, 2))(i).diff(x)` is zero, although the sum is `x + 2`.
- Comparing a `Matrix` with a number compares all elements, so that `Matrix([[1, 1]]) == 1` is true.
- An `IndexOverFockSpace` ignores substitutions for a symbol in the label of its Hilbert space, and its `free_symbols` don't include that symbol.


## Exceptions

- `ScalarValue(x**2.0).series_expand(x, 0, 2)` raises a `TypeError`, and the expansion of `(1 + x)**2.0` never returns, because of an infinite loop in SymPy. A solution is to convert exponents with an integer value to integers.
- A `CoherentStateKet` can be created in a `SpinSpace`, although it is defined in terms of Fock states. Multiplying it with `Displace` then raises a `TypeError` about the type of a label.
- Substituting a `BraKet` for a symbol raises a `SympifyError` if the expression contains any SymPy scalar, e.g. in `(x * A).substitute({y: k.dag() * k})`.
- The inner and outer products of a `TensorKet` with one factor in `TrivialSpace` and one in `FullSpace` raise an `AlgebraError`.
- Dividing a `Matrix` of operators by zero, and `Zero ** sympy.Integer(-1)`, raise a `ValueError` instead of a `ZeroDivisionError`. Dividing a `Matrix` of numbers by zero gives infinite elements.

In `convert_to_qutip`:

- A `BraKet`, or any other scalar, cannot be converted, and a `BraKet` as the coefficient of an operator raises a `TypeError`. The function could return the number times the identity in `full_space`.
- An `OperatorDerivative` cannot be converted.

## Limitations

- A sum over a `KroneckerDelta` ignores the range of the index if the index is replaced by a symbol: `Sum(i, 0, 2)(KroneckerDelta(i, j))` is 1 for any `j`. This is a documented trade-off, see `_RESOLVE_KRONECKER_WITH_PIECEWISE` in `algebraic_properties.py`.
- `FullSpace.isdisjoint(TrivialSpace)` is false, as documented, although the two have no common local factor. Therefore, operators in these two spaces are not recognized as commuting.
- `convert_to_sympy_matrix` is very slow for `Displace` and `Squeeze` with a numerical amplitude in larger Hilbert spaces: dimension 3 takes 0.04 seconds, and dimension 6 more than 4 seconds.
- Some equal expressions have different forms, and are not equal when compared:
  - The difference `P - P` is zero if `P` is a sum of operators, but not for a sum of scalars, states, or superoperators. Call `expand` to simplify it.
  - For an indexed sum of scalars `s = Sum(i, 0, 2)(i)`, `s + s` is not equal to `2 * s`, and `2 * s - s` is not simplified to `s`.
  - An `OperatorSymbol` is not applied to the matching factor of a `TensorKet`, unlike a `LocalOperator` such as `Create`. Thus, a product of operator symbols times `k * l` is not equal to the product of the states that result from applying each of them.
  - `KroneckerDelta(i, 2*j).substitute({i: n})` is not equal to `KroneckerDelta(n, 2*j)`.
- There are no indexed sums of superoperators.
- Creating a `TensorKet` of basis states builds the labels of all basis states of the product space. This takes 0.13 seconds for six factors of dimension 10, and ten times longer for each additional factor.
