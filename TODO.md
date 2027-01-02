# Known bugs

All of these bugs were reproduced by running the code. In the examples, `A`, `B`, and `C` are operator symbols, `x` and `y` are SymPy symbols, `k` and `l` are kets in different Hilbert spaces, and `i` and `j` are instances of `IdxSym`.

## Wrong results

- The series expansion of `Abs(z)` about 0 gives `(0, 1)`, which is only correct for a positive `z`. About a negative or symbolic point, it never returns.
- For a symbol `z` that is not known to be real, the adjoint of a symbolic derivative is the derivative of the adjoint, which is only correct for a real symbol: `A(z).diff(z).dag()` is equal to `A(z).dag().diff(z)`, for operators and states. A complete solution requires derivatives with respect to `conjugate(z)`.
- The adjoint of a superoperator is inconsistent for complex coefficients: `SPre(z * B + A).dag()` is `SPost(A + z * B)`, but after calling `expand`, the coefficient is `conjugate(z)`.
- The derivative of `p**z` with respect to `z` is zero for a `BraKet` `p`.
- The square root of the square of a `BraKet` `p` is always `p`, which is wrong for, e.g., a negative value.
- Products of scalars with a power can have two forms that are not equal: for two different `BraKet` instances `p` and `q`, `p * (p * q)` is not equal to `p**2 * q`.
- Derivatives and series expansions ignore the symbols in the values of an `IndexOverList`: `Sum(i, (x, 2))(i).diff(x)` is zero, although the sum is `x + 2`.
- Replacing a compound expression in a derivative with a value that contains a symbol of the derivative mixes up the two: with a SymPy function `f`, `A(x, f(y)).diff(x).substitute({f(y): x})` gives the derivative of `A(x, x)`.
- The `free_symbols` of an evaluated derivative don't include any `sympy.Dummy`.
- A plain SymPy symbol in the values of an `IndexOverList` becomes a fixed part of a label in `doit`, so that a later substitution of the symbol has no effect.
- An `IndexOverFockSpace` ignores substitutions for a symbol in the label of its Hilbert space, and its `free_symbols` don't include that symbol.


## Exceptions

- Printing the adjoint of a superoperator applied to an operator as a factor in a product raises a `TypeError`, e.g. in `ascii(((S * A) * B).dag())` for a superoperator `S`.
- The function `latex` raises a `RecursionError` for an `IdxSym` that is a scalar or an argument, e.g. in `latex(ScalarValue(i))`.
- `ScalarValue(x**2.0).series_expand(x, 0, 2)` raises a `TypeError`, and the expansion of `(1 + x)**2.0` never returns, because of an infinite loop in SymPy. A solution is to convert exponents with an integer value to integers.
- A `CoherentStateKet` can be created in a `SpinSpace`, although it is defined in terms of Fock states. Multiplying it with `Displace` then raises a `TypeError` about the type of a label.
- Substituting a `BraKet` for a symbol raises a `SympifyError` if the expression contains any SymPy scalar, e.g. in `(x * A).substitute({y: k.dag() * k})`.
- The inner and outer products of a `TensorKet` with one factor in `TrivialSpace` and one in `FullSpace` raise an `AlgebraError`.
- Dividing a `Matrix` of operators by zero, and `Zero ** sympy.Integer(-1)`, raise a `ValueError` instead of a `ZeroDivisionError`. Dividing a `Matrix` of numbers by zero gives infinite elements.

- The product `(A * LocalSigma(2, 1, hs=h)) * CoherentStateKet(0.5, hs=h)` raises a `RecursionError` for an operator symbol `A`, and so does applying `Create` twice to a `CoherentStateKet`. Therefore, second derivatives of a coherent state fail.
- A product such as `Displace(2 * p, hs=h) * CoherentStateKet(0.9, hs=h)` for a `BraKet` `p` raises a `SympifyError`. The same is true for `Phase`.
- The function `convert_to_sympy_matrix` cannot convert scalars, or an operator with a `BraKet` in its coefficient.

- Applying a local operator to a product of kets that all have symbolic labels raises a `SpaceTooLargeError`, e.g. for `LocalSigma(0, 1, hs=h1) * (BasisKet(1, hs=h_i) * BasisKet(1, hs=h_j))`.
- The `space` of an `OperatorTrace` raises an `AlgebraError` if the operand is in `FullSpace`, so that such a trace cannot be multiplied with anything.

In `convert_to_qutip`:

- An `OperatorDerivative`, `StateDerivative`, or `ScalarDerivative` cannot be converted.
- The `ZeroKet` cannot be converted.

## Limitations

- With a `numpy` array on the left, `array == matrix` compares each element of the array with the entire `Matrix`, and `array + matrix` returns an array instead of a `Matrix`.
- A sum over a `KroneckerDelta` ignores the range of the index if the index is replaced by a symbol: `Sum(i, 0, 2)(KroneckerDelta(i, j))` is 1 for any `j`. This is a documented trade-off, see `_RESOLVE_KRONECKER_WITH_PIECEWISE` in `algebraic_properties.py`.
- `convert_to_sympy_matrix` is very slow for `Displace` and `Squeeze` with a numerical amplitude in larger Hilbert spaces: dimension 3 takes 0.04 seconds, and dimension 6 more than 4 seconds.
- Some equal expressions have different forms, and are not equal when compared:
  - The difference `P - P` is zero if `P` is a sum of operators, but not for a sum of scalars, states, or superoperators. Call `expand` to simplify it.
  - For an indexed sum of scalars `s = Sum(i, 0, 2)(i)`, `s + s` is not equal to `2 * s`, and `2 * s - s` is not simplified to `s`.
  - An `OperatorSymbol` is not applied to the matching factor of a `TensorKet`, unlike a `LocalOperator` such as `Create`. Thus, a product of operator symbols times `k * l` is not equal to the product of the states that result from applying each of them.
  - `KroneckerDelta(i, 2*j).substitute({i: n})` is not equal to `KroneckerDelta(n, 2*j)`.
  - Products of superoperators that combine symbols with `SPre` and `SPost` can depend on the grouping of the factors, because the product of `SPre(A)` and `SPre(B)` is always combined to `SPre(A * B)`, even if `A` and `B` are in different Hilbert spaces.
  - A derivative that is evaluated at a symbol can be written with different bound symbols: `A(x).diff(x).substitute({x: y})` is the derivative of `A(y)`, and is not equal to `A(x).diff(x).evaluate_at({x: y})`.
- There are no indexed sums of superoperators.
- Creating a `TensorKet` of basis states builds the labels of all basis states of the product space. This takes 0.13 seconds for six factors of dimension 10, and ten times longer for each additional factor.
