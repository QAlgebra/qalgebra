# Known bugs

All of these bugs were reproduced by running the code. In the examples, `A`, `B`, and `C` are operator symbols, `x` and `y` are SymPy symbols, `k` and `l` are kets in different Hilbert spaces, and `i` and `j` are instances of `IdxSym`.

## Wrong results

- For a symbol `z` that is not known to be real, the adjoint of a symbolic derivative is the derivative of the adjoint, which is only correct for a real symbol: `A(z).diff(z).dag()` is equal to `A(z).dag().diff(z)`, for operators and states. A complete solution requires derivatives with respect to `conjugate(z)`.
- The adjoint of a superoperator is inconsistent for complex coefficients: `SPre(z * B + A).dag()` is `SPost(A + z * B)`, but after calling `expand`, the coefficient is `conjugate(z)`.
- Derivatives and series expansions ignore the symbols in the values of an `IndexOverList`: `Sum(i, (x, 2))(i).diff(x)` is zero, although the sum is `x + 2`.
- Replacing a compound expression in a derivative with a value that contains a symbol of the derivative mixes up the two: with a SymPy function `f`, `A(x, f(y)).diff(x).substitute({f(y): x})` gives the derivative of `A(x, x)`.
- The `free_symbols` of an evaluated derivative don't include any `sympy.Dummy`.
- The complex conjugate of `p**a` for a `BraKet` `p` is always `conjugate(p)**conjugate(a)`, which is wrong for a negative real value of `p` if `a` is not an integer.
- A plain SymPy symbol in the values of an `IndexOverList` becomes a fixed part of a label in `doit`, so that a later substitution of the symbol has no effect.
- An `IndexOverFockSpace` ignores substitutions for a symbol in the label of its Hilbert space, and its `free_symbols` don't include that symbol.


## Exceptions

- Printing the adjoint of a superoperator applied to an operator as a factor in a product raises a `TypeError`, e.g. in `ascii(((S * A) * B).dag())` for a superoperator `S`.
- The function `latex` raises a `RecursionError` for an `IdxSym` that is a scalar or an argument, e.g. in `latex(ScalarValue(i))`.
- A `CoherentStateKet` can be created in a `SpinSpace`, although it is defined in terms of Fock states. Multiplying it with `Displace` then raises a `TypeError` about the type of a label.
- The `simplify_scalar` method of a `BasisKet` raises a `BasisNotSetError` if its Hilbert space has no basis. Differentiating the product of such a ket with another state fails for this reason.
- Printing a `Bra` raises a `TypeError` if the ket contains a sum of operators with the `IdentityOperator`.
- The powers `2**p` and `x**p` raise a `TypeError` for a `BraKet` `p`, although `ScalarPower.create(2, p)` works.
- The `to_fock_representation` of a `CoherentStateKet` with a `BraKet` as the amplitude raises a `SympifyError`.
- The function `sqrt` raises a `ValueError` for a negative `float`.
- The function `convert_to_sympy_matrix` cannot convert scalars, or an operator with a `BraKet` in its coefficient.

In `convert_to_qutip`:

- An `OperatorDerivative`, `StateDerivative`, or `ScalarDerivative` cannot be converted.
- The `ZeroKet` cannot be converted.

## Limitations

- With a `numpy` array on the left, `array == matrix` compares each element of the array with the entire `Matrix`, and `array + matrix` returns an array instead of a `Matrix`.
- A sum over a `KroneckerDelta` ignores the range of the index if the index is replaced by a symbol: `Sum(i, 0, 2)(KroneckerDelta(i, j))` is 1 for any `j`. This is a documented trade-off, see `_RESOLVE_KRONECKER_WITH_PIECEWISE` in `algebraic_properties.py`.
- `convert_to_sympy_matrix` is very slow for `Displace` and `Squeeze` with a numerical amplitude in larger Hilbert spaces: dimension 3 takes 0.04 seconds, and dimension 6 more than 4 seconds.
- Some equal expressions have different forms, and are not equal when compared:
  - For a sum `P`, the products `(-P) * Q` and `-(P * Q)` are not equal, and `2 * P - P` is not simplified to `P`. Call `expand` to compare them. For a sum of scalars, `(-P) / P` is not simplified to -1, even with `expand`.
  - The sum of `Sum(i, 0, 2)(P)` and `Sum(i, 0, 2)(-P)` for a sum `P` of operators or states that depends on `i` is zero only after calling `doit`.
  - For an indexed sum of scalars `s = Sum(i, 0, 2)(i)`, `s + s` is not equal to `2 * s`, and `2 * s - s` is not simplified to `s`.
  - An `OperatorSymbol` is not applied to the matching factor of a `TensorKet`, unlike a `LocalOperator` such as `Create`. Thus, a product of operator symbols times `k * l` is not equal to the product of the states that result from applying each of them.
  - `KroneckerDelta(i, 2*j).substitute({i: n})` is not equal to `KroneckerDelta(n, 2*j)`.
  - Products of superoperators that combine symbols with `SPre` and `SPost` can depend on the grouping of the factors, because the product of `SPre(A)` and `SPre(B)` is always combined to `SPre(A * B)`, even if `A` and `B` are in different Hilbert spaces.
  - A derivative that is evaluated at a symbol can be written with different bound symbols: `A(x).diff(x).substitute({x: y})` is the derivative of `A(y)`, and is not equal to `A(x).diff(x).evaluate_at({x: y})`.
  - For `F` in `FullSpace` and `B` in `h2`, the trace of `F * B` over `h1` is not equal to the trace of `F` times `B`.
- There are no indexed sums of superoperators.
- Creating a `TensorKet` of basis states builds the labels of all basis states of the product space. This takes 0.13 seconds for six factors of dimension 10, and ten times longer for each additional factor.
