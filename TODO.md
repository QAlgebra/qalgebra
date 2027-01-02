# Known bugs

All of these bugs were reproduced by running the code. In the examples, `A`, `B`, and `C` are operator symbols, `x` and `y` are SymPy symbols, `k` and `l` are kets in different Hilbert spaces, and `i` and `j` are instances of `IdxSym`.

## Wrong results

- The argument `indices=['i']` of `doit` has no effect if the index is not an integer, i.e., `IdxSym('i', integer=None)`.
- A partial `doit` of a sum over several indices can confuse an index with the same symbol in the values of an `IndexOverList`.

## Exceptions

- Substituting the Hilbert space of `BasisKet(0, hs=LocalSpace('1'))` with a `SpinSpace` raises a `TypeError` about the type of a label.
- For a `KroneckerDelta` that is zero for every integer, `Sum(i, 0, 2)(KroneckerDelta(3*i, 1))` raises an `AssertionError`.
- For `numpy` numbers, `ScalarValue(numpy.int64(6)).doit()` raises a `RecursionError`.
- Expressions with a coefficient such as `3 * A` cannot be copied with `copy.deepcopy` or `pickle`, which raise a `RecursionError`.
- The root of a negative `numpy.float64` raises a `ValueError`, e.g. in `ScalarValue.create(numpy.float64(-4))**0.5`.
- The `to_fock_representation` of a `CoherentStateKet` with a `BraKet` as the amplitude raises a `SympifyError`.
- The function `convert_to_sympy_matrix` cannot convert scalars, or an operator with a `BraKet` in its coefficient.

In `convert_to_qutip`:

- The `TrivialKet` cannot be converted.
- An `OperatorDerivative`, `StateDerivative`, or `ScalarDerivative` cannot be converted.

## Limitations

- With a `numpy` array on the left, `array == matrix` compares each element of the array with the entire `Matrix`, and `array + matrix` returns an array instead of a `Matrix`.
- The complex conjugate of `p**a` for a `BraKet` `p` is always `conjugate(p)**conjugate(a)`, which is wrong for a negative real value of `p` if `a` is not an integer. This is documented in `ScalarPower`. A solution would require a class for the unevaluated conjugate of a scalar.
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
- An expression that depends on an element `t[i]` of an `IndexedBase` cannot be expanded in another element `t[j]` with `series_expand`.
- There are no indexed sums of superoperators.
- Creating a `TensorKet` of basis states builds the labels of all basis states of the product space. This takes 0.13 seconds for six factors of dimension 10, and ten times longer for each additional factor.
