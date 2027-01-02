# Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

* Added: support for Python 3.11 through 3.15
* Removed: support for Python 3.10 and older
* Removed: the `__git_version__` attribute
* Changed: the minimum supported version of SymPy is now 1.13, and the conversion to QuTiP requires QuTiP 5
* Changed: `watermark` is no longer a dependency
* Changed: a floating point division of scalars, e.g. `One / 2`, no longer compares equal to the corresponding SymPy rational number, following SymPy 1.13
* Changed: `init_algebra` is included in `__all__`
* Fixed: conversion of `Displace`, `Squeeze`, `Phase`, superoperators, and of the adjoint of an `OperatorSymbol` to QuTiP
* Fixed: comparing a SymPy object to a QAlgebra expression with `==` no longer raises a `SympifyError`
* Fixed: `One - expr` returned `1 + expr`, and `complex(One)` returned `1j`
* Fixed: the adjoint of a scalar times a superoperator returned `None`
* Fixed: expanding the adjoint of a sum, and the imaginary part of a `Matrix` whose entries define only a `conjugate` method
* Fixed: `tex` always raised a `TypeError`, as did `ascii` and `unicode` if called before `init_printing`
* Fixed: Unicode output is the default again in terminals that support it
* Fixed: the Unicode symbol for `Theta` was a capital tau
* Fixed: `unicode` printed the names of Greek symbols if the encoding of the terminal does not support them, as is common on Windows
* Fixed: `IndexOverFockSpace.piecewise_one` was 1 also for the index equal to the dimension of the Hilbert space, which is outside of the range
* Fixed: `rewrite_with_operator_pm_cc` rewrites `A - A.dag()` independently of the order of the terms in the sum
* Fixed: `commutator(A, 0)` and `anti_commutator(A, 0)` return zero, instead of treating the zero as a missing argument and returning a superoperator
* Fixed: two instances of `Pattern` that differ only in their `head` no longer compare equal
* Fixed: a custom `basis` of a `SpinSpace` is no longer lost in `srepr` and `substitute`, and `srepr` no longer fails for a `SpinSpace` that is the result of `substitute`
* Fixed: matching a pattern with positional arguments against an expression without arguments, e.g. `IdentityOperator`, no longer raises an `UnboundLocalError`. This also affected `Pattern.findall` and `Pattern.finditer`
* Fixed: printing an indexed sum over a range with a step, e.g. `Sum(i, 1, 10, 2)`, no longer raises a `TypeError`
* Fixed: `TrivialSpace.basis_state` raised a `TypeError` instead of a `KeyError` for an unknown string label
* Fixed: `latex` prints the Hilbert space label of a `Bra` as a subscript with `show_hs_label='subscript'`, and encloses the label of a `BraKet` in braces with `tex_use_braket=True`
* Fixed: `convert_to_sympy_matrix` returned wrong matrices for `Jz`, `Jplus`, and `Jminus`
* Fixed: multiplying a scalar indexed sum with a scalar that contains the index symbol of the sum, e.g. `(2 * i) * Sum(i, 1, 2)(i)`, no longer captures the free index
* Fixed: the free symbols of a derivative evaluated at a plain number raised an `AttributeError`, or were missing in a sum or product, so that differentiating the sum could wrongly give zero
* Fixed: the function `substitute` works for lists and dictionaries (substituting only the values of a dictionary), instead of raising a `TypeError`
* Fixed: differentiating an `OperatorPlusMinusCC` raised an `AttributeError`
* Fixed: intersecting a `LocalSpace` with `FullSpace`, calling `FullSpace.isdisjoint`, and multiplying or commuting an operator with an operator on `FullSpace` raised an `AlgebraError`
* Fixed: removing a `ProductSpace` or `FullSpace` from one of its local factors gives `TrivialSpace`
* Fixed: `series_expand` of an operator applied to a state, and of a `KetBra`, returns exactly one coefficient per order
* Fixed: a `KetBra` with a `ZeroKet` simplifies to `ZeroOperator`
* Fixed: `series_expand` of indexed sums and of derivatives raised an exception, and lost the minus sign of an `OperatorPlusMinusCC`
* Fixed: `Jz`, `Jplus`, and `Jminus` acting on a state or a `LocalSigma` with a symbolic `SpinIndex` label. `Jz` gave a wrong eigenvalue, and the other products raised an exception
* Fixed: `BasisKet.next` and `BasisKet.prev` for states with a `SpinIndex` or `FockLabel` label
* Fixed: `SpinSpace.next_basis_label_or_index` raises a `TypeError` for an invalid type, instead of returning `None`
* Fixed: `convert_to_qutip` for `KetBra`, `Bra`, `OperatorTimesKet`, and `SuperOperatorTimesOperator`, and for product states in a larger `full_space`
* Fixed: `convert_to_sympy_matrix` raised an `AttributeError` for `Displace` and `Squeeze`
* Fixed: exceptions when creating indexed sums over products that contain a `KroneckerDelta` together with a numeric factor or a scalar expression such as a `BraKet`
* Fixed: the settings of `configure_printing` were not undone if `init_printing` had not been called before, if they included `reset=True`, or if they were invalid
* Fixed: the derivative and the series expansion of a derivative that is evaluated at a point depending on a symbol, e.g. `A(x, y).diff(x).evaluate_at({x: y**2})`, ignored that dependency, or were zero if the point contained `x` itself
* Fixed: the adjoint of the derivative of a state is a `Bra`, so that it can be multiplied with and added to other states. Previously, this raised an exception, as did the second-order series expansion of a `KetBra` or `BraKet` of states that depend on the expansion parameter
* Fixed: substituting a number for the index in a `SpinIndex` gives the label of the basis state if the `SpinSpace` has a custom `basis`, instead of raising a `ValueError`
* Fixed: substituting a number in a `BasisKet` or `LocalSigma` with a symbolic label gives zero for a state outside of the Hilbert space, for all types of labels. This makes it possible to call `doit` after applying `Jplus` or `Jminus` to an indexed sum over all states
* Fixed: products of `Create`, `Destroy`, or `Phase` with a `LocalSigma` that has a symbolic `FockIndex` or `FockLabel` no longer raise an exception
* Fixed: an indexed sum over a `KroneckerDelta` of the index and a number takes into account the range of the index, e.g. `Sum(i, 0, 2)(KroneckerDelta(i, 5))` is zero
* Fixed: an indexed sum over the product of a `KroneckerDelta` and the index itself, e.g. `Sum(i, 0, 2)(KroneckerDelta(i, 1) * i)`, raised an `AssertionError`
* Fixed: comparing two instances of `Matrix`, or a `Matrix` and a NumPy array, of different shapes is false, instead of broadcasting the elements or raising a `ValueError`
* Fixed: the function `substitute` works for mutable SymPy matrices and for NumPy arrays, instead of raising a `TypeError`
* Fixed: `7 // One` raised a `TypeError`, and subtracting a scalar from a `fractions.Fraction` with value zero had the wrong sign
* Fixed: the remainder of a scalar modulo `One` was always zero, e.g. for `ScalarValue(2.5) % One`. For a `ScalarExpression` such as a `BraKet`, `expr % 1` and `expr // 1` raise a `TypeError`, as for any other number
* Fixed: numbers in a sum of scalars are always combined, so that `(1 + braket) + 3` is equal to `braket + 4`, and `(1 + braket) - 1` simplifies to `braket`
* Fixed: `commutator` and `anti_commutator` with a scalar as the only argument, and `liouvillian` with a scalar Hamiltonian, raised an `AttributeError`
* Fixed: `SpinSpace` also rejects the wrong order of the labels "up" and "down", or "+" and "-", if the `basis` is a list
* Fixed: `ProductSpace.basis_state` raises an `IndexError` for a negative index, a `BasisNotSetError` for a label if a local factor has no basis, and a `TypeError` for an argument of the wrong type
* Fixed: `next_basis_label_or_index` raises an `IndexError` if the given index is outside of the Hilbert space
* Fixed: `TensorKet.create()` and `KetPlus.create()` without operands return the neutral element, and `TensorKet.factor_for_space` works if none or all of the factors overlap with the given space, instead of raising a `RecursionError`
* Fixed: `Bra(ZeroKet).is_zero` is true, and the derivative of a constant bra, its product with `Zero`, and its zeroth power are bras instead of kets
* Fixed: the derivative and the series expansion of a `PseudoInverse` or `NullSpaceProjector` treated these operations as linear. The result now contains an unevaluated `OperatorDerivative`
* Fixed: `series_expand` of an `OperatorPlusMinusCC` for a parameter that was declared as imaginary, or for a real parameter and an expansion point that is not known to be real, and `ZeroOperator` instead of `0 + c.c.` for coefficients that are zero
* Fixed: `rewrite_with_operator_pm_cc` finds all pairs of terms in a sum, not only neighboring ones, and rewrites `c * A - conjugate(c) * A.dag()`
* Fixed: a `Pattern` with more than one wildcard that matches multiple arguments raises a `ValueError`, instead of ignoring the first wildcard
* Fixed: the adjoint of an `OperatorSymbol` or `SuperOperatorSymbol` with arguments is printed with the arguments, e.g. `C^(0)H(x)`
* Fixed: `latex` returned invalid code for operator symbols with a name that ends in digits, such as `A1`, which is now printed as `\hat{A}_{1}`
* Fixed: `latex` returned invalid code for operator symbols with names such as `hbar`, `aleph`, or `varpi`, and for the name `OMICRON`
* Fixed: `unicode` raised a `KeyError` for names that differ from a known symbol only in their capitalization, such as `ALPHA` or `Up`
* Fixed: in IPython and Jupyter, `configure_printing` also undoes the display formatters that SymPy registers
* Fixed: substituting both the index and the Hilbert space in a `FockLabel` gives the label in the new Hilbert space
* Fixed: a `FockLabel` that evaluates to a negative index raises an `IndexError`, instead of counting from the end of the basis
* Fixed: an `IntIndex`, `FockIndex`, or `FockLabel` that evaluates to a number that is not an integer raises a `ValueError`, instead of being truncated
* Fixed: `SpinBasisKet` supports a `SpinSpace` with a custom `basis`
* Fixed: adding to or subtracting from an indexed sum, e.g. `Sum(i, 0, 2)(A_i) + B`, no longer raises a `NotImplementedError`. This also fixes some nested sums over a `KroneckerDelta`
* Fixed: calling `doit` for an indexed sum without any terms, e.g. over an empty range, gives zero instead of raising an exception
* Fixed: `IndexOverRange` raises a `ValueError` for a `step` of zero
* Fixed: the printed form of an indexed sum shows a `step` of -1
* Fixed: `IndexOverFockSpace` no longer treats non-integer numbers as part of the range, in `piecewise_one` and for the `in` operator
* Fixed: `len` of an `IndexOverFockSpace` for a Hilbert space without a dimension raises a `TypeError` with a clear message
* Added: `convert_to_qutip` supports `CoherentStateKet`
* Fixed: `convert_to_qutip` for superoperators in a larger `full_space`, and for sums and products of superoperators that act on different Hilbert spaces
* Fixed: `convert_to_qutip` extends the objects from `mapping` to the `full_space`. Before, the sum of a mapped operator and an operator in another Hilbert space raised a `ValueError`
* Fixed: `convert_to_qutip` for the product of an operator or state on a product space that is in the `mapping` with another operator or state
* Fixed: renaming the index of an indexed sum in a product no longer results in a symbol that is already in use, which gave wrong results or a `ValueError`, e.g. for `(s * s) * i` with `s = Sum(i, 0, 2)(i)`
* Fixed: products with an indexed sum no longer capture a free index symbol in the other factor, e.g. in `Sum(i, 0, 2)(A(i)) * B(i)`
* Fixed: multiplying an indexed sum with a derivative that is evaluated at a point no longer raises a `TypeError`
* Changed: `convert_to_qutip` orders the basis states for `Jz`, `Jplus`, and `Jminus` from the lowest to the highest level, as for `BasisKet` and `LocalSigma`. Before, expressions that combine them were converted to wrong matrices. The matrices of the spin operators have reversed rows and columns, and no longer match `qutip.jmat`
* Fixed: `convert_to_qutip` ignored the `mapping` for a sum of operators or states that is a factor in a product
* Fixed: `convert_to_qutip` raises a `ValueError` if the `mapping` gives an object with the wrong number of tensor factors for a factor in a product, instead of returning a result with the wrong dimensions
* Fixed: with `sig_as_ketbra=False`, the adjoint of a `LocalSigma` inside of a larger expression was printed with both exchanged labels and a dagger
* Fixed: `unicode` printed `psi` as the capital letter `Ψ`
* Fixed: `unicode` prints the names `lamda` and `Lamda` as Greek letters, like `latex`
* Fixed: `latex` returned undefined commands such as `\alphaA` for a `TensorKet` of basis states with single-letter labels
* Fixed: `unicode` draws the hat for operator symbols with a name that ends in digits, such as `A1`
* Fixed: applying a product of operators to a `TensorKet`, and the inner or outer product of two instances of `TensorKet`, no longer run forever if the Hilbert spaces don't match, but raise a `SpaceTooLargeError` or `UnequalSpaces` exception
* Fixed: `Displace` applied to the ground state or to a `CoherentStateKet` gives a `CoherentStateKet` also if the `LocalSpace` has a `basis` or `dimension`
* Fixed: `Phase` applied to a `BasisKet` raised a `TypeError` if the Hilbert space has a `basis` or `dimension`, or for a symbolic label
* Fixed: `ProductSpace.basis_state` finds states for which the label of a local factor contains a comma
* Fixed: the inner product of `TrivialKet` with itself is `One`, and the outer product is `IdentityOperator`
* Fixed: `TrivialSpace.basis_state` raises a `TypeError` for an argument that is neither an integer nor a string
* Fixed: `srepr` mixed up equal scalars of different types, e.g. `dimension=ScalarValue(3)` instead of `dimension=3`, and the printed form of a number such as `2 + 0j` depended on what was printed before
* Fixed: dividing a scalar, operator, or state by zero always raises a `ZeroDivisionError`, independently of the type of the zero. Previously, this could raise a `ValueError`, or return an infinite value or zero
* Fixed: `ScalarValue.create` raises a `ValueError` for all infinite or undefined values, including `float('nan')`, `sympy.nan`, and `-sympy.oo`
* Fixed: multiplying `One` or `Zero` with an unsupported object such as `None` or a string raises a `TypeError`, and `Zero` times a `Matrix` is a `Matrix`
* Fixed: arithmetic of a scalar with a `Matrix` or a NumPy array on the right, e.g. `ScalarValue(2) * M` for a `Matrix` `M`, is elementwise, instead of raising a `ValueError` or returning a scalar for a matrix of only ones or zeros
* Fixed: `SPre.create` and `SPost.create` of a scalar return a multiple of `IdentitySuperOperator`
* Changed: `commutator`, `anti_commutator`, `lindblad`, and `liouvillian` return simplified superoperators, e.g. `2 * SPre(A) - 2 * SPost(A)` for `commutator(2 * A)`, and zero for `commutator(IdentityOperator)`
* Fixed: `diff` and `series_expand` for `SPre` and `SPost`, and for expressions that contain them, such as `commutator(A)`, no longer raise a `TypeError`
* Fixed: `series_expand` for a superoperator applied to an operator ignored that the superoperator can depend on the parameter
* Fixed: `doit` with the `indices` argument no longer raises an `AttributeError` if the sum simplifies, e.g. to a number or by pulling out a factor
* Fixed: `doit` with `max_terms` no longer runs forever for a sum over an infinite range and an empty range
* Fixed: `series_expand` raises a `ValueError` for a power with a symbolic exponent, e.g. `x**n` about `x=0`, or a logarithmic singularity, instead of running forever or returning a wrong result
* Fixed: the difference of two equal indexed sums of scalars is zero
* Fixed: substituting a symbol that is also the index of an indexed sum no longer raises a `TypeError`, and no longer changes the sum. This also fixes `doit` for nested sums over the same symbol
* Fixed: an indexed sum no longer captures its index symbol in the result of a substitution, e.g. in `Sum(i, 0, 2)(A(i, j)).substitute({j: i})`
* Fixed: multiplying a sum of scalars with a superoperator, or with an operator or state that has a prefactor, no longer raises an exception
* Fixed: the `free_symbols` of an indexed sum include the symbols in the values of an `IndexOverList`, and nested sums where these values depend on the outer index are evaluated correctly
* Fixed: `CoherentStateKet.to_fock_representation` no longer captures an index symbol in the amplitude of the state
* Fixed: multiplying an indexed sum with 0 or 1 from the right is simplified
* Fixed: `substitute` applies all entries simultaneously also inside of SymPy expressions, so that e.g. `{x: y, y: x}` exchanges two symbols
* Fixed: equal sums could compare as unequal if they contained repeated terms, e.g. `B + 2*C + 2*B` and `3*B + 2*C`, or if one of them was the adjoint of a sum
* Fixed: the order of the terms in a sum could depend on the order in which they were added if they contained both numbers and symbolic expressions
* Fixed: a sum could contain a nested sum if the coefficients of that sum added up to 1, e.g. in `OperatorPlus.create(x * (A + B), (1 - x) * (A + B), C)`
* Fixed: substituting a symbol in a symbolic derivative confused the symbols of the derivative with other symbols, e.g. when replacing `y` with `x`, or `x` with a number, in `A(x, y).diff(x)`. The result is now the derivative evaluated at that point. This also fixes the series expansion of a derivative about a point that contains a symbol of the derivative
* Fixed: `OperatorDerivative.create` and its equivalents for states, superoperators, and scalars ignored `vals` if the derivative has an explicit form
* Changed: the `vals` of a derivative and the method `evaluate_at` accept any symbol that the operand depends on, not only the symbols of the derivative
* Fixed: a sum over a `KroneckerDelta` with a SymPy symbol that is not an `IdxSym`, e.g. `Sum(i, 0, 2)(KroneckerDelta(i, n) * A_i)`, remains unevaluated if resolving it would put the symbol in a label. It is resolved when a number is substituted for the symbol. Previously, the symbol became a fixed part of the label, or creating the sum raised an exception
* Changed: a `Matrix` is never equal to a single element, such as a number or an operator. Previously, all elements were compared, so that a matrix in which every element is 1 was equal to the number 1
* Fixed: comparing a `Matrix` with a list is true only for a nested list of the same shape with equal elements, instead of broadcasting the list or raising a `ValueError`. A `Matrix` is no longer equal to a nested tuple or a `sympy.Array`, which have a different hash
* Fixed: `expand` multiplies out powers of sums of scalars, such as `(a + b)**2`
* Fixed: the negative of a scalar expression is printed as `-a` instead of `-1 * a`, and a coefficient that is a sum of scalars is printed in parentheses
* Fixed: `convert_to_qutip` converts scalars, including a `BraKet`, to their value times the identity in `full_space`, and evaluates a `BraKet` in the coefficient of an operator, state, or superoperator, or in the amplitude of, e.g., `Displace`
* Changed: the `mapping` of `convert_to_qutip` can contain numbers for scalars and for SymPy symbols
* Fixed: `convert_to_qutip` converts indexed sums of operators and states
* Fixed: `TrivialSpace` is disjoint from every Hilbert space, including `FullSpace` and spaces with a symbolic label, so that operators in `TrivialSpace` commute with all other operators
* Fixed: products of operators or superoperators no longer exchange factors that do not commute, which gave wrong results for factors in overlapping product spaces, in `FullSpace`, or in spaces with a symbolic label, and for superoperator symbols multiplied with `SPre` and `SPost`
* Fixed: the order of the factors in a product of operators no longer depends on how the product was grouped, including when some of the factors cancel
* Changed: in a product of superoperators, `SPost` goes after any other superoperator that it commutes with
* Changed: a custom `order_key` for products in which only some factors commute must define a method `commutes_with`
* Fixed: partial traces preserve the order of operators that do not commute. For `A` in `h1 * h3` and `B` in `h3`, the trace of `A * B` over `h1` is the trace of `A` times `B`, not `B` times the trace of `A`. Operators are also no longer permuted cyclically in a partial trace if they do not commute on the remaining space
* Fixed: the partial trace of an operator in a Hilbert space with a symbolic label is not evaluated until the label has a value, instead of assuming that the label is different from that of the traced space
* Fixed: a product of non-commuting operators applied to a `TensorKet` could incorrectly give zero, or lose some of the operators
* Fixed: the two products returned by `factor_for_space` always multiply to the original product, also for operators that do not commute
* Fixed: a product of superoperators is `ZeroSuperOperator` if some of its factors multiply to zero
* Changed: the derivative with respect to a symbol `z` that is not known to be real is defined for a real change of `z`, as in `series_expand`. Thus, the derivatives of `conjugate(z)` and `re(z)` are 1, and that of `im(z)` is 0, instead of an unevaluated `Derivative(conjugate(z), z)`, and the derivative always commutes with the adjoint
* Changed: `diff` raises a `ValueError` for anything that is not a symbol, such as `conjugate(z)`, and for a function such as `f(x)` that the expression depends on. Previously, the result was zero. This also applies to the derivative of an indexed sum over the elements of an `IndexedBase` with respect to one of these elements, which requires calling `doit` first
* Fixed: for a symbol that was declared as imaginary, the derivative and the series expansion of a `Bra`, and the adjoint of a symbolic derivative, had the wrong sign
* Fixed: the derivative and the series expansion of a `CoherentStateKet` are correct for an amplitude with a phase that depends on the symbol
* Fixed: applying a product of operators to a local state no longer raises a `RecursionError`, e.g. for `Create` applied twice to a `CoherentStateKet`. Higher derivatives and series expansions of coherent states now work
* Fixed: any superoperator applied to `ZeroOperator` is simplified to `ZeroOperator`
* Changed: the product of an operator and a ket remains unevaluated if it depends on the value of a symbolic Hilbert space label whether the operator acts on the ket. Previously, this raised a `SpaceTooLargeError`
* Fixed: products with a `TensorKet` that has factors in both `TrivialSpace` and `FullSpace` no longer raise an `AlgebraError`
* Fixed: the partial trace of an operator in `FullSpace` can be added to and multiplied with other operators
* Changed: a factor of -1 is distributed over sums of scalars, states, and superoperators, as for operators. Thus, `P - P` is zero for any sum `P`, and `(a + b) - a` is `b`. In return, comparisons such as `(-P) * Q == -(P * Q)` and `2 * P - P == P` require calling `expand` first
* Fixed: the square root of a square, and other nested powers of scalars, are no longer simplified if this is wrong for negative or complex values. For a `BraKet` `p`, `sqrt(p**2)` is no longer `p`
* Fixed: products of scalars with powers have a unique form that does not depend on the order of the multiplications, e.g. `p * (p * q) == p**2 * q`
* Fixed: a power of a scalar is evaluated if its base becomes zero or one in a substitution
* Fixed: the derivative of a power such as `p**z` with respect to a symbol in the exponent was zero. It is now an unevaluated derivative
* Fixed: the series expansion of negative, fractional, and symbolic powers of a scalar
* Fixed: infinite recursion when multiplying a `ScalarDerivative` with itself
* Fixed: powers of scalars are printed in mathematical notation by `ascii`, `unicode`, and `latex`
* Fixed: the series expansion of SymPy scalars with floating point exponents such as `x**2.0` or `(1 + x)**2.0`
* Fixed: the series expansion of scalars with `Abs`, `sign`, and similar functions was wrong at a kink or discontinuity, and did not terminate for a negative or symbolic expansion point
* Changed: `series_expand` raises a `ValueError` if the expansions on the two sides of the expansion point are different, e.g. for `Abs(x)` about zero
* Fixed: negative powers of zero, and the division of a `Matrix` by zero, always raise a `ZeroDivisionError`
* Fixed: any scalar, such as a `BraKet`, can be substituted for a symbol in a SymPy expression. This raises a `ValueError` if the result is not defined, e.g. for `exp(x)`
* Fixed: products of `Displace` or `Phase` with an argument that contains a `BraKet` raised a `SympifyError`. They now remain unevaluated
* Fixed: the `free_symbols` of an evaluated derivative include any `sympy.Dummy` of the user
* Fixed: substituting a compound SymPy expression in a derivative with a value that contains a symbol of the derivative
* Fixed: derivatives and series expansions take into account symbols in the values of an `IndexOverList`
* Changed: writing out an indexed sum raises a `ValueError` if an unknown value would become part of a label
* Fixed: `IndexOverFockSpace` applies substitutions to the label of its Hilbert space, and includes its symbols in `free_symbols`
* Fixed: equal `LocalSpace` instances are always printed in the same way by `srepr`
* Fixed: `RecursionError` in `latex` for an `IdxSym` that is a scalar or an argument
* Removed: the undocumented `imaginary_unit_latex` setting of the LaTeX printer. Use `imaginary_unit` instead
* Fixed: `TypeError` when printing the adjoint of states and operators that contain, e.g., the `IdentityOperator` or a superoperator applied to an operator, and when printing sums with the derivative of a superoperator
* Fixed: the adjoint of a product of operators applied to a state is printed with the factors in the reversed order
* Fixed: `simplify_scalar` for a `BasisKet` in a Hilbert space without a basis, and derivatives of products with such a state
* Fixed: `convert_to_qutip` supports the `ZeroKet`
* Fixed: powers of a number or symbol with a scalar expression such as a `BraKet` as the exponent
* Fixed: `sqrt` of a negative `float`
* Fixed: `OperatorPlusMinusCC.create` returns the `ZeroOperator` for a zero operand
* Changed: the adjoint of a superoperator is the Hilbert-Schmidt adjoint, defined by `Tr(M^† L(N)) = Tr(L^†(M)^† N)`. Thus, `SPre(X).dag()` is now `SPre(X.dag())` instead of `SPost(X)`, and `SPost(X).dag()` is `SPost(X.dag())` instead of `SPre(X)`. The result is consistent with the complex conjugation of scalar coefficients, and with the adjoint in QuTiP. The previous definition without complex conjugation, `Tr(M L(N)) = Tr(L^*(M) N)`, can be obtained as `L^*(M) = (L.dag() * M.dag()).dag()`. Both are the same for any Liouvillian with a Hermitian Hamiltonian
* Fixed: `convert_to_qutip` for the adjoint of a `SuperOperatorSymbol` in the `mapping`
* Changed: creating a `CoherentStateKet` in a `SpinSpace` raises a `TypeError`, because it is defined in terms of Fock states. Previously, the state could be created, but failed later with an unrelated error, e.g. when multiplying it with `Displace`
* Fixed: the result of a calculation no longer depends on earlier calculations with equal numbers of a different type. For example, `(3 * A) / 2` had the coefficient `1.5` instead of `3/2` if `3.0 * A` was calculated before
* Fixed: the printed form of an expression no longer depends on whether an equal expression with a different type of number was printed before, e.g. `(3+0j) * A` and `3 * A`
* Fixed: higher derivatives are zero if a lower derivative no longer depends on the symbol. Previously, the second derivative of `x * A` with respect to `x` could be a symbolic derivative of `A`
* Fixed: the derivative with respect to an element of an `IndexedBase` takes into account any other element in the expression that may be the same, with a `KroneckerDelta` of the indices, instead of being zero
* Fixed: `series_expand` in an element of an `IndexedBase` raises a `ValueError` if the expression depends on another element that may be the same, or contains an indexed sum over the elements, instead of ignoring it
* Fixed: the derivative of a scalar that depends on an element of an `IndexedBase` with respect to the index raises a `ValueError` that explains the problem, instead of "Invalid value nan"
* Changed: an index of a sum can no longer take a value that is known to contradict its assumptions, such as `1j` or `1/2` for the default `IdxSym`, which is an integer. This gave wrong results, e.g. for the adjoint, and now raises an `IndexValueError` (a `ValueError`). Declare the index as `IdxSym('i', integer=None)` for such values
* Fixed: writing out a sum only for some of its indices, with `doit(indices=...)`, no longer confuses a remaining index with the same symbol in the values of an `IndexOverList`
* Fixed: a string in the `indices` argument of `doit` selects an index by its name, also if the index was declared with other assumptions, e.g. `IdxSym('i', integer=None)`. Prime marks are part of the name
* Fixed: a sum over a `KroneckerDelta` that is zero for every value of the index, such as `Sum(i, 0, 2)(KroneckerDelta(3*i, 1))`, is zero instead of raising an `AssertionError`
* Changed: `ScalarValue` converts a `numpy` number to the equal Python number, and comparing a scalar with a `numpy` number returns a `bool`
* Fixed: powers and roots with `numpy` numbers, such as the root of a negative `numpy.float64` or a negative power of a `numpy.int64`, no longer raise a `ValueError`
* Fixed: a large `numpy.int64` in a scalar no longer overflows
* Fixed: `doit` no longer raises a `RecursionError` for `numpy` numbers, and two equal scalars with `numpy` numbers are no longer also unequal (`!=`)
* Fixed: the order of summands no longer depends on whether a complex coefficient is a `numpy.complex128`, and there is no `ComplexWarning` when printing
* Fixed: any expression can be copied with `copy.deepcopy` and pickled, and has the correct hash when unpickled in another process
* Fixed: copying an `IdxSym` keeps its prime marks
* Fixed: a power with a floating point exponent that has an integer value, such as `A**3.0`, is the same as `A**3` for operators, superoperators, and indexed sums of scalars, instead of raising a `TypeError`
* Fixed: a product that contains a power of an indexed sum of scalars with a symbolic integer exponent, such as `2 * s**n`, no longer raises a `TypeError`
* Fixed: `CoherentStateKet.to_fock_representation` works for any scalar as the amplitude, such as a `BraKet`, instead of raising a `SympifyError`
* Fixed: the order of an `IdxSym` and the same symbol with prime marks in SymPy expressions is well-defined: `i` comes before `i'`. Previously, the order of terms in the output could change each time Python was started
* Fixed: `convert_to_sympy_matrix` converts scalars, indexed sums, and operators with an indexed sum in a coefficient or amplitude, and raises a `ValueError` that gives the reason for a scalar that contains a `BraKet`
* Fixed: `convert_to_qutip` converts the `TrivialKet` to the identity in the `full_space`
* Fixed: `convert_to_qutip` converts the adjoint of a derivative that is in the `mapping`, and the exception for any other derivative refers to the `mapping`
* Fixed: `convert_to_qutip` converts a product with an indexed sum of multiples of the `IdentityOperator`, instead of raising an `AssertionError`
* Changed: `convert_to_sympy_matrix` evaluates `Displace` and `Squeeze` numerically for a floating point amplitude, which is much faster in larger Hilbert spaces, and keeps the precision of the amplitude
* Changed: substituting a `BraKet` or similar scalar for `x` in `exp(x)` results in a `ScalarPower` with the base `E`, instead of raising a `ValueError`
* Fixed: substituting a `BraKet` or similar scalar for a symbol no longer raises a `SympifyError` if the expression contains a symbolic label such as `FockIndex(i)`. If the symbol occurs in the label, this raises a `ValueError`
* Fixed: an integer power of an indexed sum of scalars that results from a substitution, e.g. `(s**m).substitute({m: 2})`, is equal to `s**2`
* Fixed: the series expansion of a scalar about a product, sum, power, derivative, or indexed sum of `BraKet` instances, such as `2 * braket`, no longer raises a `SympifyError`
* Fixed: infinite or undefined numbers in a power with a `BraKet` or similar scalar, and a division by `nan`, always raise a `ValueError`
* Fixed: an operation with a `numpy` array on the left and a `Matrix` on the right, e.g. `array + matrix`, results in a `Matrix`, and `array == matrix` is a single `bool`, as for the opposite order. Before, each element of the array was combined with the entire matrix
* Fixed: creating a `TensorKet` or any other expression in a product space, and `ProductSpace.basis_state`, no longer take time and memory proportional to the dimension of the space
* Fixed: substituting an index in an `IntIndex`, `FockIndex`, `FockLabel`, or `SpinIndex` with a symbol that is not an `IdxSym`, or with an imaginary or infinite value, raises a `ValueError` that gives the reason, instead of a `TypeError`

## [v0.2.0] - 2020-12-30

* Initial alpha release

## v0.1.0 - 2018-12-06

* Placeholder release

[Unreleased]: https://github.com/QAlgebra/qalgebra/compare/v0.2.0..HEAD
[v0.2.0]: https://github.com/QAlgebra/qalgebra/releases/tag/v0.2.0
