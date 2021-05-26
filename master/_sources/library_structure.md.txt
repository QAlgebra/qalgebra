(library_structure)=

# Library Structure

## Subpackage Organization

QAlgebra is organized into the subpackages and modules outlined below. Each subpackage may in turn contain several submodules.

Every package exports all public symbols from all of its subpackages and submodules in a "flat" API. Thus, a user can directly import from the top-level {mod}`qalgebra` package.

In order from high-level to low-level:

* {mod}`qalgebra`: the top-level package, which exposes all of the functionality
* {mod}`qalgebra.convert`: conversion of expressions to [QuTiP][] objects and [SymPy][] matrices
* {mod}`qalgebra.printing`: the {ref}`printing system <printing>`, with ASCII, Unicode, LaTeX, and tree representations of expressions
* {mod}`qalgebra.toolbox`: tools for manually manipulating algebraic expressions
* {mod}`qalgebra.library`: algebraic objects that extend the core algebra, such as Fock space operators, Pauli matrices, and spin operators
* {mod}`qalgebra.core`: the fundamental object hierarchies for the {ref}`algebras <symbolic_algebra>` of scalars, Hilbert spaces, states, operators, and super-operators
* {mod}`qalgebra.pattern_matching`: the pattern matching engine behind the algebraic rules
* {mod}`qalgebra.utils`: auxiliary utilities, mostly for internal use, as well as symbolic indices and labels

See also the full {ref}`modindex`.

[QuTiP]: https://qutip.org
[SymPy]: https://www.sympy.org/

## Class Hierarchy

The following diagram shows the inheritance of the classes for algebraic objects, which are defined in {mod}`qalgebra.core` and {mod}`qalgebra.library` (this is best viewed by opening the SVG image in its own browser tab). Singleton objects such as the {obj}`.IdentityOperator` are not included.

```{inheritance-diagram} qalgebra.core.abstract_algebra qalgebra.core.abstract_quantum_algebra qalgebra.core.hilbert_space_algebra qalgebra.core.indexed_operations qalgebra.core.matrix_algebra qalgebra.core.operator_algebra qalgebra.core.scalar_algebra qalgebra.core.state_algebra qalgebra.core.super_operator_algebra qalgebra.library.fock_operators qalgebra.library.spin_algebra
:parts: 1
```

The symbolic indices, labels, and index ranges are defined in {mod}`qalgebra.utils.indices`:

```{inheritance-diagram} qalgebra.utils.indices
:parts: 1
:top-classes: sympy.core.symbol.Symbol
```

The exceptions are defined in {mod}`qalgebra.core.exceptions`:

```{inheritance-diagram} qalgebra.core.exceptions
:parts: 1
```
