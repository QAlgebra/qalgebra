(symbolic_algebra)=

# Symbolic Algebra

This page describes how QAlgebra represents the objects of quantum mechanics symbolically, and how expressions are created, simplified, and transformed. The examples assume an interactive session that was initialized with

```python
from qalgebra import *

init_printing(repr_format='unicode')
```

(abstract_algebra)=

## Expressions and Operations

QAlgebra includes an extensible symbolic algebra system for quantum mechanics. Its foundations are the {class}`.Expression` class and its subclass {class}`.Operation`.

A general algebraic expression has a tree structure. The branches of the tree are operations; their children are the operands. The leaves of the tree are scalars or "atomic" expressions, where "atomic" means *not* an object of type {class}`.Operation` (e.g., a symbol).

For example, the {class}`.KetPlus` operation defines the sum of Hilbert space vectors, represented as

```text
KetPlus(psi1, psi2, ..., psiN)
```

All operations follow the pattern

```text
Head(op1, op2, ..., opN)
```

where `Head` is a subclass of {class}`.Operation` and `op1` ... `opN` are the operands, which may be other operations, scalars, or atomic {class}`.Expression` objects.

All expressions (including operations) can have associated *arguments*. For example, {class}`.KetSymbol` takes `label` as an argument, and the Hilbert space displacement operator {class}`.Displace` takes a displacement amplitude as an argument. To avoid confusion between operands and arguments, operations are required to take their operands as positional arguments, and any additional arguments as keyword arguments.

Expressions should generally not be instantiated directly, but through their {meth}`.Expression.create` method, which applies simplifications. This is true both for operations and for atomic expressions. For example, calling the `create` method of {class}`.Displace` with a displacement amplitude of zero results in an {obj}`.IdentityOperator`. Unlike direct instantiation, the `create` method of a class may or may not return an instance of the same class. For operations, the `create` method handles the application of algebraic rules such as associativity (translating, e.g., `KetPlus(psi1, KetPlus(psi2, psi3))` into `KetPlus(psi1, psi2, psi3)`).

Many operations are associated with infix operators. For example, a {class}`.KetPlus` instance is created if two instances of {class}`.KetSymbol` are added with `+`. In this case, the `create` method is used automatically.

Expressions and operations are immutable: any change to the expression tree (e.g., an algebraic simplification) generates a new expression.

### Defining `Operation` subclasses

When extending an algebra with new operations, it is essential to define the expression rewriting ("simplification") rules that govern how new expressions are instantiated. To this end, an {class}`.Expression` subclass defines a `simplifications` class attribute, which is a list of callables. Each of these callables takes three parameters: the class, the list `args` of positional arguments given to {meth}`.Expression.create`, and the dictionary `kwargs` of keyword arguments given to {meth}`.Expression.create`. It returns either a tuple of new `args` and `kwargs` (which are then handed to the next callable), or an {class}`.Expression` (which is directly returned as the result of the call to {meth}`.Expression.create`).

The module `qalgebra.core.algebraic_properties` provides callables such as `assoc`, `idem`, `orderby`, and `filter_neutral`, which handle common algebraic properties such as associativity or commutativity. The `match_replace` and `match_replace_binary` callables are central to any more advanced simplification through pattern matching. They apply the rules in the `_rules` and `_binary_rules` class attributes, respectively, of the {class}`.Expression` subclass. Each of these attributes is a dictionary that maps the name of a rule to a tuple of a {class}`.Pattern` and a replacement callable. While `match_replace` matches a pattern against all arguments at once, `match_replace_binary` matches it against pairs of neighboring operands.

The rules can be extended or modified with {meth}`.Expression.add_rule` and {meth}`.Expression.del_rules`. Inside the {func}`.temporary_rules` context manager, such modifications of the given classes are temporary.

### Pattern matching

The application of patterns is central to symbolic algebra. Patterns are defined and applied using the classes and helper routines in the {mod}`qalgebra.pattern_matching` module.

There are two main places where pattern matching comes up:

* automatically, through the `match_replace` and `match_replace_binary` simplifications applied inside of {meth}`.Expression.create`
* manually, through {meth}`.Expression.apply_rule` and {meth}`.Expression.apply_rules`

Inside `match_replace` and `match_replace_binary`, patterns are matched against expressions that are not yet instantiated (internally represented by the class `ProtoExpr`). Therefore, the patterns in the `_rules` and `_binary_rules` class attributes are always constructed using the {func}`.pattern_head` helper function. In contrast, patterns for {meth}`.Expression.apply_rules` are usually created through the {func}`.pattern` helper function. The {func}`.wc` function is used to associate the arguments of an expression with wildcard names.

### Algebraic Manipulations

QAlgebra automatically applies a large number of rules and simplifications if expressions are instantiated through the {meth}`.Expression.create` method. It also puts significant value on manually manipulating algebraic expressions. This is one of the design considerations that separates it from the [SymPy][] package: the rule-based transformations are both explicit and optional, which makes it possible to instantiate expressions exactly in the desired form, and to apply specific manipulations. Unlike in SymPy, the (LaTeX) form of an expression directly reflects the structure of the expression, and the user can influence the ordering of terms (e.g., through the `order_index` of a {class}`.LocalSpace`). Thus, a [Jupyter notebook][] can document a symbolic derivation in the exact form in which one would write that derivation out by hand.

Common manipulations and symbolic algorithms are available as methods of {class}`.Expression` and its subclasses, and in {mod}`qalgebra.toolbox`.

[SymPy]: https://www.sympy.org/
[Jupyter notebook]: https://jupyter.org

(hilbert_space_algebra)=

## Hilbert Space Algebra

The {mod}`qalgebra.core.hilbert_space_algebra` module defines a simple algebra of finite-dimensional or countably infinite-dimensional Hilbert spaces.

```{inheritance-diagram} qalgebra.core.hilbert_space_algebra
:parts: 1
```

Local (primitive) degrees of freedom, e.g., a single multi-level atom or a cavity mode, are described by a {class}`.LocalSpace`. It requires a label, and may define a basis through the `basis` or `dimension` arguments. The {class}`.LocalSpace` may also define custom identifiers for operators acting on that space (subclasses of {class}`.LocalOperator`):

```python
>>> a = Destroy(hs=1)
>>> ascii(a)
'a^(1)'
>>> hs1_custom = LocalSpace(1, local_identifiers={'Destroy': 'b'})
>>> b = Destroy(hs=hs1_custom)
>>> ascii(b)
'b^(1)'

```

Instances of {class}`.LocalSpace` combine via a product into composite tensor product spaces, which are instances of {class}`.ProductSpace`.

Furthermore,

* the {obj}`.TrivialSpace` represents a *trivial*[^trivial] Hilbert space $\mathcal{H}_0 \simeq \mathbb{C}$, and
* the {obj}`.FullSpace` represents a Hilbert space that includes all possible degrees of freedom.

[^trivial]: *Trivial* in the sense that all states in $\mathcal{H}_0 \simeq \mathbb{C}$ are multiples of each other and thus equivalent.

Expressions in the operator, state, and super-operator algebras (discussed below) are all associated with a Hilbert space. If an expression is intended to be fed into a numerical simulation, all of its associated Hilbert spaces must have a known dimension. Since all expressions are immutable, either define all the {class}`.LocalSpace` instances that they depend on with `basis` or `dimension` arguments first, or later generate new expressions with updated Hilbert spaces through the {func}`.substitute` routine.

(operator_algebra)=

## Operator Algebra

The {mod}`qalgebra.core.operator_algebra` module implements an algebra of Hilbert space operators.

```{inheritance-diagram} qalgebra.core.operator_algebra
:parts: 1
```

Operator expressions are constructed from sums ({class}`.OperatorPlus`) and products ({class}`.OperatorTimes`) of some basic elements, most importantly *local* operators (subclasses of {class}`.LocalOperator`). These include some very common symbolic operators on a local Hilbert space $s$:

* harmonic oscillator mode operators $\Op{a}_s$ and $\Op{a}_s^\dagger$: {class}`.Destroy` and {class}`.Create`
* $\sigma$-switching operators $\Op{\sigma}_{jk}^{s} := \ket{j}_s \bra{k}_s$: {class}`.LocalSigma`
* coherent displacement operators $\Op{D}_s(\alpha) := \exp\left(\alpha \Op{a}_s^\dagger - \alpha^* \Op{a}_s\right)$: {class}`.Displace`
* phase operators $\Op{P}_s(\phi) := \exp\left(i \phi \Op{a}_s^\dagger \Op{a}_s\right)$: {class}`.Phase`
* squeezing operators $\Op{S}_s(\eta) := \exp\left[\frac{1}{2}\left(\eta \left(\Op{a}_s^\dagger\right)^2 - \eta^* \Op{a}_s^2\right)\right]$: {class}`.Squeeze`

Furthermore, there are symbolic representations for constants and symbols:

* the {obj}`.IdentityOperator`
* the {obj}`.ZeroOperator`
* an arbitrary {class}`.OperatorSymbol`

A number of algebraic operations act on a single operator as their only operand:

* the Hilbert space {class}`.Adjoint` $\Op{X}^\dagger$ of an operator $\Op{X}$
* the {class}`.PseudoInverse` $\Op{X}^+$, which satisfies $\Op{X} \Op{X}^+ \Op{X} = \Op{X}$ and $\Op{X}^+ \Op{X} \Op{X}^+ = \Op{X}^+$, as well as $(\Op{X}^+ \Op{X})^\dagger = \Op{X}^+ \Op{X}$ and $(\Op{X} \Op{X}^+)^\dagger = \Op{X} \Op{X}^+$
* the kernel projection operator ({class}`.NullSpaceProjector`) $\mathcal{P}_{\mathrm{Ker} \Op{X}}$, which satisfies both $\Op{X} \mathcal{P}_{\mathrm{Ker} \Op{X}} = 0$ and $\Op{X}^+ \Op{X} = 1 - \mathcal{P}_{\mathrm{Ker} \Op{X}}$
* the partial trace $\tr_s \Op{X}$ over the degrees of freedom of $s$: {class}`.OperatorTrace`

### Examples

Say we want to write a function that constructs a typical Jaynes-Cummings Hamiltonian

$$
\Op{H} = \Delta \Op{\sigma}^\dagger \Op{\sigma} + \Theta \Op{a}^\dagger \Op{a} + i g (\Op{\sigma} \Op{a}^\dagger - \Op{\sigma}^\dagger \Op{a}) + i \epsilon (\Op{a} - \Op{a}^\dagger)
$$

for a given set of numerical parameters:

```python
>>> from sympy import I
>>> def H_JC(Delta, Theta, epsilon, g):
...
...     # create Fock- and Atom local spaces
...     fock = LocalSpace('fock')
...     tls = LocalSpace('tls', basis=('e', 'g'))
...
...     # create representations of a and sigma
...     a = Destroy(hs=fock)
...     sigma = LocalSigma('g', 'e', hs=tls)
...
...     H = (Delta * sigma.dag() * sigma                    # detuning from atomic resonance
...         + Theta * a.dag() * a                           # detuning from cavity resonance
...         + I * g * (sigma * a.dag() - sigma.dag() * a)   # atom-mode coupling, I = sqrt(-1)
...         + I * epsilon * (a - a.dag()))                  # external driving amplitude
...     return H

```

The labels of the two Hilbert spaces are fixed here. To construct an overall model that features multiple Jaynes-Cummings-type subsystems, the function could take these labels as additional arguments.

Since operators can have symbolic [SymPy][] expressions as scalar prefactors, the same function also instantiates a Jaynes-Cummings Hamiltonian with symbolic parameters:

```python
>>> Delta, Theta, epsilon, g = symbols('Delta, Theta, epsilon, g', real=True)
>>> H = H_JC(Delta, Theta, epsilon, g)
>>> H
ⅈ ε (-â^(fock)† + â⁽ᶠᵒᶜᵏ⁾) + Θ â^(fock)† â⁽ᶠᵒᶜᵏ⁾ + ⅈ g (â^(fock)† |g⟩⟨e|⁽ᵗˡˢ⁾ - â⁽ᶠᵒᶜᵏ⁾ |e⟩⟨g|⁽ᵗˡˢ⁾) + Δ |e⟩⟨e|⁽ᵗˡˢ⁾

>>> H.space
ℌ_fock ⊗ ℌ_tls

```

Products of commuting operators are automatically rearranged such that the operators are ordered according to their Hilbert space:

```python
>>> Create(hs=2) * Create(hs=1)
â^(1)† â^(2)†

```

There are quite a few built-in replacement rules. For example, products of mode operators are normally ordered:

```python
>>> Destroy(hs=1) * Create(hs=1)
𝟙 + â^(1)† â⁽¹⁾

```

For higher powers, use the {meth}`.QuantumExpression.expand` method:

```python
>>> (Destroy(hs=1) * Destroy(hs=1) * Destroy(hs=1) * Create(hs=1) * Create(hs=1) * Create(hs=1)).expand()
6 + â^(1)† â^(1)† â^(1)† â⁽¹⁾ â⁽¹⁾ â⁽¹⁾ + 9 â^(1)† â^(1)† â⁽¹⁾ â⁽¹⁾ + 18 â^(1)† â⁽¹⁾

```

(state_algebra)=

## State (Ket-) Algebra

The {mod}`qalgebra.core.state_algebra` module implements an algebra of Hilbert space states.

```{inheritance-diagram} qalgebra.core.state_algebra
:parts: 1
```

By default, we represent states $\psi$ as ket vectors $\psi \to \ket{\psi}$. However, any state can also be represented in its adjoint bra form, since those representations are dual:

$$
\psi \leftrightarrow \ket{\psi} \leftrightarrow \bra{\psi}
$$

States can be added to states of the same Hilbert space. They can be multiplied by

* scalars, which yields a rescaled state within the original space ({class}`.ScalarTimesKet`);
* operators that act on some of the degrees of freedom of the state (but none that are not part of the state's Hilbert space), which results in an {class}`.OperatorTimesKet`; and
* other states that have a Hilbert space corresponding to a disjoint set of degrees of freedom, which results in a {class}`.TensorKet`.

Furthermore, a ket can multiply a {class}`.Bra` of the same space from the left to yield a {class}`.KetBra` operator. Conversely, a {class}`.Bra` can multiply a ket from the left to create an inner product ({class}`.BraKet`). Only full inner products are supported, i.e., the ket and the {class}`.Bra` need to have the same space.

There are also the following symbolic states:

* an arbitrary {class}`.KetSymbol`
* the {obj}`.TrivialKet`, which is the neutral element of the tensor product of states
* the {obj}`.ZeroKet`, which is the neutral element of the addition of states

(super_operator_algebra)=

## Super-Operator Algebra

The {mod}`qalgebra.core.super_operator_algebra` module implements a super-operator algebra. Super-operators act on Hilbert space operators, i.e., on elements of Liouville space (such as density matrices).

```{inheritance-diagram} qalgebra.core.super_operator_algebra
:parts: 1
```

The `space` property of a super-operator gives the Hilbert space of those operators on which the super-operator acts non-trivially.

The most basic way to construct super-operators is to lift "normal" operators to linear pre- and post-multiplication super-operators ({class}`.SPre` and {class}`.SPost`):

```python
>>> A, B, C = (OperatorSymbol(s, hs=FullSpace) for s in ("A", "B", "C"))
>>> SPre(A) * B
Â⁽ᵗᵒᵗᵃˡ⁾ B̂⁽ᵗᵒᵗᵃˡ⁾
>>> SPost(C) * B
B̂⁽ᵗᵒᵗᵃˡ⁾ Ĉ⁽ᵗᵒᵗᵃˡ⁾
>>> (SPre(A) * SPost(C)) * B
Â⁽ᵗᵒᵗᵃˡ⁾ B̂⁽ᵗᵒᵗᵃˡ⁾ Ĉ⁽ᵗᵒᵗᵃˡ⁾
>>> (SPre(A) - SPost(A)) * B        # Linear super-operator associated with A that maps B --> [A,B]
Â⁽ᵗᵒᵗᵃˡ⁾ B̂⁽ᵗᵒᵗᵃˡ⁾ - B̂⁽ᵗᵒᵗᵃˡ⁾ Â⁽ᵗᵒᵗᵃˡ⁾

```

The neutral elements of super-operator addition and multiplication are {obj}`.ZeroSuperOperator` and {obj}`.IdentitySuperOperator`, respectively.

Super-operators can be added with the infix `+` operator and multiplied with the infix `*` operator. They can also be added to or multiplied by scalars. In a sum, the scalar is implicitly multiplied by the {obj}`.IdentitySuperOperator`.

A super-operator is applied to an operator by multiplying the operator with the super-operator from the left:

```python
>>> S = SuperOperatorSymbol("S", hs=FullSpace)
>>> A = OperatorSymbol("A", hs=FullSpace)
>>> S * A
S⁽ᵗᵒᵗᵃˡ⁾[Â⁽ᵗᵒᵗᵃˡ⁾]
>>> isinstance(S*A, Operator)
True

```

The result is an operator.

The adjoint $\mathcal{L}^\dagger$ of a super-operator $\mathcal{L}$ is defined by the Hilbert-Schmidt inner product ${\rm Tr}[M^\dagger N]$ of two operators, such that ${\rm Tr}[M^\dagger (\mathcal{L} N)] = {\rm Tr}[(\mathcal{L}^\dagger M)^\dagger N]$. Thus, it conjugates scalar coefficients, and the adjoint of a pre- or post-multiplication is the multiplication from the same side with the adjoint operator:

```python
>>> (2j * SPre(A)).dag()
-2j SPre(Â^(total)†)
>>> SPost(A).dag() == SPost(A.dag())
True

```

See {class}`.SuperAdjoint` for details, including the relation to the definition without complex conjugation, and {func}`.liouvillian` for the adjoint of a Liouvillian, which describes the Heisenberg picture.
