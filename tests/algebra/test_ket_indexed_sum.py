from itertools import permutations

import pytest
import sympy
from sympy import I, Indexed, IndexedBase, symbols

from qalgebra import (
    BasisKet,
    Bra,
    BraKet,
    CoherentStateKet,
    Commutator,
    Create,
    FockIndex,
    IdxSym,
    IndexedSum,
    IndexOverFockSpace,
    IndexOverList,
    IndexOverRange,
    InfiniteSumError,
    KetBra,
    KetIndexedSum,
    KetPlus,
    KetSymbol,
    LocalSpace,
    OperatorIndexedSum,
    OperatorSymbol,
    ScalarIndexedSum,
    ScalarTimesKet,
    StrLabel,
    Sum,
    TensorKet,
    TrivialSpace,
    ZeroKet,
    ascii,
    configure_printing,
    latex,
    srepr,
    unicode,
)


def test_qubit_state():
    """Test  sum_i alpha_i |i> for TLS"""
    i = IdxSym('i')
    alpha = IndexedBase('alpha')
    alpha_i = alpha[i]
    hs_tls = LocalSpace('tls', basis=('g', 'e'))

    term = alpha_i * BasisKet(FockIndex(i), hs=hs_tls)

    expr1 = KetIndexedSum.create(term, ranges=IndexOverFockSpace(i, hs=hs_tls))

    expr2 = KetIndexedSum.create(term, ranges=IndexOverList(i, [0, 1]))

    expr3 = KetIndexedSum.create(
        term, ranges=IndexOverRange(i, start_from=0, to=1)
    )

    assert IndexOverFockSpace(i, hs=hs_tls) in expr1.kwargs['ranges']

    assert ascii(expr1) == "Sum_{i in H_tls} alpha_i * |i>^(tls)"
    assert unicode(expr1) == "∑_{i ∈ ℌ_tls} α_i |i⟩⁽ᵗˡˢ⁾"
    assert (
        srepr(expr1)
        == "KetIndexedSum(ScalarTimesKet(ScalarValue(Indexed(IndexedBase(Symbol('alpha')), IdxSym('i', integer=True))), BasisKet(FockIndex(IdxSym('i', integer=True)), hs=LocalSpace('tls', basis=('g', 'e')))), ranges=(IndexOverFockSpace(IdxSym('i', integer=True), LocalSpace('tls', basis=('g', 'e'))),))"
    )
    with configure_printing(tex_use_braket=True):
        assert (
            latex(expr1)
            == r'\sum_{i \in \mathcal{H}_{tls}} \alpha_{i} \Ket{i}^{(tls)}'
        )

    assert ascii(expr2) == 'Sum_{i in {0,1}} alpha_i * |i>^(tls)'
    assert unicode(expr2) == '∑_{i ∈ {0,1}} α_i |i⟩⁽ᵗˡˢ⁾'
    assert (
        srepr(expr2)
        == "KetIndexedSum(ScalarTimesKet(ScalarValue(Indexed(IndexedBase(Symbol('alpha')), IdxSym('i', integer=True))), BasisKet(FockIndex(IdxSym('i', integer=True)), hs=LocalSpace('tls', basis=('g', 'e')))), ranges=(IndexOverList(IdxSym('i', integer=True), (0, 1)),))"
    )
    with configure_printing(tex_use_braket=True):
        assert (
            latex(expr2) == r'\sum_{i \in \{0,1\}} \alpha_{i} \Ket{i}^{(tls)}'
        )

    assert ascii(expr3) == 'Sum_{i=0}^{1} alpha_i * |i>^(tls)'
    assert unicode(expr3) == '∑_{i=0}^{1} α_i |i⟩⁽ᵗˡˢ⁾'
    assert (
        srepr(expr3)
        == "KetIndexedSum(ScalarTimesKet(ScalarValue(Indexed(IndexedBase(Symbol('alpha')), IdxSym('i', integer=True))), BasisKet(FockIndex(IdxSym('i', integer=True)), hs=LocalSpace('tls', basis=('g', 'e')))), ranges=(IndexOverRange(IdxSym('i', integer=True), 0, 1),))"
    )
    with configure_printing(tex_use_braket=True):
        assert latex(expr3) == r'\sum_{i=0}^{1} \alpha_{i} \Ket{i}^{(tls)}'

    for expr in (expr1, expr2, expr3):
        assert expr.term.free_symbols == set([i, symbols('alpha'), alpha_i])
        assert expr.term.bound_symbols == set()
        assert expr.free_symbols == set([symbols('alpha'), alpha_i])
        assert expr.variables == [i]
        assert expr.bound_symbols == set([i])
        assert len(expr) == len(expr.ranges[0]) == 2
        assert 0 in expr.ranges[0]
        assert 1 in expr.ranges[0]
        assert expr.space == hs_tls
        assert len(expr.args) == 1
        assert len(expr.kwargs) == 1
        assert len(expr.operands) == 1
        assert expr.args[0] == term
        assert expr.term == term
        expr_expand = expr.doit().substitute(
            {alpha[0]: alpha['g'], alpha[1]: alpha['e']}
        )
        assert expr_expand == (
            alpha['g'] * BasisKet('g', hs=hs_tls)
            + alpha['e'] * BasisKet('e', hs=hs_tls)
        )
        assert (
            ascii(expr_expand) == 'alpha_e * |e>^(tls) + alpha_g * |g>^(tls)'
        )

    with pytest.raises(TypeError) as exc_info:
        KetIndexedSum.create(
            alpha_i * BasisKet(i, hs=hs_tls), IndexOverFockSpace(i, hs=hs_tls)
        )
    assert "label_or_index must be an instance of" in str(exc_info.value)


def test_qubit_state_bra():
    """Test  sum_i alpha_i <i| for TLS"""
    i = IdxSym('i')
    alpha = IndexedBase('alpha')
    alpha_i = alpha[i]
    hs_tls = LocalSpace('tls', basis=('g', 'e'))

    term = alpha_i * BasisKet(FockIndex(i), hs=hs_tls).dag()

    expr = KetIndexedSum.create(term, ranges=IndexOverFockSpace(i, hs=hs_tls))

    assert IndexOverFockSpace(i, hs=hs_tls) in expr.ket.kwargs['ranges']

    assert ascii(expr) == "Sum_{i in H_tls} alpha_i * <i|^(tls)"

    assert expr.ket.term.free_symbols == set([i, symbols('alpha'), alpha_i])
    assert expr.free_symbols == set([symbols('alpha'), alpha_i])
    assert expr.ket.variables == [i]
    assert expr.space == hs_tls
    assert len(expr.ket.args) == 1
    assert len(expr.ket.operands) == 1
    assert len(expr.ket.kwargs) == 1
    assert expr.ket.args[0] == term.ket
    assert expr.ket.term == term.ket
    assert len(expr.kwargs) == 0
    expr_expand = Bra.create(
        expr.ket.doit().substitute(
            {alpha[0]: alpha['g'], alpha[1]: alpha['e']}
        )
    )
    assert expr_expand == (
        alpha['g'] * BasisKet('g', hs=hs_tls).dag()
        + alpha['e'] * BasisKet('e', hs=hs_tls).dag()
    )
    assert ascii(expr_expand) == 'alpha_e * <e|^(tls) + alpha_g * <g|^(tls)'


def test_coherent_state():
    """Test fock representation of coherent state"""
    alpha = symbols('alpha')
    hs0 = LocalSpace(0)
    hs1 = LocalSpace(1, dimension=3)
    i = IdxSym('i')
    n = IdxSym('n')

    psi = CoherentStateKet(alpha, hs=hs0)
    psi_focksum_3 = psi.to_fock_representation(max_terms=3)
    assert len(psi_focksum_3.term) == 3
    for n_val in (0, 1, 2):
        assert n_val in psi_focksum_3.term.ranges[0]
    psi_focksum_inf = psi.to_fock_representation()
    with pytest.raises(InfiniteSumError):
        len(psi_focksum_inf.term)
    for n_val in (0, 1, 2, 3):
        assert n_val in psi_focksum_inf.term.ranges[0]

    assert psi_focksum_inf.term.term.free_symbols == set([n, symbols('alpha')])
    assert psi_focksum_inf.free_symbols == set([symbols('alpha')])
    assert psi_focksum_inf.term.variables == [n]

    assert psi_focksum_inf.substitute({n: i}).term.variables == [i]
    assert (
        psi_focksum_inf.substitute({hs0: hs1})
        == CoherentStateKet(alpha, hs=hs1).to_fock_representation()
    )

    assert (
        psi.to_fock_representation(index_symbol='i').substitute({i: n})
        == psi_focksum_inf
    )
    assert (
        psi.to_fock_representation(index_symbol=i).substitute({i: n})
        == psi_focksum_inf
    )

    assert psi_focksum_3.doit([IndexedSum]) == psi_focksum_inf.doit(
        [IndexedSum], max_terms=3
    )
    psi_expanded_3 = psi_focksum_3.doit([IndexedSum])
    assert psi_expanded_3 == (
        sympy.exp(-alpha * alpha.conjugate() / 2)
        * KetPlus(
            BasisKet(0, hs=LocalSpace(0)),
            ScalarTimesKet(alpha, BasisKet(1, hs=LocalSpace(0))),
            ScalarTimesKet(
                alpha**2 / sympy.sqrt(2), BasisKet(2, hs=LocalSpace(0))
            ),
        )
    )

    psi = CoherentStateKet(alpha, hs=hs1)
    assert psi.to_fock_representation().doit(
        [IndexedSum]
    ) == psi_expanded_3.substitute({hs0: hs1})


def test_two_hs_symbol_sum():
    """Test sum_{ij} a_{ij} Psi_{ij}"""
    i = IdxSym('i')
    j = IdxSym('j')
    a = IndexedBase('a')
    hs1 = LocalSpace('1', dimension=3)
    hs2 = LocalSpace('2', dimension=3)
    hs = hs1 * hs2
    Psi = IndexedBase('Psi')
    a_ij = a[i, j]
    Psi_ij = Psi[i, j]
    KetPsi_ij = KetSymbol(StrLabel(Psi_ij), hs=hs)
    term = a_ij * KetPsi_ij

    expr1 = KetIndexedSum(
        term,
        ranges=(IndexOverFockSpace(i, hs=hs1), IndexOverFockSpace(j, hs=hs2)),
    )

    expr2 = KetIndexedSum(
        term, ranges=(IndexOverRange(i, 0, 2), IndexOverRange(j, 0, 2))
    )

    assert expr1.term.free_symbols == set(
        [i, j, symbols('a'), symbols('Psi'), a_ij, Psi_ij]
    )
    assert expr1.free_symbols == set(
        [symbols('a'), symbols('Psi'), a_ij, Psi_ij]
    )
    assert expr1.variables == [i, j]

    assert (
        ascii(expr1) == 'Sum_{i in H_1} Sum_{j in H_2} a_ij * |Psi_ij>^(1*2)'
    )
    assert unicode(expr1) == '∑_{i ∈ ℌ₁} ∑_{j ∈ ℌ₂} a_ij |Ψ_ij⟩^(1⊗2)'
    assert (
        latex(expr1)
        == r'\sum_{i \in \mathcal{H}_{1}} \sum_{j \in \mathcal{H}_{2}} '
        r'a_{i j} \left\lvert \Psi_{i j} \right\rangle^{(1 \otimes 2)}'
    )

    assert ascii(expr2) == 'Sum_{i,j=0}^{2} a_ij * |Psi_ij>^(1*2)'
    assert unicode(expr2) == '∑_{i,j=0}^{2} a_ij |Ψ_ij⟩^(1⊗2)'
    assert (
        latex(expr2) == r'\sum_{i,j=0}^{2} a_{i j} '
        r'\left\lvert \Psi_{i j} \right\rangle^{(1 \otimes 2)}'
    )

    assert expr1.doit() == expr2.doit()
    assert expr1.doit() == KetPlus(
        a[0, 0] * KetSymbol('Psi_00', hs=hs),
        a[0, 1] * KetSymbol('Psi_01', hs=hs),
        a[0, 2] * KetSymbol('Psi_02', hs=hs),
        a[1, 0] * KetSymbol('Psi_10', hs=hs),
        a[1, 1] * KetSymbol('Psi_11', hs=hs),
        a[1, 2] * KetSymbol('Psi_12', hs=hs),
        a[2, 0] * KetSymbol('Psi_20', hs=hs),
        a[2, 1] * KetSymbol('Psi_21', hs=hs),
        a[2, 2] * KetSymbol('Psi_22', hs=hs),
    )


def test_print_sum_over_range_with_step():
    """Test that a range with a step is printed with its first two values"""
    i, j = symbols('i, j', cls=IdxSym)

    def ket(label):
        return BasisKet(FockIndex(label), hs=0)

    expr = Sum(i, 1, 10, 2)(ket(i))
    assert ascii(expr) == 'Sum_{i=1, 3, ...}^{10} |i>^(0)'
    assert unicode(expr) == '∑_{i=1, 3, …}^{10} |i⟩⁽⁰⁾'
    assert (
        latex(expr) == r'\sum_{i=1, 3, \dots}^{10} '
        r'\left\lvert i \right\rangle^{(0)}'
    )

    expr = Sum(i, 10, 1, -2)(ket(i))
    assert ascii(expr) == 'Sum_{i=10, 8, ...}^{1} |i>^(0)'

    expr = Sum(i, 3, 1, -1)(ket(i))
    assert ascii(expr) == 'Sum_{i=3, 2, ...}^{1} |i>^(0)'
    assert unicode(expr) == '∑_{i=3, 2, …}^{1} |i⟩⁽⁰⁾'

    expr = Sum(i, 1, 10, 2)(Sum(j, 1, 10, 3)(ket(i + j)))
    assert (
        ascii(expr)
        == 'Sum_{i=1, 3, ...}^{10} Sum_{j=1, 4, ...}^{10} |i + j>^(0)'
    )

    expr = Sum(i, 1, 10, 2)(Sum(j, 1, 10, 2)(ket(i + j)))
    assert ascii(expr) == 'Sum_{i,j=1, 3, ...}^{10} |i + j>^(0)'


def test_partial_expansion():
    """Test partially executing the sum (only for a subset of summation
    indices)"""
    i = IdxSym('i')
    j = IdxSym('j')
    k = IdxSym('k')
    hs = LocalSpace('0', dimension=2)
    Psi = IndexedBase('Psi')

    def r(index_symbol):
        return IndexOverFockSpace(index_symbol, hs=hs)

    psi_ijk = KetSymbol(StrLabel(Psi[i, j, k]), hs=hs)

    def psi(i_val, j_val, k_val):
        return psi_ijk.substitute({i: i_val, j: j_val, k: k_val})

    expr = KetIndexedSum(psi_ijk, ranges=(r(i), r(j), r(k)))

    expr_expanded = expr.doit(indices=[i])
    assert expr_expanded == KetIndexedSum(
        psi(0, j, k) + psi(1, j, k), ranges=(r(j), r(k))
    )

    expr_expanded = expr.doit(indices=[j])
    assert expr_expanded == KetIndexedSum(
        psi(i, 0, k) + psi(i, 1, k), ranges=(r(i), r(k))
    )

    assert expr.doit(indices=[j]) == expr.doit(indices=['j'])

    expr_expanded = expr.doit(indices=[i, j])
    assert expr_expanded == KetIndexedSum(
        psi(0, 0, k) + psi(1, 0, k) + psi(0, 1, k) + psi(1, 1, k), ranges=r(k)
    )

    assert expr.doit(indices=[i, j]) == expr.doit(indices=[j, i])

    assert expr.doit(indices=[i, j, k]) == expr.doit()

    with pytest.raises(ValueError):
        expr.doit(indices=[i], max_terms=10)


def test_make_disjunct_indices():
    i = IdxSym('i')
    j = IdxSym('j')
    k = IdxSym('k')

    def Psi(*args):
        return KetSymbol(StrLabel(Indexed(IndexedBase('Psi'), *args)), hs=0)

    def sum(term, *index_symbols):
        return KetIndexedSum(
            term, ranges=[IndexOverRange(i, 0, 2) for i in index_symbols]
        )

    with pytest.raises(ValueError):
        sum(Psi(i, j, j), i, j, j)

    expr = sum(Psi(i, j, k), i, j, k)
    others = [expr]
    expected = expr.substitute({i: i.prime, j: j.prime, k: k.prime})
    expr_primed = expr.make_disjunct_indices(*others)
    assert expr_primed == expected

    others = [sum(Psi(i), i), sum(Psi(j), j)]
    assert expr.make_disjunct_indices(*others) == expr.substitute(
        {i: i.prime, j: j.prime}
    )

    others = [sum(Psi(i), i), sum(Psi(i.prime), i.prime)]
    assert expr.make_disjunct_indices(*others) == expr.substitute(
        {i: i.prime.prime}
    )

    # avoid free symbols and other indices in the sum itself
    expr = sum(Psi(i, i.prime), i)
    assert expr.make_disjunct_indices(i) == sum(
        Psi(i.prime.prime, i.prime), i.prime.prime
    )
    expr = sum(Psi(i, i.prime, j), i, i.prime)
    assert expr.make_disjunct_indices(i) == sum(
        Psi(i.prime.prime, i.prime, j), i.prime.prime, i.prime
    )
    assert expr.make_disjunct_indices(j, k) == expr

    # avoid the indices of sums at a lower level
    i_prime = i.prime

    def comm(i):
        inner = Sum(i_prime, 0, 2)(OperatorSymbol('A', i_prime, hs=0))
        return Commutator.create(OperatorSymbol('B', i, hs=0), inner)

    expr = Sum(i, 0, 2)(comm(i))
    assert expr.make_disjunct_indices(i) == Sum(i_prime.prime, 0, 2)(
        comm(i_prime.prime)
    )


def test_create_on_fock_expansion():
    """Test ``Create * sum_i alpha_i |i> = sqrt(i+1) * alpha_i * |i+1>``"""
    i = IdxSym('i')
    alpha = IndexedBase('alpha')
    hs = LocalSpace('0', dimension=3)

    expr = Create(hs=hs) * KetIndexedSum(
        alpha[i] * BasisKet(FockIndex(i), hs=hs),
        ranges=IndexOverFockSpace(i, hs),
    )

    assert expr == KetIndexedSum(
        sympy.sqrt(i + 1) * alpha[i] * BasisKet(FockIndex(i + 1), hs=hs),
        ranges=IndexOverFockSpace(i, hs),
    )

    assert expr.doit() == (
        alpha[0] * BasisKet(1, hs=hs)
        + sympy.sqrt(2) * alpha[1] * BasisKet(2, hs=hs)
    )


def test_tensor_indexed_sum():
    """Test tensor product of sums"""
    i = IdxSym('i')
    hs1 = LocalSpace(1)
    hs2 = LocalSpace(2)
    alpha = IndexedBase('alpha')

    psi1 = KetIndexedSum(
        alpha[1, i] * BasisKet(FockIndex(i), hs=hs1),
        ranges=IndexOverFockSpace(i, hs1),
    )

    psi2 = KetIndexedSum(
        alpha[2, i] * BasisKet(FockIndex(i), hs=hs2),
        ranges=IndexOverFockSpace(i, hs2),
    )

    expr = psi1 * psi2
    assert expr.space == hs1 * hs2
    rhs = KetIndexedSum(
        alpha[1, i]
        * alpha[2, i.prime]
        * (
            BasisKet(FockIndex(i), hs=hs1)
            * BasisKet(FockIndex(i.prime), hs=hs2)
        ),
        ranges=(IndexOverFockSpace(i, hs1), IndexOverFockSpace(i.prime, hs2)),
    )
    assert expr == rhs
    psi0 = KetSymbol('Psi', hs=0)
    psi3 = KetSymbol('Psi', hs=3)
    expr2 = psi0 * psi1 * psi2 * psi3
    rhs = KetIndexedSum(
        alpha[1, i]
        * alpha[2, i.prime]
        * (
            psi0
            * BasisKet(FockIndex(i), hs=hs1)
            * BasisKet(FockIndex(i.prime), hs=hs2)
            * psi3
        ),
        ranges=(IndexOverFockSpace(i, hs1), IndexOverFockSpace(i.prime, hs2)),
    )
    assert expr2 == rhs
    assert TensorKet.create(psi0, psi1, psi2, psi3) == expr2


def test_tls_norm():
    """Test that calculating the norm of a TLS state results in 1"""
    hs = LocalSpace('tls', dimension=2)
    i = IdxSym('i')

    ket_i = BasisKet(FockIndex(i), hs=hs)
    nrm = BraKet.create(ket_i, ket_i)
    assert nrm == 1

    psi = KetIndexedSum(
        (1 / sympy.sqrt(2)) * ket_i, ranges=IndexOverFockSpace(i, hs)
    )
    nrm = BraKet.create(psi, psi)
    assert nrm == 1


def test_braket_indexed_sum():
    """Test braket product of sums"""
    i = IdxSym('i')
    hs = LocalSpace(1, dimension=5)
    alpha = IndexedBase('alpha')

    psi = KetSymbol('Psi', hs=hs)

    psi1 = KetIndexedSum(
        alpha[1, i] * BasisKet(FockIndex(i), hs=hs),
        ranges=IndexOverFockSpace(i, hs),
    )

    psi2 = KetIndexedSum(
        alpha[2, i] * BasisKet(FockIndex(i), hs=hs),
        ranges=IndexOverFockSpace(i, hs),
    )

    expr = Bra.create(psi1) * psi2
    assert expr.space == TrivialSpace
    assert expr == ScalarIndexedSum.create(
        alpha[1, i].conjugate() * alpha[2, i],
        ranges=(IndexOverFockSpace(i, hs),),
    )
    assert BraKet.create(psi1, psi2) == expr

    expr = psi.dag() * psi2
    assert expr == ScalarIndexedSum(
        alpha[2, i] * BraKet(psi, BasisKet(FockIndex(i), hs=hs)),
        ranges=IndexOverFockSpace(i, hs),
    )
    assert BraKet.create(psi, psi2) == expr

    expr = psi1.dag() * psi
    assert expr == ScalarIndexedSum(
        alpha[1, i].conjugate() * BraKet(BasisKet(FockIndex(i), hs=hs), psi),
        ranges=IndexOverFockSpace(i, hs),
    )
    assert BraKet.create(psi1, psi) == expr


def test_ketbra_indexed_sum():
    """Test ketbra product of sums"""
    i = IdxSym('i')
    hs = LocalSpace(1, dimension=5)
    alpha = IndexedBase('alpha')

    psi = KetSymbol('Psi', hs=hs)

    psi1 = KetIndexedSum(
        alpha[1, i] * BasisKet(FockIndex(i), hs=hs),
        ranges=IndexOverFockSpace(i, hs),
    )

    psi2 = KetIndexedSum(
        alpha[2, i] * BasisKet(FockIndex(i), hs=hs),
        ranges=IndexOverFockSpace(i, hs),
    )

    expr = psi1 * psi2.dag()
    assert expr.space == hs
    expected = OperatorIndexedSum(
        alpha[2, i.prime].conjugate()
        * alpha[1, i]
        * KetBra.create(
            BasisKet(FockIndex(i), hs=hs), BasisKet(FockIndex(i.prime), hs=hs)
        ),
        ranges=(IndexOverFockSpace(i, hs), IndexOverFockSpace(i.prime, hs)),
    )
    assert expr == expected
    assert KetBra.create(psi1, psi2) == expr

    expr = psi * psi2.dag()
    assert expr.space == hs
    expected = OperatorIndexedSum(
        alpha[2, i].conjugate()
        * KetBra.create(psi, BasisKet(FockIndex(i), hs=hs)),
        ranges=IndexOverFockSpace(i, hs),
    )
    assert expr == expected
    assert KetBra.create(psi, psi2) == expr

    expr = psi1 * psi.dag()
    assert expr.space == hs
    expected = OperatorIndexedSum(
        alpha[1, i] * KetBra.create(BasisKet(FockIndex(i), hs=hs), psi),
        ranges=IndexOverFockSpace(i, hs),
    )
    assert expr == expected
    assert KetBra.create(psi1, psi) == expr


def test_ket_indexed_sum_simplify_scalar():
    """Test calling the simplify_scalar method of an KetIndexedSum."""
    # This tests originates from some broken behavior when IndexedSum received
    # `ranges` as a positional argument instead of a keyword argument.
    a, b, ϕ = symbols('a, b, phi')
    factor = (a + b) * sympy.exp(I * ϕ)
    factor_expand = factor.expand()
    hs = LocalSpace(0)
    n = symbols('n', cls=IdxSym)
    psi_n = hs.basis_state(FockIndex(n))
    expr = KetIndexedSum(
        factor * psi_n, ranges=(IndexOverFockSpace(n, hs=hs),)
    )
    expr_expand = expr.simplify_scalar(sympy.expand)
    expected = factor_expand * KetIndexedSum(
        psi_n, ranges=(IndexOverFockSpace(n, hs=hs),)
    )
    assert expr_expand != expected.term  # happened when ranges was an argument
    assert expr_expand == expected


# TODO: ketplus


def test_add_ket_indexed_sum():
    """Test the sum and difference of an indexed sum and another state"""
    i, j = symbols('i, j', cls=IdxSym)
    psi = KetSymbol('psi', hs=0)
    sum_i = Sum(i, 0, 2)(BasisKet(FockIndex(i), hs=0))
    sum_j = Sum(j, 3, 4)(BasisKet(FockIndex(j), hs=0))

    for other in (psi, 2 * psi, sum_j):
        assert sum_i + other == other + sum_i == KetPlus.create(sum_i, other)
        assert sum_i - other == KetPlus.create(sum_i, -other)
        assert other - sum_i == KetPlus.create(other, -sum_i)
        # the sums of bras
        assert sum_i.dag() + other.dag() == (sum_i + other).dag()
        assert sum_i.dag() - other.dag() == (sum_i - other).dag()
    for zero in (0, ZeroKet):
        assert sum_i + zero == zero + sum_i == sum_i - zero == sum_i
        assert zero - sum_i == -sum_i

    assert sum_i + sum_i == 2 * sum_i
    assert sum_i - sum_i == ZeroKet
    assert (sum_i + sum_j).doit() == KetPlus(
        *[BasisKet(n, hs=0) for n in range(5)]
    )
    with pytest.raises(TypeError):
        sum_i + sum_i.dag()


def test_partial_expansion_with_factor():
    """Test expanding over multiple indices if that produces a factor"""
    i, j = symbols('i, j', cls=IdxSym)
    ket = BasisKet(FockIndex(i), hs=0)
    expanded = 3 * BasisKet(0, hs=0) + 3 * BasisKet(1, hs=0)
    expr = Sum(j, 1, 2)(Sum(i, 0, 1)(j * ket))
    for recursive in (True, False):

        def doit(expr, *indices):
            return expr.doit(indices=indices, recursive=recursive).expand()

        assert doit(expr, j) == 3 * Sum(i, 0, 1)(ket)
        for indices in [(j, i), (i, j), ('j', 'i')]:
            assert doit(expr, *indices) == expanded
            assert doit(expr.dag(), *indices) == expanded.dag()

    # The partial sum is zero
    expr = Sum(j, -1, 1)(Sum(i, 0, 1)(j * ket))
    assert expr.doit(indices=[j, i]) == ZeroKet
    assert expr.doit(indices=[j]) == ZeroKet
    expr = Sum(j, -1, 1)(Sum(i)(j * ket))  # infinite sum over i
    assert expr.doit(indices=[j]) == ZeroKet


def test_partial_expansion_unrelated_index():
    """Test that indices that do not occur in the sum are ignored"""
    i, j = symbols('i, j', cls=IdxSym)
    expr = Sum(i, 0, 1)(BasisKet(FockIndex(i), hs=0))
    assert expr.doit(indices=[j]) == expr
    assert expr.doit(indices=[j, i]) == expr.doit()


def test_partial_expansion_index_in_values():
    """Test that an index is distinct from the same symbol in the values of
    another index
    """
    i, j, k = symbols('i, j, k', cls=IdxSym)

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    expr = OperatorIndexedSum(
        A(i, j), ranges=(IndexOverRange(i, 0, 1), IndexOverList(j, (i, 5)))
    )
    explicit = A(0, i) + A(0, 5) + A(1, i) + A(1, 5)
    assert expr.doit() == explicit
    res = expr.doit(indices=[j])
    assert res == Sum(i.prime, 0, 1)(A(i.prime, i) + A(i.prime, 5))
    assert res.doit() == explicit
    assert expr.doit(indices=[i]) == Sum(j, (i, 5))(A(0, j) + A(1, j))
    for indices in [(i, j), (j, i), ('i', 'j'), ('j', 'i')]:
        assert expr.doit(indices=indices) == explicit

    # Each index occurs in the values of the previous one
    expr = OperatorIndexedSum(
        A(i, j, k),
        ranges=(
            IndexOverList(i, (j, 1)),
            IndexOverList(j, (k, 2)),
            IndexOverList(k, (i, 3)),
        ),
    )
    explicit = expr.doit()
    assert explicit.free_symbols == {i, j, k}
    for n in (1, 2, 3):
        for indices in permutations((i, j, k), n):
            assert expr.doit(indices=indices).doit() == explicit

    # No renaming without a conflict
    expr = OperatorIndexedSum(
        A(i, j, k),
        ranges=(
            IndexOverRange(i, 0, 1),
            IndexOverList(j, (4, 5)),
            IndexOverList(k, (i, 3)),
        ),
    )
    assert expr.doit(indices=[j]).ranges == (expr.ranges[0], expr.ranges[2])


def test_partial_expansion_index_by_name():
    """Test selecting the indices of a sum by their name"""
    i, j = symbols('i, j', cls=IdxSym)
    i_any = IdxSym('i', integer=None)

    def A(*args):
        return OperatorSymbol('A', *args, hs=0)

    expr = Sum(i_any, (1, 2))(A(i_any))
    assert expr.doit(indices=['i']) == A(1) + A(2)
    assert expr.doit(indices=[i_any]) == A(1) + A(2)
    assert expr.doit(indices=[i]) == expr  # a different symbol
    for name in ('j', "i'"):
        assert expr.doit(indices=[name]) == expr

    # Prime marks are part of the name
    expr = Sum(i, 0, 1)(Sum(i.prime, 2, 3)(A(i, i.prime)))
    assert expr.doit(indices=['i']) == expr.doit(indices=[i])
    assert expr.doit(indices=["i'"]) == expr.doit(indices=[i.prime])
    assert expr.doit(indices=['i']) != expr.doit(indices=["i'"])
    assert expr.doit(indices=["i'", 'i']) == expr.doit()

    # Different indices with the same name
    expr = Sum(i, 0, 1)(Sum(i_any, 2, 3)(Sum(j, 4, 5)(A(i, i_any, j))))
    assert expr.doit(indices=['i']) == expr.doit(indices=[i, i_any])
    assert expr.doit(indices=['i']).variables == [j]
    assert expr.doit(indices=[i]).variables == [i_any, j]

    with pytest.raises(ValueError, match='does not match pattern'):
        expr.doit(indices=['2x'])
    with pytest.raises(TypeError, match='must be an IdxSym or a string'):
        expr.doit(indices=[symbols('i')])


def test_empty_range_in_infinite_sum():
    """Test a sum over an infinite range and an empty range"""
    i, j = symbols('i, j', cls=IdxSym)
    ket = BasisKet(FockIndex(i), hs=0) * BasisKet(FockIndex(j), hs=1)
    for expr in (Sum(i)(Sum(j, 2, 1)(ket)), Sum(j, 2, 1)(Sum(i)(ket))):
        # The length is checked first: iterating over the terms could run
        # forever
        assert len(expr) == 0
        assert list(expr.terms) == []
        assert expr.doit() == ZeroKet
        assert expr.doit(max_terms=2) == ZeroKet
