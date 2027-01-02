from sympy import Basic as SympyBasic
from sympy import I, SympifyError, exp, sqrt

from .core.exceptions import CannotSimplify
from .core.hilbert_space_algebra import (
    FullSpace,
    HilbertSpace,
    LocalSpace,
    ProductSpace,
    TrivialSpace,
)
from .core.operator_algebra import (
    Adjoint,
    Commutator,
    IdentityOperator,
    LocalOperator,
    LocalSigma,
    Operator,
    OperatorIndexedSum,
    OperatorPlus,
    OperatorTimes,
    OperatorTrace,
    PseudoInverse,
    ScalarTimesOperator,
    ZeroOperator,
    decompose_space,
    factor_for_trace,
)
from .core.scalar_algebra import (
    KroneckerDelta,
    One,
    Scalar,
    ScalarExpression,
    ScalarIndexedSum,
    ScalarPlus,
    ScalarPower,
    ScalarTimes,
    ScalarValue,
    Zero,
    _has_integer_value,
    _is_real_fraction,
)
from .core.state_algebra import (
    BasisKet,
    Bra,
    BraKet,
    CoherentStateKet,
    KetBra,
    KetIndexedSum,
    KetPlus,
    KetSymbol,
    LocalKet,
    OperatorTimesKet,
    ScalarTimesKet,
    State,
    TensorKet,
    TrivialKet,
    ZeroKet,
)
from .core.super_operator_algebra import (
    IdentitySuperOperator,
    ScalarTimesSuperOperator,
    SPost,
    SPre,
    SuperAdjoint,
    SuperOperator,
    SuperOperatorPlus,
    SuperOperatorTimes,
    SuperOperatorTimesOperator,
    ZeroSuperOperator,
)
from .library.fock_operators import Create, Destroy, Displace, Phase, Squeeze
from .library.spin_algebra import (
    Jminus,
    Jmjmcoeff,
    Jpjmcoeff,
    Jplus,
    Jz,
    Jzjmcoeff,
    SpinSpace,
)
from .pattern_matching import pattern, pattern_head, wc
from .utils.check_rules import check_rules_dict
from .utils.indices import IndexRangeBase, SymbolicLabelBase
from .utils.numeric import to_python_int

SCALAR_TYPES = (Scalar,) + Scalar._val_types
SCALAR_VAL_TYPES = (ScalarValue,) + Scalar._val_types


# Scalar Rules


def _exp(x):
    """The exponential function of a scalar, for use in a simplification.

    A scalar expression like a {class}`.BraKet` has no exponential function, so
    that the expression must remain unchanged.
    """
    try:
        return exp(x)
    except SympifyError:
        raise CannotSimplify()


def _algebraic_rules_scalar():
    """Set the default algebraic rules for scalars."""
    a = wc("a", head=SCALAR_VAL_TYPES)
    b = wc("b", head=SCALAR_VAL_TYPES)
    x = wc("x", head=SCALAR_TYPES)
    y = wc("y", head=SCALAR_TYPES)
    z = wc("z", head=SCALAR_TYPES)
    s = wc("s", head=ScalarIndexedSum)

    indranges = wc("indranges", head=tuple)

    _rules = [
        ('R001', (pattern_head(a, b), lambda a, b: a * b)),
        ('R002', (pattern_head(Zero, x), lambda x: Zero)),
        ('R003', (pattern_head(x, Zero), lambda x: Zero)),
    ]
    ScalarTimes._binary_rules.update(check_rules_dict(_rules))

    def combine_exponents(x, y, z):
        # Since x**y is defined as exp(y*log(x)) with the principal value of
        # the logarithm, this is not true in general, e.g. for sqrt(x**2)
        if _has_integer_value(z) or _is_real_fraction(y):
            return ScalarPower.create(x, y * z)
        else:
            raise CannotSimplify()

    def expand_power_of_sum(s, x):
        # The same as in `ScalarIndexedSum.__pow__`
        n = to_python_int(x)
        if isinstance(n, int) and abs(n) > 1:
            return s**n
        else:
            raise CannotSimplify()

    _rules = [
        ('R001', (pattern_head(a, b), lambda a, b: a**b)),
        ('R002', (pattern_head(x, 0), lambda x: One)),
        ('R003', (pattern_head(x, 1), lambda x: x)),
        (
            'R004',
            (
                pattern_head(pattern(ScalarPower, x, y), z),
                lambda x, y, z: combine_exponents(x, y, z),
            ),
        ),
        # Zero and One are not instances of ScalarValue
        ('R005', (pattern_head(Zero, b), lambda b: Zero**b)),
        ('R006', (pattern_head(One, x), lambda x: One)),
        ('R007', (pattern_head(s, x), lambda s, x: expand_power_of_sum(s, x))),
    ]
    ScalarPower._rules.update(check_rules_dict(_rules))

    def pull_constfactor_from_sum(x, y, indranges):
        bound_symbols = set([r.index_symbol for r in indranges])
        if len(x.free_symbols.intersection(bound_symbols)) == 0:
            return x * ScalarIndexedSum.create(y, ranges=indranges)
        else:
            raise CannotSimplify()

    _rules = [
        (
            'R001',
            (  # sum over zero -> zero
                pattern_head(Zero, ranges=indranges),
                lambda indranges: Zero,
            ),
        ),
        (
            'R002',
            (  # pull constant prefactor out of sum
                pattern_head(pattern(ScalarTimes, x, y), indranges),
                lambda x, y, indranges: pull_constfactor_from_sum(
                    x, y, indranges
                ),
            ),
        ),
    ]
    ScalarIndexedSum._rules.update(check_rules_dict(_rules))


# Operator rules


def _algebraic_rules_operator():
    """Set the default algebraic rules for operators."""
    u = wc("u", head=SCALAR_TYPES)
    v = wc("v", head=SCALAR_TYPES)

    n = wc("n", head=(int, str, SymbolicLabelBase))
    m = wc("m", head=(int, str, SymbolicLabelBase))

    A = wc("A", head=Operator)
    B = wc("B", head=Operator)

    A_plus = wc("A", head=OperatorPlus)
    A_times = wc("A", head=OperatorTimes)

    ls = wc("ls", head=LocalSpace)
    h1 = wc("h1", head=HilbertSpace)
    H_ProductSpace = wc("H", head=ProductSpace)

    localsigma = wc('localsigma', head=LocalSigma, kwargs={'hs': ls})

    ra = wc("ra", head=(int, str, SymbolicLabelBase))
    rb = wc("rb", head=(int, str, SymbolicLabelBase))
    rc = wc("rc", head=(int, str, SymbolicLabelBase))
    rd = wc("rd", head=(int, str, SymbolicLabelBase))

    indranges = wc("indranges", head=tuple)

    _rules = [
        ('R001', (pattern_head(1, A), lambda A: A)),
        ('R002', (pattern_head(0, A), lambda A: ZeroOperator)),
        (
            'R003',
            (pattern_head(u, ZeroOperator), lambda u: ZeroOperator),
        ),
        (
            'R004',
            (
                pattern_head(u, pattern(ScalarTimesOperator, v, A)),
                lambda u, v, A: (u * v) * A,
            ),
        ),
        (
            'R005',
            (
                pattern_head(-1, A_plus),
                lambda A: OperatorPlus.create(*[-1 * op for op in A.args]),
            ),
        ),
    ]
    ScalarTimesOperator._rules.update(check_rules_dict(_rules))

    _rules = [
        (
            'R001',
            (
                pattern_head(pattern(ScalarTimesOperator, u, A), B),
                lambda u, A, B: u * (A * B),
            ),
        ),
        (
            'R002',
            (pattern_head(ZeroOperator, B), lambda B: ZeroOperator),
        ),
        (
            'R003',
            (pattern_head(A, ZeroOperator), lambda A: ZeroOperator),
        ),
        (
            'R004',
            (
                pattern_head(A, pattern(ScalarTimesOperator, u, B)),
                lambda A, u, B: u * (A * B),
            ),
        ),
        (
            'R005',
            (
                pattern_head(
                    pattern(LocalSigma, ra, rb, hs=ls),
                    pattern(LocalSigma, rc, rd, hs=ls),
                ),
                lambda ls, ra, rb, rc, rd: (
                    KroneckerDelta(
                        BasisKet(rb, hs=ls).index,
                        BasisKet(rc, hs=ls).index,
                    )
                    * LocalSigma.create(ra, rd, hs=ls)
                ),
            ),
        ),
        # Harmonic oscillator rules
        (
            'R009',
            (
                pattern_head(pattern(Create, hs=ls), localsigma),
                lambda ls, localsigma: sqrt(
                    BasisKet(localsigma.j, hs=ls).index + 1
                )
                * localsigma.raise_jk(j_incr=1),
            ),
        ),
        (
            'R010',
            (
                pattern_head(pattern(Destroy, hs=ls), localsigma),
                lambda ls, localsigma: sqrt(
                    BasisKet(localsigma.j, hs=ls).index
                )
                * localsigma.raise_jk(j_incr=-1),
            ),
        ),
        (
            'R011',
            (
                pattern_head(localsigma, pattern(Destroy, hs=ls)),
                lambda ls, localsigma: sqrt(
                    BasisKet(localsigma.k, hs=ls).index + 1
                )
                * localsigma.raise_jk(k_incr=1),
            ),
        ),
        (
            'R012',
            (
                pattern_head(localsigma, pattern(Create, hs=ls)),
                lambda ls, localsigma: sqrt(
                    BasisKet(localsigma.k, hs=ls).index
                )
                * localsigma.raise_jk(k_incr=-1),
            ),
        ),
        # Normal ordering for harmonic oscillator <=> all a^* to the left, a to
        # the right.
        (
            'R013',
            (
                pattern_head(pattern(Destroy, hs=ls), pattern(Create, hs=ls)),
                lambda ls: IdentityOperator + Create(hs=ls) * Destroy(hs=ls),
            ),
        ),
        # Oscillator unitary group rules
        (
            'R014',
            (
                pattern_head(
                    pattern(Phase, u, hs=ls), pattern(Phase, v, hs=ls)
                ),
                lambda ls, u, v: Phase.create(u + v, hs=ls),
            ),
        ),
        (
            'R015',
            (
                pattern_head(
                    pattern(Displace, u, hs=ls),
                    pattern(Displace, v, hs=ls),
                ),
                lambda ls, u, v: (
                    _exp((u * v.conjugate() - u.conjugate() * v) / 2)
                    * Displace.create(u + v, hs=ls)
                ),
            ),
        ),
        (
            'R016',
            (
                pattern_head(
                    pattern(Destroy, hs=ls), pattern(Phase, u, hs=ls)
                ),
                lambda ls, u: _exp(I * u)
                * Phase.create(u, hs=ls)
                * Destroy(hs=ls),
            ),
        ),
        (
            'R017',
            (
                pattern_head(
                    pattern(Destroy, hs=ls),
                    pattern(Displace, u, hs=ls),
                ),
                lambda ls, u: Displace.create(u, hs=ls) * (Destroy(hs=ls) + u),
            ),
        ),
        (
            'R018',
            (
                pattern_head(pattern(Phase, u, hs=ls), pattern(Create, hs=ls)),
                lambda ls, u: _exp(I * u)
                * Create(hs=ls)
                * Phase.create(u, hs=ls),
            ),
        ),
        (
            'R019',
            (
                pattern_head(
                    pattern(Displace, u, hs=ls), pattern(Create, hs=ls)
                ),
                lambda ls, u: (
                    (
                        (Create(hs=ls) - u.conjugate())
                        * Displace.create(u, hs=ls)
                    )
                ),
            ),
        ),
        (
            'R020',
            (
                pattern_head(pattern(Phase, u, hs=ls), localsigma),
                lambda ls, u, localsigma: _exp(
                    I * u * BasisKet(localsigma.j, hs=ls).index
                )
                * localsigma,
            ),
        ),
        (
            'R021',
            (
                pattern_head(localsigma, pattern(Phase, u, hs=ls)),
                lambda ls, u, localsigma: _exp(
                    I * u * BasisKet(localsigma.k, hs=ls).index
                )
                * localsigma,
            ),
        ),
        # Spin rules
        (
            'R022',
            (
                pattern_head(pattern(Jplus, hs=ls), localsigma),
                lambda ls, localsigma: Jpjmcoeff(
                    ls, localsigma.index_j, shift=True
                )
                * localsigma.raise_jk(j_incr=1),
            ),
        ),
        (
            'R023',
            (
                pattern_head(pattern(Jminus, hs=ls), localsigma),
                lambda ls, localsigma: Jmjmcoeff(
                    ls, localsigma.index_j, shift=True
                )
                * localsigma.raise_jk(j_incr=-1),
            ),
        ),
        (
            'R024',
            (
                pattern_head(pattern(Jz, hs=ls), localsigma),
                lambda ls, localsigma: Jzjmcoeff(
                    ls, localsigma.index_j, shift=True
                )
                * localsigma,
            ),
        ),
        (
            'R025',
            (
                pattern_head(localsigma, pattern(Jplus, hs=ls)),
                lambda ls, localsigma: Jmjmcoeff(
                    ls, localsigma.index_k, shift=True
                )
                * localsigma.raise_jk(k_incr=-1),
            ),
        ),
        (
            'R026',
            (
                pattern_head(localsigma, pattern(Jminus, hs=ls)),
                lambda ls, localsigma: Jpjmcoeff(
                    ls, localsigma.index_k, shift=True
                )
                * localsigma.raise_jk(k_incr=+1),
            ),
        ),
        (
            'R027',
            (
                pattern_head(localsigma, pattern(Jz, hs=ls)),
                lambda ls, localsigma: Jzjmcoeff(
                    ls, localsigma.index_k, shift=True
                )
                * localsigma,
            ),
        ),
        # Normal ordering for angular momentum <=> all J_+ to the left, J_z to
        # center and J_- to the right
        (
            'R028',
            (
                pattern_head(pattern(Jminus, hs=ls), pattern(Jplus, hs=ls)),
                lambda ls: -2 * Jz(hs=ls) + Jplus(hs=ls) * Jminus(hs=ls),
            ),
        ),
        (
            'R029',
            (
                pattern_head(pattern(Jminus, hs=ls), pattern(Jz, hs=ls)),
                lambda ls: Jz(hs=ls) * Jminus(hs=ls) + Jminus(hs=ls),
            ),
        ),
        (
            'R030',
            (
                pattern_head(pattern(Jz, hs=ls), pattern(Jplus, hs=ls)),
                lambda ls: Jplus(hs=ls) * Jz(hs=ls) + Jplus(hs=ls),
            ),
        ),
    ]
    OperatorTimes._binary_rules.update(check_rules_dict(_rules))

    Displace._rules.update(
        check_rules_dict(
            [('R001', (pattern_head(0, hs=ls), lambda ls: IdentityOperator))]
        )
    )
    Phase._rules.update(
        check_rules_dict(
            [('R001', (pattern_head(0, hs=ls), lambda ls: IdentityOperator))]
        )
    )
    Squeeze._rules.update(
        check_rules_dict(
            [('R001', (pattern_head(0, hs=ls), lambda ls: IdentityOperator))]
        )
    )

    _rules = [
        (
            'R001',
            (pattern_head(A, over_space=TrivialSpace), lambda A: A),
        ),
        (
            'R002',
            (
                pattern_head(ZeroOperator, over_space=h1),
                lambda h1: ZeroOperator,
            ),
        ),
        (
            'R003',
            (
                pattern_head(IdentityOperator, over_space=h1),
                lambda h1: h1.dimension * IdentityOperator,
            ),
        ),
        (
            'R004',
            (
                pattern_head(A_plus, over_space=h1),
                lambda h1, A: OperatorPlus.create(
                    *[
                        OperatorTrace.create(o, over_space=h1)
                        for o in A.operands
                    ]
                ),
            ),
        ),
        (
            'R005',
            (
                pattern_head(pattern(Adjoint, A), over_space=h1),
                lambda h1, A: Adjoint.create(
                    OperatorTrace.create(A, over_space=h1)
                ),
            ),
        ),
        (
            'R006',
            (
                pattern_head(
                    pattern(ScalarTimesOperator, u, A), over_space=h1
                ),
                lambda h1, u, A: u * OperatorTrace.create(A, over_space=h1),
            ),
        ),
        (
            'R007',
            (
                pattern_head(A, over_space=H_ProductSpace),
                lambda H, A: decompose_space(H, A),
            ),
        ),
        (
            'R008',
            (
                pattern_head(pattern(Create, hs=ls), over_space=ls),
                lambda ls: ZeroOperator,
            ),
        ),
        (
            'R009',
            (
                pattern_head(pattern(Destroy, hs=ls), over_space=ls),
                lambda ls: ZeroOperator,
            ),
        ),
        (
            'R010',
            (
                pattern_head(pattern(LocalSigma, n, m, hs=ls), over_space=ls),
                lambda ls, n, m: KroneckerDelta(
                    BasisKet(n, hs=ls).index, BasisKet(m, hs=ls).index
                )
                * IdentityOperator,
            ),
        ),
        (
            'R011',
            (
                pattern_head(A, over_space=ls),
                lambda ls, A: factor_for_trace(ls, A),
            ),
        ),
    ]
    OperatorTrace._rules.update(check_rules_dict(_rules))

    _rules = [
        ('R001', (pattern_head(A, A), lambda A: ZeroOperator)),
        (
            'R002',
            (
                pattern_head(
                    pattern(ScalarTimesOperator, u, A),
                    pattern(ScalarTimesOperator, v, B),
                ),
                lambda u, v, A, B: u * v * Commutator.create(A, B),
            ),
        ),
        (
            'R003',
            (
                pattern_head(pattern(ScalarTimesOperator, v, A), B),
                lambda v, A, B: v * Commutator.create(A, B),
            ),
        ),
        (
            'R004',
            (
                pattern_head(A, pattern(ScalarTimesOperator, v, B)),
                lambda v, A, B: v * Commutator.create(A, B),
            ),
        ),
        # special known commutators
        (
            'R005',
            (
                pattern_head(pattern(Create, hs=ls), pattern(Destroy, hs=ls)),
                lambda ls: ScalarTimesOperator(-1, IdentityOperator),
            ),
        ),
        # the remaining  rules basically defer to OperatorTimes; just writing
        # out the commutator will generate something simple
        (
            'R006',
            (
                pattern_head(
                    wc(
                        'A',
                        head=(
                            Create,
                            Destroy,
                            LocalSigma,
                            Phase,
                            Displace,
                        ),
                    ),
                    wc(
                        'B',
                        head=(
                            Create,
                            Destroy,
                            LocalSigma,
                            Phase,
                            Displace,
                        ),
                    ),
                ),
                lambda A, B: A * B - B * A,
            ),
        ),
        (
            'R007',
            (
                pattern_head(
                    wc('A', head=(LocalSigma, Jplus, Jminus, Jz)),
                    wc('B', head=(LocalSigma, Jplus, Jminus, Jz)),
                ),
                lambda A, B: A * B - B * A,
            ),
        ),
    ]
    Commutator._rules.update(check_rules_dict(_rules))

    def pull_constfactor_from_sum(u, A, indranges):
        bound_symbols = set([r.index_symbol for r in indranges])
        if len(u.free_symbols.intersection(bound_symbols)) == 0:
            return u * OperatorIndexedSum.create(A, ranges=indranges)
        else:
            raise CannotSimplify()

    _rules = [
        (
            'R001',
            (  # sum over zero -> zero
                pattern_head(ZeroOperator, ranges=indranges),
                lambda indranges: ZeroOperator,
            ),
        ),
        (
            'R002',
            (  # pull constant prefactor out of sum
                pattern_head(
                    pattern(ScalarTimesOperator, u, A),
                    ranges=indranges,
                ),
                lambda u, A, indranges: pull_constfactor_from_sum(
                    u, A, indranges
                ),
            ),
        ),
    ]
    OperatorIndexedSum._rules.update(check_rules_dict(_rules))


# Super-Operator rules


def _algebraic_rules_superop():
    u = wc("u", head=SCALAR_TYPES)
    v = wc("v", head=SCALAR_TYPES)

    A = wc("A", head=Operator)
    B = wc("B", head=Operator)
    C = wc("C", head=Operator)

    sA = wc("sA", head=SuperOperator)
    sA__ = wc("sA__", head=SuperOperator)
    sB = wc("sB", head=SuperOperator)

    sA_plus = wc("sA", head=SuperOperatorPlus)
    sA_times = wc("sA", head=SuperOperatorTimes)

    _rules = [
        ('R001', (pattern_head(1, sA), lambda sA: sA)),
        ('R002', (pattern_head(0, sA), lambda sA: ZeroSuperOperator)),
        (
            'R003',
            (
                pattern_head(u, ZeroSuperOperator),
                lambda u: ZeroSuperOperator,
            ),
        ),
        (
            'R004',
            (
                pattern_head(u, pattern(ScalarTimesSuperOperator, v, sA)),
                lambda u, v, sA: (u * v) * sA,
            ),
        ),
        (
            'R005',
            (
                pattern_head(-1, sA_plus),
                lambda sA: SuperOperatorPlus.create(
                    *[-1 * op for op in sA.args]
                ),
            ),
        ),
    ]
    ScalarTimesSuperOperator._rules.update(check_rules_dict(_rules))

    _rules = [
        (
            'R001',
            (
                pattern_head(pattern(ScalarTimesSuperOperator, u, sA), sB),
                lambda u, sA, sB: u * (sA * sB),
            ),
        ),
        (
            'R002',
            (
                pattern_head(sA, pattern(ScalarTimesSuperOperator, u, sB)),
                lambda sA, u, sB: u * (sA * sB),
            ),
        ),
        (
            'R003',
            (
                pattern_head(pattern(SPre, A), pattern(SPre, B)),
                lambda A, B: SPre.create(A * B),
            ),
        ),
        (
            'R004',
            (
                pattern_head(pattern(SPost, A), pattern(SPost, B)),
                lambda A, B: SPost.create(B * A),
            ),
        ),
        (
            'R005',
            (
                pattern_head(ZeroSuperOperator, sB),
                lambda sB: ZeroSuperOperator,
            ),
        ),
        (
            'R006',
            (
                pattern_head(sA, ZeroSuperOperator),
                lambda sA: ZeroSuperOperator,
            ),
        ),
    ]
    SuperOperatorTimes._binary_rules.update(check_rules_dict(_rules))

    _rules = [
        (
            'R001',
            (
                pattern_head(pattern(ScalarTimesOperator, u, A)),
                lambda u, A: u * SPre.create(A),
            ),
        ),
        (
            'R002',
            (
                pattern_head(IdentityOperator),
                lambda: IdentitySuperOperator,
            ),
        ),
        (
            'R003',
            (pattern_head(ZeroOperator), lambda: ZeroSuperOperator),
        ),
        (
            'R004',
            (pattern_head(u), lambda u: u * IdentitySuperOperator),
        ),
    ]
    SPre._rules.update(check_rules_dict(_rules))

    _rules = [
        (
            'R001',
            (
                pattern_head(pattern(ScalarTimesOperator, u, A)),
                lambda u, A: u * SPost.create(A),
            ),
        ),
        (
            'R002',
            (
                pattern_head(IdentityOperator),
                lambda: IdentitySuperOperator,
            ),
        ),
        (
            'R003',
            (pattern_head(ZeroOperator), lambda: ZeroSuperOperator),
        ),
        (
            'R004',
            (pattern_head(u), lambda u: u * IdentitySuperOperator),
        ),
    ]
    SPost._rules.update(check_rules_dict(_rules))

    _rules = [
        (
            'R001',
            (
                pattern_head(sA_plus, B),
                lambda sA, B: OperatorPlus.create(
                    *[o * B for o in sA.operands]
                ),
            ),
        ),
        (
            'R002',
            (pattern_head(IdentitySuperOperator, B), lambda B: B),
        ),
        (
            'R003',
            (
                pattern_head(ZeroSuperOperator, B),
                lambda B: ZeroOperator,
            ),
        ),
        (
            'R004',
            (
                pattern_head(pattern(ScalarTimesSuperOperator, u, sA), B),
                lambda u, sA, B: u * (sA * B),
            ),
        ),
        (
            'R005',
            (
                pattern_head(sA, pattern(ScalarTimesOperator, u, B)),
                lambda u, sA, B: u * (sA * B),
            ),
        ),
        (
            'R006',
            (
                pattern_head(sA, pattern(SuperOperatorTimesOperator, sB, C)),
                lambda sA, sB, C: (sA * sB) * C,
            ),
        ),
        (
            'R007',
            (pattern_head(pattern(SPre, A), B), lambda A, B: A * B),
        ),
        (
            'R008',
            (
                pattern_head(
                    pattern(
                        SuperOperatorTimes,
                        sA__,
                        wc('sB', head=(SPost, SPre)),
                    ),
                    C,
                ),
                lambda sA, sB, C: (SuperOperatorTimes.create(*sA) * (sB * C)),
            ),
        ),
        (
            'R009',
            (pattern_head(pattern(SPost, A), B), lambda A, B: B * A),
        ),
        (
            'R010',
            (pattern_head(sA, ZeroOperator), lambda sA: ZeroOperator),
        ),
    ]
    SuperOperatorTimesOperator._rules.update(check_rules_dict(_rules))


# State rules


def act_locally(op, ket):
    ket_on, ket_off = ket.factor_for_space(op.space)
    if TrivialKet not in (ket_on, ket_off):
        return (op * ket_on) * ket_off
    raise CannotSimplify()


def act_locally_times_tensor(op, ket):
    if op.space is FullSpace or not op.space <= ket.space:
        # no factorization exists, and the loop below would not terminate
        raise CannotSimplify()
    local_spaces = op.space.local_factors
    for spc in local_spaces:
        while spc < ket.space:
            ops_on = [o for o in op.operands if (o.space & spc) > TrivialSpace]
            ops_off = [
                o for o in op.operands if (o.space & spc) is TrivialSpace
            ]
            ket_on, ket_off = ket.factor_for_space(spc)
            # The product of `ops_on` or `ops_off` may simplify to an operator
            # on a smaller space, but they only commute if this condition holds
            # for the original factors
            space_on = ProductSpace.create(*[o.space for o in ops_on])
            space_off = ProductSpace.create(*[o.space for o in ops_off])
            if (
                space_on <= ket_on.space
                and space_off <= ket_off.space
                and ket_off != TrivialKet
            ):
                op_on = OperatorTimes.create(*ops_on)
                op_off = OperatorTimes.create(*ops_off)
                return (op_on * ket_on) * (op_off * ket_off)
            else:
                spc = space_on * ket_on.space
    raise CannotSimplify()


def tensor_decompose_kets(a, b, operation):
    if a.space is FullSpace or a.space != b.space:
        # no factorization exists, and the loop below would not terminate
        raise CannotSimplify()
    full_space = a.space
    local_spaces = full_space.local_factors
    for spc in local_spaces:
        while spc < full_space:
            a_on, a_off = a.factor_for_space(spc)
            b_on, b_off = b.factor_for_space(spc)
            if (
                a_on.space == b_on.space
                and a_off.space == b_off.space
                and a_off != TrivialKet
            ):
                return operation(a_on, b_on) * operation(a_off, b_off)
            else:
                spc = a_on.space * b_on.space
    raise CannotSimplify()


def _algebraic_rules_state():
    """Set the default algebraic rules for states."""
    u = wc("u", head=SCALAR_TYPES)
    v = wc("v", head=SCALAR_TYPES)

    n = wc("n", head=(int, str, SymbolicLabelBase))
    m = wc("m", head=(int, str, SymbolicLabelBase))
    k = wc("k", head=(int, str, SymbolicLabelBase))

    A = wc("A", head=Operator)
    A__ = wc("A__", head=Operator)
    B = wc("B", head=Operator)

    A_times = wc("A", head=OperatorTimes)
    A_local = wc("A", head=LocalOperator)
    B_local = wc("B", head=LocalOperator)

    Psi_sym = wc("Psi", head=KetSymbol)
    Psi = wc("Psi", head=State)
    Phi = wc("Phi", head=State)
    Psi_local = wc("Psi", head=LocalKet)
    Psi_plus = wc("Psi", head=KetPlus)
    Psi_tensor = wc("Psi", head=TensorKet)
    Phi_tensor = wc("Phi", head=TensorKet)

    ls = wc("ls", head=LocalSpace)

    basisket = wc('basisket', BasisKet, kwargs={'hs': ls})
    ket_a = wc('a', BasisKet)
    ket_b = wc('b', BasisKet)

    indranges = wc("indranges", head=tuple)
    sum = wc('sum', head=KetIndexedSum)
    sum2 = wc('sum2', head=KetIndexedSum)

    def operator_times_sum(A, sum):
        sum = sum.make_disjunct_indices(A)
        return KetIndexedSum.create(A * sum.term, ranges=sum.ranges)

    _rules = [
        ('R001', (pattern_head(1, Psi), lambda Psi: Psi)),
        ('R002', (pattern_head(0, Psi), lambda Psi: ZeroKet)),
        ('R003', (pattern_head(u, ZeroKet), lambda u: ZeroKet)),
        (
            'R004',
            (
                pattern_head(u, pattern(ScalarTimesKet, v, Psi)),
                lambda u, v, Psi: (u * v) * Psi,
            ),
        ),
        (
            'R005',
            (
                pattern_head(-1, Psi_plus),
                lambda Psi: KetPlus.create(*[-1 * op for op in Psi.args]),
            ),
        ),
    ]
    ScalarTimesKet._rules.update(check_rules_dict(_rules))

    def displace_ground_state(ls, u, basisket):
        # the spin states of a `SpinSpace` are not Fock states
        if basisket.index == 0 and not isinstance(ls, SpinSpace):
            return CoherentStateKet(u, hs=ls)
        raise CannotSimplify()

    def displace_coherent_state(ls, u, v):
        displace = Displace(u, hs=ls) * Displace(v, hs=ls)
        if isinstance(displace, OperatorTimes):
            raise CannotSimplify()  # no combined displacement
        return displace * BasisKet(0, hs=ls)

    def local_rule(A, B, Psi):
        B_Psi = B * Psi
        if B_Psi == OperatorTimesKet(B, Psi):
            # the rule for nested products (R014) would undo the factorization
            raise CannotSimplify()
        return OperatorTimes.create(*A) * B_Psi

    _rules = [
        (
            'R001',
            (  # Id * Psi = Psi
                pattern_head(IdentityOperator, Psi),
                lambda Psi: Psi,
            ),
        ),
        (
            'R002',
            (  # 0 * Psi = 0
                pattern_head(ZeroOperator, Psi),
                lambda Psi: ZeroKet,
            ),
        ),
        (
            'R003',
            (pattern_head(A, ZeroKet), lambda A: ZeroKet),  # A * 0 = 0
        ),
        (
            'R004',
            (  # A * v * Psi = v * A * Psi (pull out scalar)
                pattern_head(A, pattern(ScalarTimesKet, v, Psi)),
                lambda A, v, Psi: v * (A * Psi),
            ),
        ),
        (
            'R005',
            (  # |n><m| * |k> = delta_mk * |n>
                pattern_head(
                    pattern(LocalSigma, n, m, hs=ls),
                    pattern(BasisKet, k, hs=ls),
                ),
                lambda ls, n, m, k: KroneckerDelta(
                    BasisKet(m, hs=ls).index, BasisKet(k, hs=ls).index
                )
                * BasisKet(n, hs=ls),
            ),
        ),
        # harmonic oscillator
        (
            'R006',
            (  # a^+ |n> = sqrt(n+1) * |n+1>
                pattern_head(pattern(Create, hs=ls), basisket),
                lambda basisket, ls: sqrt(basisket.index + 1)
                * basisket.next(),
            ),
        ),
        (
            'R007',
            (  # a |n> = sqrt(n) * |n-1>
                pattern_head(pattern(Destroy, hs=ls), basisket),
                lambda basisket, ls: sqrt(basisket.index) * basisket.prev(),
            ),
        ),
        (
            'R008',
            (  # a |alpha> = alpha * |alpha> (eigenstate of annihilator)
                pattern_head(
                    pattern(Destroy, hs=ls),
                    pattern(CoherentStateKet, u, hs=ls),
                ),
                lambda ls, u: u * CoherentStateKet(u, hs=ls),
            ),
        ),
        # spin
        (
            'R009',
            (
                pattern_head(pattern(Jplus, hs=ls), basisket),
                lambda basisket, ls: Jpjmcoeff(basisket.space, basisket.label)
                * basisket.next(),
            ),
        ),
        (
            'R010',
            (
                pattern_head(pattern(Jminus, hs=ls), basisket),
                lambda basisket, ls: Jmjmcoeff(basisket.space, basisket.label)
                * basisket.prev(),
            ),
        ),
        (
            'R011',
            (
                pattern_head(pattern(Jz, hs=ls), basisket),
                lambda basisket, ls: Jzjmcoeff(basisket.space, basisket.label)
                * basisket,
            ),
        ),
        (
            'R012',
            (
                pattern_head(A_local, Psi_tensor),
                lambda A, Psi: act_locally(A, Psi),
            ),
        ),
        (
            'R013',
            (
                pattern_head(A_times, Psi_tensor),
                lambda A, Psi: act_locally_times_tensor(A, Psi),
            ),
        ),
        (
            'R014',
            (
                pattern_head(A, pattern(OperatorTimesKet, B, Psi)),
                lambda A, B, Psi: (
                    (A * B) * Psi
                    if (B * Psi) == OperatorTimesKet(B, Psi)
                    else A * (B * Psi)
                ),
            ),
        ),
        (
            'R015',
            (
                pattern_head(pattern(OperatorTimes, A__, B_local), Psi_local),
                local_rule,
            ),
        ),
        (
            'R016',
            (
                pattern_head(pattern(ScalarTimesOperator, u, A), Psi),
                lambda u, A, Psi: u * (A * Psi),
            ),
        ),
        (
            'R017',
            (
                pattern_head(pattern(Displace, u, hs=ls), basisket),
                displace_ground_state,
            ),
        ),
        (
            'R018',
            (
                pattern_head(
                    pattern(Displace, u, hs=ls),
                    pattern(CoherentStateKet, v, hs=ls),
                ),
                displace_coherent_state,
            ),
        ),
        (
            'R019',
            (
                pattern_head(pattern(Phase, u, hs=ls), basisket),
                lambda ls, u, basisket: _exp(I * u * basisket.index)
                * basisket,
            ),
        ),
        (
            'R020',
            (
                pattern_head(
                    pattern(Phase, u, hs=ls),
                    pattern(CoherentStateKet, v, hs=ls),
                ),
                lambda ls, u, v: CoherentStateKet(v * _exp(I * u), hs=ls),
            ),
        ),
        (
            'R021',
            (
                pattern_head(A, sum),
                lambda A, sum: operator_times_sum(A, sum),
            ),
        ),
    ]
    OperatorTimesKet._rules.update(check_rules_dict(_rules))

    _rules = [
        (
            'R001',
            (
                pattern_head(pattern(ScalarTimesKet, u, Psi), Phi),
                lambda u, Psi, Phi: u * (Psi * Phi),
            ),
        ),
        (
            'R002',
            (
                pattern_head(Psi, pattern(ScalarTimesKet, u, Phi)),
                lambda Psi, u, Phi: u * (Psi * Phi),
            ),
        ),
        (
            'R003',
            (  # delegate to __mul__
                pattern_head(sum, sum2),
                lambda sum, sum2: sum * sum2,
            ),
        ),
        (
            'R004',
            (  # delegate to __mul__
                pattern_head(Psi, sum),
                lambda Psi, sum: Psi * sum,
            ),
        ),
        (
            'R005',
            (  # delegate to __mul__
                pattern_head(sum, Psi),
                lambda sum, Psi: sum * Psi,
            ),
        ),
    ]
    TensorKet._binary_rules.update(check_rules_dict(_rules))

    _rules = [
        # All rules must result in scalars or objects in the TrivialSpace
        ('R001', (pattern_head(Phi, ZeroKet), lambda Phi: Zero)),
        ('R002', (pattern_head(ZeroKet, Phi), lambda Phi: Zero)),
        (
            'R003',
            (
                pattern_head(ket_a, ket_b),
                lambda a, b: KroneckerDelta(a.index, b.index),
            ),
        ),
        ('R004', (pattern_head(Psi_sym, Psi_sym), lambda Psi: One)),
        # we're assuming every KetSymbol is normalized. If we ever want
        # to allow non-normalized states, the best thing to do would be to
        # add a `norm` attribute
        (
            'R005',
            (
                pattern_head(Psi_tensor, Phi_tensor),
                lambda Psi, Phi: tensor_decompose_kets(
                    Psi, Phi, BraKet.create
                ),
            ),
        ),
        (
            'R006',
            (
                pattern_head(pattern(ScalarTimesKet, u, Psi), Phi),
                lambda u, Psi, Phi: u.conjugate() * (Psi.adjoint() * Phi),
            ),
        ),
        (
            'R007',
            (
                pattern_head(pattern(OperatorTimesKet, A, Psi), Phi),
                lambda A, Psi, Phi: (Psi.adjoint() * (A.dag() * Phi)),
            ),
        ),
        (
            'R008',
            (
                pattern_head(Psi, pattern(ScalarTimesKet, u, Phi)),
                lambda Psi, u, Phi: u * (Psi.adjoint() * Phi),
            ),
        ),
        (
            'R009',
            (  # delegate to __mul__
                pattern_head(sum, sum2),
                lambda sum, sum2: Bra.create(sum) * sum2,
            ),
        ),
        (
            'R010',
            (  # delegate to __mul__
                pattern_head(Psi, sum),
                lambda Psi, sum: Bra.create(Psi) * sum,
            ),
        ),
        (
            'R011',
            (  # delegate to __mul__
                pattern_head(sum, Psi),
                lambda sum, Psi: Bra.create(sum) * Psi,
            ),
        ),
        ('R012', (pattern_head(TrivialKet, TrivialKet), lambda: One)),
    ]
    BraKet._rules.update(check_rules_dict(_rules))

    _rules = [
        (
            'R001',
            (
                pattern_head(
                    pattern(BasisKet, m, hs=ls),
                    pattern(BasisKet, n, hs=ls),
                ),
                lambda ls, m, n: LocalSigma(m, n, hs=ls),
            ),
        ),
        (
            'R002',
            (
                pattern_head(pattern(CoherentStateKet, u, hs=ls), Phi),
                lambda ls, u, Phi: (
                    Displace(u, hs=ls) * (BasisKet(0, hs=ls) * Phi.adjoint())
                ),
            ),
        ),
        (
            'R003',
            (
                pattern_head(Phi, pattern(CoherentStateKet, u, hs=ls)),
                lambda ls, u, Phi: (
                    (Phi * BasisKet(0, hs=ls).adjoint()) * Displace(-u, hs=ls)
                ),
            ),
        ),
        (
            'R004',
            (
                pattern_head(Psi_tensor, Phi_tensor),
                lambda Psi, Phi: tensor_decompose_kets(
                    Psi, Phi, KetBra.create
                ),
            ),
        ),
        (
            'R005',
            (
                pattern_head(pattern(OperatorTimesKet, A, Psi), Phi),
                lambda A, Psi, Phi: A * (Psi * Phi.adjoint()),
            ),
        ),
        (
            'R006',
            (
                pattern_head(Psi, pattern(OperatorTimesKet, A, Phi)),
                lambda Psi, A, Phi: (Psi * Phi.adjoint()) * A.adjoint(),
            ),
        ),
        (
            'R007',
            (
                pattern_head(pattern(ScalarTimesKet, u, Psi), Phi),
                lambda u, Psi, Phi: u * (Psi * Phi.adjoint()),
            ),
        ),
        (
            'R008',
            (
                pattern_head(Psi, pattern(ScalarTimesKet, u, Phi)),
                lambda Psi, u, Phi: u.conjugate() * (Psi * Phi.adjoint()),
            ),
        ),
        (
            'R009',
            (  # delegate to __mul__
                pattern_head(sum, sum2),
                lambda sum, sum2: sum * Bra.create(sum2),
            ),
        ),
        (
            'R010',
            (  # delegate to __mul__
                pattern_head(Psi, sum),
                lambda Psi, sum: Psi * Bra.create(sum),
            ),
        ),
        (
            'R011',
            (  # delegate to __mul__
                pattern_head(sum, Psi),
                lambda sum, Psi: sum * Bra.create(Psi),
            ),
        ),
        ('R012', (pattern_head(Psi, ZeroKet), lambda Psi: ZeroOperator)),
        ('R013', (pattern_head(ZeroKet, Psi), lambda Psi: ZeroOperator)),
        (
            'R014',
            (
                pattern_head(TrivialKet, TrivialKet),
                lambda: IdentityOperator,
            ),
        ),
    ]
    KetBra._rules.update(check_rules_dict(_rules))

    def pull_constfactor_from_sum(u, Psi, indranges):
        bound_symbols = set([r.index_symbol for r in indranges])
        if len(u.free_symbols.intersection(bound_symbols)) == 0:
            return u * KetIndexedSum.create(Psi, ranges=indranges)
        else:
            raise CannotSimplify()

    _rules = [
        (
            'R001',
            (  # sum over zero -> zero
                pattern_head(ZeroKet, ranges=indranges),
                lambda indranges: ZeroKet,
            ),
        ),
        (
            'R002',
            (  # pull constant prefactor out of sum
                pattern_head(
                    pattern(ScalarTimesKet, u, Psi), ranges=indranges
                ),
                lambda u, Psi, indranges: pull_constfactor_from_sum(
                    u, Psi, indranges
                ),
            ),
        ),
    ]
    KetIndexedSum._rules.update(check_rules_dict(_rules))


def _algebraic_rules():
    _algebraic_rules_scalar()
    _algebraic_rules_operator()
    _algebraic_rules_superop()
    _algebraic_rules_state()


_algebraic_rules()
