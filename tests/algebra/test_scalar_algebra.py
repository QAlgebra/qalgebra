import operator
from fractions import Fraction
from itertools import permutations

import numpy as np
import pytest
import sympy
from sympy import Abs
from sympy import Basic as SympyBasic
from sympy import I, IndexedBase
from sympy import KroneckerDelta as SympyKroneckerDelta
from sympy import Rational, SympifyError, sign
from sympy import sqrt as sympy_sqrt
from sympy import symbols, sympify
from sympy import zoo as sympy_infinity

from qalgebra import (
    BasisKet,
    Bra,
    BraKet,
    FockIndex,
    IdxSym,
    IndexOverRange,
    KetIndexedSum,
    KetSymbol,
    KroneckerDelta,
    LocalSpace,
    Matrix,
    OperatorSymbol,
    ScalarTimesOperator,
    Sum,
    ZeroKet,
    ZeroOperator,
)
from qalgebra.core.scalar_algebra import (
    One,
    Scalar,
    ScalarDerivative,
    ScalarExpression,
    ScalarIndexedSum,
    ScalarPlus,
    ScalarPower,
    ScalarTimes,
    ScalarValue,
    Zero,
    sqrt,
)


@pytest.fixture
def braket():
    """An example symbolic braket"""
    Psi = KetSymbol("Psi", hs=0)
    Phi = KetSymbol("Phi", hs=0)
    res = BraKet.create(Psi, Phi)
    assert isinstance(res, ScalarExpression)
    return res


@pytest.fixture
def a_b_c(braket):
    """Three example scalars for testing algebraic properties"""
    a = braket
    b = ScalarValue(symbols('b'))
    c = ScalarValue(symbols('c'))
    return (a, b, c)


def test_algebraic_properties(a_b_c):
    """Test the basic algebraic properties.

    This is commutativity, associativity, inverse and neutral element of
    summation and multiplicatin, the distributive law, and an involution
    (complex conjugate) with distributivity over sums and products
    """
    # TODO: The same test with a = ScalarValue(symbols('a')) is part of the
    # docs

    a, b, c = a_b_c

    # associativity of summation
    assert a + (b + c) == (a + b) + c
    # commutativity of summation
    assert a * b == b * a
    # neutral element of summation
    assert a + Zero == a + 0 == a
    # inverse of summation
    assert a + (-a) == Zero == 0
    # associativity of product
    assert a * (b * c) == (a * b) * c
    # neutral element of product
    assert a * One == a * 1 == a
    # inverse of product
    assert a * (1 / a) == One == 1
    # distributivity
    assert (a * (b + c)).expand() == a * b + a * c
    assert ((a + b) * c).expand() == a * c + b * c
    assert a.conjugate().conjugate() == a
    # distributivity of involution of sum
    assert (a + b).conjugate().expand() == a.conjugate() + b.conjugate()
    # distributivity of involution of product
    assert (a * b).conjugate() == a.conjugate() * b.conjugate()


def test_scalar_numeric_methods(braket):
    """Test all of the numerical magic methods for scalars"""
    three = ScalarValue(3)
    two = ScalarValue(2)
    spOne = sympify(1)
    spZero = sympify(0)
    spHalf = spOne / 2
    assert three == 3
    assert three == three
    assert three != symbols('alpha')
    assert three <= 3
    assert three <= ScalarValue(4)
    assert three >= 3
    assert three >= ScalarValue(2)
    assert three < 3.1
    assert three < ScalarValue(4)
    assert three > ScalarValue(2)
    assert three == sympify(3)
    assert three <= sympify(3)
    assert three >= sympify(3)
    assert three < sympify(3.1)
    assert three > sympify(2.9)
    with pytest.raises(TypeError):
        assert three < symbols('alpha')
    with pytest.raises(TypeError):
        assert three <= symbols('alpha')
    with pytest.raises(TypeError):
        assert three > symbols('alpha')
    with pytest.raises(TypeError):
        assert three >= symbols('alpha')
    assert hash(three) == hash(3)
    v = -three
    assert v == -3
    assert isinstance(v, ScalarValue)
    v = three + 1
    assert v == 4
    assert isinstance(v, ScalarValue)
    v = three + two
    assert v == 5
    assert isinstance(v, ScalarValue)
    v = three + Zero
    assert v is three
    assert three + spZero == three
    v = three + One
    assert v == 4
    assert isinstance(v, ScalarValue)
    assert three + spOne == 4
    v = abs(ScalarValue(-3))
    assert v == 3
    assert isinstance(v, ScalarValue)
    v = three - 4
    assert v == -1
    assert isinstance(v, ScalarValue)
    v = three - two
    assert v == 1
    assert v is One
    v = three - Zero
    assert v is three
    assert three - spZero == three
    v = three - One
    assert v == 2
    assert isinstance(v, ScalarValue)
    assert three - spOne == 2
    v = three * 2
    assert v == 6
    assert isinstance(v, ScalarValue)
    v = three * two
    assert v == 6
    assert isinstance(v, ScalarValue)
    v = three * Zero
    assert v == 0
    assert v is Zero
    assert three * spZero is Zero
    v = three * One
    assert v is three
    assert three * spOne == three
    v = three // 2
    assert v is One
    assert ScalarValue(3.5) // 1 == 3.0
    v = three // two
    assert v is One
    v = three // One
    assert v == three
    assert three // spOne == three
    with pytest.raises(ZeroDivisionError):
        v = three // Zero
    with pytest.raises(ZeroDivisionError):
        v = three // spZero
    with pytest.raises(ZeroDivisionError):
        v = three // 0
    v = three / 2
    assert v == 3 / 2
    assert isinstance(v, ScalarValue)
    v = three / two
    assert v == 3 / 2
    assert isinstance(v, ScalarValue)
    v = three / One
    assert v is three
    assert three / spOne == three
    with pytest.raises(ZeroDivisionError):
        v = three / Zero
    with pytest.raises(ZeroDivisionError):
        v = three / spZero
    with pytest.raises(ZeroDivisionError):
        v = three / 0
    v = three % 2
    assert v is One
    assert three % 0.2 == 3 % 0.2
    v = three % two
    assert v is One
    v = three % One
    assert v is Zero
    assert three % spOne is Zero
    with pytest.raises(ZeroDivisionError):
        v = three % Zero
    with pytest.raises(ZeroDivisionError):
        v = three % spZero
    with pytest.raises(ZeroDivisionError):
        v = three % 0
    v = three**2
    assert v == 9
    assert isinstance(v, ScalarValue)
    v = three**two
    assert v == 9
    assert isinstance(v, ScalarValue)
    v = three**One
    assert v is three
    assert three**spOne == three
    v = three**Zero
    assert v is One
    assert three**spZero is One
    v = 1 + three
    assert v == 4
    assert isinstance(v, ScalarValue)
    v = two + three
    assert v == 5
    assert isinstance(v, ScalarValue)
    v = sympify(2) + three
    assert v == 5
    assert isinstance(v, SympyBasic)
    v = 2.0 + three
    assert v == 5
    assert isinstance(v, ScalarValue)
    v = Zero + three
    assert v is three
    with pytest.raises(TypeError):
        None + three
    assert spZero + three == three
    v = One + three
    assert v == 4
    assert isinstance(v, ScalarValue)
    assert spOne + three == 4
    v = 1 - three
    assert v == -2
    assert isinstance(v, ScalarValue)
    v = two - three
    assert v == -1
    assert isinstance(v, ScalarValue)
    v = 2.0 - three
    assert v == -1
    assert isinstance(v, ScalarValue)
    v = sympify(2) - three
    assert v == -1
    assert isinstance(v, SympyBasic)
    v = Zero - three
    assert v == -3
    assert isinstance(v, ScalarValue)
    with pytest.raises(TypeError):
        None - three
    assert spZero - three == -3
    v = One - three
    assert v == -2
    assert isinstance(v, ScalarValue)
    assert spOne - three == -2
    v = 2 * three
    assert v == 6
    assert isinstance(v, ScalarValue)
    v = Zero * three
    assert v == 0
    assert v is Zero
    v = spZero * three
    assert v == Zero
    assert isinstance(v, SympyBasic)
    v = One * three
    assert v is three
    assert spOne * three == three
    with pytest.raises(TypeError):
        None * three
    v = 2 // three
    assert v is Zero
    v = two // three
    assert v is Zero
    v = One // three
    assert v is Zero
    v = spOne // three
    assert v == Zero
    assert isinstance(v, SympyBasic)
    v = Zero // three
    assert v is Zero
    v = spZero // three
    assert v == Zero
    assert isinstance(v, SympyBasic)
    v = 1 // three
    assert v is Zero
    with pytest.raises(TypeError):
        None // three
    v = 2 / three
    assert float(v) == 2 / 3
    assert v == Rational(2, 3)
    assert isinstance(v, ScalarValue)
    v = two / three
    assert v == 2 / 3
    assert isinstance(v, ScalarValue)
    v = One / three
    assert v == 1 / 3
    assert isinstance(v, ScalarValue)
    v = 1 / three
    assert v == Rational(1, 3)
    assert isinstance(v, ScalarValue)
    assert float(spOne / three) == 1 / 3
    v = Zero / three
    assert v is Zero
    v = spZero / three
    assert v == Zero
    assert isinstance(v, SympyBasic)
    with pytest.raises(TypeError):
        None / three
    v = 2**three
    assert v == 8
    assert isinstance(v, ScalarValue)
    v = 0**three
    assert v is Zero
    v = two**three
    assert v == 8
    assert isinstance(v, ScalarValue)
    v = One**three
    assert v is One
    with pytest.raises(TypeError):
        None**three
    v = 1**three
    assert v is One
    v = One**spHalf
    assert v is One
    v = spOne**three
    assert v == One
    assert isinstance(v, SympyBasic)
    v = Zero**three
    assert v is Zero
    v = spZero**three
    assert v == Zero
    assert isinstance(v, SympyBasic)
    v = complex(three)
    assert v == 3 + 0j
    assert isinstance(v, complex)
    v = int(ScalarValue(3.45))
    assert v == 3
    assert isinstance(v, int)
    v = float(three)
    assert v == 3.0
    assert isinstance(v, float)
    assert Zero == 0
    assert Zero != symbols('alpha')
    assert Zero <= One
    assert Zero <= three
    assert Zero >= Zero
    assert Zero >= -three
    assert Zero < One
    assert Zero < three
    assert Zero > -One
    assert Zero > -three
    assert Zero == spZero
    assert Zero <= spZero
    assert Zero >= spZero
    assert Zero < spOne
    assert Zero > -spOne
    with pytest.raises(TypeError):
        assert Zero < symbols('alpha')
    with pytest.raises(TypeError):
        assert Zero <= symbols('alpha')
    with pytest.raises(TypeError):
        assert Zero > symbols('alpha')
    with pytest.raises(TypeError):
        assert Zero >= symbols('alpha')
    assert hash(Zero) == hash(0)
    assert abs(Zero) is Zero
    assert abs(One) is One
    assert abs(ScalarValue(-1)) is One
    assert -Zero is Zero
    v = -One
    assert v == -1
    assert isinstance(v, ScalarValue)
    assert Zero + One is One
    assert One + Zero is One
    assert Zero + Zero is Zero
    assert Zero - Zero is Zero
    assert One + One == 2
    assert One - One is Zero
    v = Zero + 2
    assert v == 2
    assert isinstance(v, ScalarValue)
    v = Zero - One
    assert v == -1
    assert isinstance(v, ScalarValue)
    v = Zero - 5
    assert v == -5
    assert isinstance(v, ScalarValue)
    v = 2 + Zero
    assert v == 2
    assert isinstance(v, ScalarValue)
    v = 2 - Zero
    assert v == 2
    assert isinstance(v, ScalarValue)
    v = sympify(2) + Zero
    assert v == 2
    assert isinstance(v, SympyBasic)
    v = sympify(2) - Zero
    assert v == 2
    assert isinstance(v, SympyBasic)
    v = One + 2
    assert v == 3
    assert isinstance(v, ScalarValue)
    v = 2 + One
    assert v == 3
    assert isinstance(v, ScalarValue)
    v = 2 - One
    assert v is One
    v = 3 - One
    assert v == 2
    assert isinstance(v, ScalarValue)
    v = One - 3
    assert v == -2
    assert isinstance(v, ScalarValue)
    v = sympify(2) + One
    assert v == 3
    assert isinstance(v, SympyBasic)
    v = sympify(2) - One
    assert v == 1
    assert isinstance(v, SympyBasic)
    v = sympify(3) - One
    assert v == 2
    assert isinstance(v, SympyBasic)
    with pytest.raises(TypeError):
        None + Zero
    with pytest.raises(TypeError):
        None - Zero
    with pytest.raises(TypeError):
        None + One
    with pytest.raises(TypeError):
        None - One
    alpha = symbols('alpha')
    assert Zero * alpha is Zero
    v = alpha * Zero
    assert v == Zero
    assert isinstance(v, SympyBasic)
    assert 3 * Zero is Zero
    with pytest.raises(TypeError):
        None * Zero
    assert Zero * alpha is Zero
    assert Zero // 3 is Zero
    assert One // 1 is One
    assert One / 1 is One
    assert One == 1
    assert One != symbols('alpha')
    assert One <= One
    assert One <= three
    assert One >= Zero
    assert One >= -three
    assert One < three
    assert One > -three
    assert One == spOne
    assert One <= spOne
    assert One >= spOne
    assert One < sympify(3)
    assert One > -sympify(3)
    with pytest.raises(TypeError):
        assert One < symbols('alpha')
    with pytest.raises(TypeError):
        assert One <= symbols('alpha')
    with pytest.raises(TypeError):
        assert One > symbols('alpha')
    with pytest.raises(TypeError):
        assert One >= symbols('alpha')
    with pytest.raises(ZeroDivisionError):
        One // 0
    with pytest.raises(ZeroDivisionError):
        One / 0
    with pytest.raises(TypeError):
        One // None
    with pytest.raises(TypeError):
        One / None
    with pytest.raises(ZeroDivisionError):
        3 // Zero
    with pytest.raises(TypeError):
        Zero // None
    with pytest.raises(TypeError):
        None // Zero
    assert Zero / 3 is Zero
    with pytest.raises(TypeError):
        Zero / None
    assert Zero % 3 is Zero
    assert Zero % three is Zero
    with pytest.raises(TypeError):
        assert Zero % None
    assert One % 3 is One
    assert One % three is One
    assert three % One is Zero
    assert 3 % One is Zero
    with pytest.raises(TypeError):
        None % 3
    v = sympify(3) % One
    assert v == 0
    assert isinstance(v, SympyBasic)
    with pytest.raises(TypeError):
        assert One % None
    with pytest.raises(TypeError):
        assert None % One
    assert Zero**2 is Zero
    assert Zero**spHalf is Zero
    with pytest.raises(TypeError):
        Zero**None
    with pytest.raises(ZeroDivisionError):
        v = Zero**-1
    with pytest.raises(ZeroDivisionError):
        v = 1 / Zero
    v = spOne / Zero
    assert v == sympy_infinity
    with pytest.raises(ZeroDivisionError):
        v = 1 / Zero
    assert One - Zero is One
    assert Zero * One is Zero
    assert One * Zero is Zero
    with pytest.raises(ZeroDivisionError):
        v = 3 / Zero
    with pytest.raises(ZeroDivisionError):
        v = 3 % Zero
    v = 3 / One
    assert v == 3
    assert isinstance(v, ScalarValue)
    v = 3 % One
    assert v is Zero
    v = 1 % three
    assert v is One
    v = spOne % three
    assert v == 1
    assert isinstance(v, SympyBasic)
    v = sympify(2) % three
    assert v == 2
    with pytest.raises(TypeError):
        None % three
    assert 3**Zero is One
    v = 3**One
    assert v == 3
    assert isinstance(v, ScalarValue)
    v = complex(Zero)
    assert v == 0j
    assert isinstance(v, complex)
    v = int(Zero)
    assert v == 0
    assert isinstance(v, int)
    v = float(Zero)
    assert v == 0.0
    assert isinstance(v, float)
    v = complex(One)
    assert v == 1 + 0j
    assert isinstance(v, complex)
    v = int(One)
    assert v == 1
    assert isinstance(v, int)
    v = float(One)
    assert v == 1.0
    assert isinstance(v, float)
    assert braket**Zero is One
    assert braket**0 is One
    assert braket**One is braket
    assert braket**1 is braket
    v = 1 / braket
    assert v == braket ** (-1)
    assert isinstance(v, ScalarPower)
    assert v.base == braket
    assert v.exp == -1
    v = three * braket
    assert isinstance(v, ScalarTimes)
    assert v == braket * 3
    assert v == braket * sympify(3)
    assert v == 3 * braket
    assert v == sympify(3) * braket
    assert braket * One is braket
    assert braket * Zero is Zero
    assert One * braket is braket
    assert Zero * braket is Zero
    assert spOne * braket is braket
    assert spZero * braket is Zero
    with pytest.raises(TypeError):
        braket // 3
    with pytest.raises(TypeError):
        braket % 3
    with pytest.raises(TypeError):
        1 // braket
    with pytest.raises(TypeError):
        3 % braket
    v = 3**braket
    assert isinstance(v, ScalarPower)
    assert v == three**braket == ScalarPower.create(3, braket)
    assert 0**braket is Zero
    assert 1**braket is One
    assert spZero**braket is Zero
    assert spOne**braket is One
    assert One**braket is One
    assert 0 // braket is Zero
    assert 0 / braket is Zero
    assert 0 % braket is Zero
    with pytest.raises(ZeroDivisionError):
        assert 0 / Zero
    with pytest.raises(ZeroDivisionError):
        assert 0 / ScalarValue.create(0)
    with pytest.raises(ZeroDivisionError):
        assert 0 / ScalarValue(0)
    A = OperatorSymbol('A', hs=0)
    v = A / braket
    assert isinstance(v, ScalarTimesOperator)
    assert v.coeff == braket**-1
    assert v.term == A
    with pytest.raises(TypeError):
        v = None / braket
    assert braket / three == (1 / three) * braket == (spOne / 3) * braket
    assert braket / 3 == (1 / three) * braket
    v = braket / 0.25
    assert v == 4 * braket  # 0.25 and 4 are exact floats
    assert braket / sympify(3) == (1 / three) * braket
    assert 3 / braket == 3 * braket**-1
    assert three / braket == 3 * braket**-1
    assert spOne / braket == braket**-1
    braket2 = BraKet.create(KetSymbol("Chi", hs=0), KetSymbol("Psi", hs=0))
    v = braket / braket2
    assert v == braket * braket2**-1
    with pytest.raises(ZeroDivisionError):
        braket / Zero
    with pytest.raises(ZeroDivisionError):
        braket / 0
    with pytest.raises(ZeroDivisionError):
        braket / sympify(0)
    assert braket / braket is One
    with pytest.raises(TypeError):
        braket / None
    v = 1 + braket
    assert v == braket + 1
    assert isinstance(v, Scalar)
    v = One + braket
    assert v == braket + One
    assert isinstance(v, Scalar)
    assert Zero + braket is braket
    assert spZero + braket is braket
    assert braket + Zero is braket
    assert braket + spZero is braket
    assert 0 + braket is braket
    assert braket + 0 is braket
    assert (-1) * braket == -braket
    assert Zero - braket == -braket
    assert spZero - braket == -braket
    assert braket - Zero is braket
    assert braket - spZero is braket
    assert 0 - braket == -braket
    assert braket - 0 is braket
    assert sympify(3) - braket == 3 - braket


def test_scalar_times_expr_conversion(braket):
    """Test that the coefficient in ScalarTimesQuantumExpression is a Scalar,
    and that Scalar times QuantumExpression is ScalarTimesQantumExpression"""
    # We test with with a ScalarTimesOperator, but this will work for any
    # ScalarTimesQuantumExpression
    A = OperatorSymbol("A", hs=0)
    alpha = symbols('alpha')
    for coeff in (0.5, alpha / 2, braket, ScalarValue.create(alpha)):
        for expr in (coeff * A, A * coeff):
            assert isinstance(expr, ScalarTimesOperator)
            assert isinstance(expr.coeff, Scalar)
            assert expr.coeff == coeff
    assert One * A == A
    assert A * One == A
    assert Zero * A is ZeroOperator
    assert A * Zero is ZeroOperator


def test_scalar_plus(braket):
    """Test instantiation of a ScalarPlus expression"""
    expr = 1 + braket
    assert expr == ScalarPlus(ScalarValue(1), braket)
    assert expr.operands == (1, braket)
    assert expr == ScalarPlus.create(braket, ScalarValue(1))
    assert expr == braket + 1

    alpha = symbols('alpha')
    expr = braket - alpha
    assert expr == ScalarPlus(ScalarValue(-alpha), braket)
    assert expr == ScalarPlus.create(braket, ScalarValue(-alpha))

    expr = alpha - braket
    assert expr == ScalarPlus(
        ScalarValue(alpha), ScalarTimes(ScalarValue(-1), braket)
    )
    assert expr == ScalarPlus.create(-braket, alpha)

    expr = braket + braket
    assert expr == ScalarTimes(ScalarValue(2), braket)

    expr = ScalarPlus.create(1, braket, 3)
    assert expr == 4 + braket

    expr = ScalarPlus.create(1, 2, 3)
    assert expr == ScalarValue(6)

    expr = ScalarPlus.create(1, braket, -1)
    assert expr == braket

    expr = ScalarPlus.create(1, braket, -1, 3 * braket)
    assert expr == 4 * braket

    expr = ScalarPlus.create(1, braket, alpha)
    assert expr == (1 + alpha) + braket

    expr = ScalarPlus.create(ScalarValue(1), braket, ScalarValue(alpha))
    assert expr == (1 + alpha) + braket


def test_scalar_plus_combine_numbers(braket):
    """Test that all numbers in a sum are combined, including One"""
    alpha = symbols('alpha')
    expr = (1 + braket) + 3
    assert expr == braket + 4
    assert expr.operands == (4, braket)
    assert (3 + braket) + 1 == braket + 4
    assert (1 + braket) - 1 is braket
    assert (1 + braket) - 2 == braket - 1
    assert (1 + braket) + 0.5 == braket + 1.5
    assert (1 + braket) + alpha == braket + (1 + alpha)
    assert (1 + braket) + (2 + braket) == 2 * braket + 3
    assert ScalarPlus.create(One, braket, Zero, ScalarValue(3)) == braket + 4
    assert ScalarPlus.create(One, One, ScalarValue(-2)) is Zero


def test_scalar_times(braket):
    """Test instantiation of a ScalarTimes expression"""
    expr = 2 * braket
    assert expr == ScalarTimes(ScalarValue(2), braket)
    assert expr == ScalarTimes.create(ScalarValue(2), braket)
    assert expr == braket * 2

    expr = ScalarTimes.create(2, braket, 2)
    assert expr == 4 * braket

    half = sympify(1) / 2
    expr = ScalarTimes.create(2, braket, half)
    assert expr == braket

    expr = braket / 2
    assert expr == ScalarTimes(ScalarValue(half), braket)


def test_scalar_power(braket):
    """Test instantiation of a ScalarPower expression"""
    expr = braket * braket
    assert expr == ScalarPower(braket, ScalarValue(2))

    expr = braket**5
    assert expr == ScalarPower(braket, ScalarValue(5))

    expr = (1 + braket) ** 5
    assert expr == ScalarPower(ScalarPlus(One, braket), ScalarValue(5))

    expr = 2 / braket
    assert expr == ScalarTimes(
        ScalarValue(2), ScalarPower(braket, ScalarValue(-1))
    )

    assert braket**0 is One
    assert braket**1 == braket


def test_scalar_power_reflected(braket):
    """Test a power with a scalar expression as the exponent"""
    x = symbols('x')
    i = IdxSym('i')
    bra = Bra(KetSymbol('Psi', hs=0))
    for exp in (
        braket,
        2 * braket,
        braket**x,
        Sum(i, 1, 3)(bra * KetSymbol('Phi', i, hs=0)),
    ):
        for base in (2, 0.5, 1j, np.int64(2), np.float64(0.5), x, sympify(2)):
            for b in (base, ScalarValue.create(base)):
                expr = b**exp
                assert isinstance(expr, ScalarPower)
                assert expr == ScalarPower.create(base, exp)
                assert expr.base == base
                assert expr.exp == exp
        assert 1**exp is One
    assert x ** (1 + braket) == x * x**braket
    for base in (KetSymbol('Psi', hs=0), OperatorSymbol('A', hs=0), 'x'):
        with pytest.raises(TypeError):
            base**braket


def test_scalar_power_of_zero_and_one(braket):
    """Test that a power is evaluated if the base becomes zero or one"""
    x, z = symbols('x, z')
    half = sympify(1) / 2
    for exp in (half, 3, -1, z, braket):
        assert ((1 + x * braket) ** exp).substitute({x: 0}) is One
        assert ScalarPower.create(1, exp) is One
    for exp in (half, 3, 0.5):
        assert ((x * braket) ** exp).substitute({x: 0}) is Zero
        assert ScalarPower.create(0, exp) is Zero
    assert ScalarPower.create(0, z) == 0**z
    expr = ScalarPower.create(0, braket)
    assert expr == ScalarPower(Zero, braket)
    for exp in (-1, -2.5):
        with pytest.raises(ZeroDivisionError):
            ((x + x * braket) ** exp).substitute({x: 0})


def test_power_of_scalar_power(braket):
    """Test that the exponents of nested powers are only multiplied if this is
    correct for any complex base"""
    half = sympify(1) / 2
    z = symbols('z')
    n = symbols('n', integer=True)
    braket2 = BraKet.create(KetSymbol("Psi", hs=0), KetSymbol("Chi", hs=0))

    for outer in (half, -half, 0.5, z, braket2):
        for inner in (2, -1, 3, sympify(1.5), z, 1 + I, braket2):
            expr = (braket**inner) ** outer
            assert expr == ScalarPower(
                ScalarPower(braket, ScalarValue.create(inner)),
                ScalarValue.create(outer),
            )
    assert sqrt(braket**2) != braket
    assert ScalarPower.create(2, braket) ** 2 == ScalarPower.create(
        2, 2 * braket
    )
    assert sqrt((braket * braket2) ** 2) != braket * braket2
    assert sqrt(braket**2).substitute({braket: ScalarValue(-3)}) == 3
    assert (1 / braket) ** half != 1 / sqrt(braket)

    # The outer exponent is an integer
    assert sqrt(braket**2) ** 2 == braket**2
    assert sqrt(braket) ** 2 == braket
    assert sqrt(braket) ** 2.0 == braket
    assert sqrt(braket) ** sympify(2.0) == braket
    assert (braket**z) ** -2 == braket ** (-2 * z)
    assert (braket**z) ** n == braket ** (n * z)
    assert 1 / (1 / braket) == braket

    # The real part of the exponent is between -1 and 1
    assert sqrt(sqrt(braket)) == braket ** (half**2)
    assert (1 / sqrt(braket)) ** z == braket ** (-z / 2)


def test_scalar_times_canonical_form(braket):
    """Test that the form of a product of scalars does not depend on the order
    and grouping of the factors"""
    half = sympify(1) / 2
    x, z = symbols('x, z')
    n = symbols('n', integer=True)
    i = IdxSym('i')
    p = braket
    q = BraKet.create(KetSymbol("Psi", hs=0), KetSymbol("Chi", hs=0))
    r = BraKet.create(KetSymbol("Phi", hs=0), KetSymbol("Chi", hs=0))

    for factors in (
        (p, p, q),
        (q, r, q),
        (p, q, 1 / p),
        (p**2, q, 1 / p, r),
        (p**half, p**half, q),
        (p, 1 / sqrt(p), q, sqrt(p)),
        (p**z, p, q, p**-z),
        (p**q, p, 1 / p**q, q),
        (2, p, x, q, p, half),
        (1 + p, q, 1 + p, p),
        (1 + p, 1 / (1 + p), 2 * p, x),
        (1 + p, 2, 1 / (1 + p), x),
        (2 * p, x * p, 1 / (p * q), 3),
        (sqrt(p * q), sqrt(p * q), sqrt(p * q), r),
        (sqrt(p * q), p, q, 1 / sqrt(p * q)),
        (sqrt(p * q), 1 / p, 1 / q, r),
        (sqrt(p * q), sqrt(p * r), 1 / p, 1 / q, 1 / r),
        (sqrt(p * q), (p * q) ** z, (p * q) ** (half - z)),
        (sqrt(2 * p), sqrt(2 * p), 1 / p, x),
        (sqrt(x * p), sqrt(x * p), 1 / sqrt(x * p), 1 / p),
        (sqrt(p**2), sqrt(p**2), 1 / p, sqrt(p**2)),
        (sqrt(1 / p), sqrt(1 / p), p, 1 / sqrt(1 / p)),
        (sqrt(sqrt(p * q) * r), sqrt(sqrt(p * q) * r), 1 / p, 1 / r),
        (ScalarPower.create(x, p), ScalarPower.create(x, 1 - p), 1 / x),
        (Sum(i, 0, 2)(ScalarValue(x**i)), p, q, p),
    ):
        expected = ScalarTimes.create(*factors)
        assert expected.create(*expected.args) == expected
        for a, b, c, *rest in permutations(factors):
            assert ScalarTimes.create(a, b, c, *rest) == expected
            d = ScalarTimes.create(*rest)
            assert (a * b) * (c * d) == expected
            assert a * (b * (c * d)) == expected
            assert ((a * b) * c) * d == expected

    assert p * (p * q) == p**2 * q
    assert p * (p * q) - q * p**2 is Zero
    assert p * q / p == q
    assert p ** sympify(2.0) == p**2.0 == p**2
    assert p ** sympify(1.5) * p**0.5 == p**2
    assert (2 * p * q) ** 2 == 4 * p**2 * q**2
    assert 1 / (p * q) == (1 / p) * (1 / q)
    assert (p * q) ** n == p**n * q**n
    assert sqrt(p * q) ** 3 == p * q * sqrt(p * q)
    assert p * q / sqrt(p * q) == sqrt(p * q)
    assert 1 / sqrt(p * q) == ScalarPower(p * q, ScalarValue(-half))


def test_expand_scalar_power(braket):
    """Test that `expand` multiplies out the power of a sum"""
    x = symbols('x')
    braket2 = BraKet.create(KetSymbol("Psi", hs=0), KetSymbol("Chi", hs=0))
    sum2 = braket + braket2

    expr = (sum2 * sum2).expand()
    assert expr == braket**2 + 2 * braket * braket2 + braket2**2
    assert (sum2 * (braket - braket2)).expand() == braket**2 - braket2**2
    assert ((braket + x) ** 2).expand() == braket**2 + 2 * x * braket + x**2
    assert (sum2**3).expand() == (sum2 * sum2**2).expand()
    assert (sum2**3).expand() == (sum2 * expr).expand()
    assert ((braket * sum2 - braket * braket2) ** 2).expand() == braket**4

    for expr in (braket**2, sqrt(sum2), 1 / sum2, sum2**x):
        assert expr.expand() == expr


def test_scalar_indexed_sum(braket):
    """Test instantiation and behavior of a ScalarIndexedSum"""
    i = IdxSym('i')
    ip = i.prime
    ipp = ip.prime
    alpha = IndexedBase('alpha')
    a = symbols('a')
    hs = LocalSpace(0)
    ket_sum = KetIndexedSum(
        alpha[1, i] * BasisKet(FockIndex(i), hs=hs),
        ranges=(IndexOverRange(i, 1, 2),),
    )
    bra = KetSymbol('Psi', hs=hs).dag()
    expr = bra * ket_sum
    half = sympify(1) / 2
    assert isinstance(expr, ScalarIndexedSum)
    assert isinstance(expr.term, ScalarTimes)
    assert expr.term == bra * ket_sum.term
    assert expr.ranges == ket_sum.ranges
    assert expr.doit() == (
        alpha[1, 1] * bra * BasisKet(1, hs=hs)
        + alpha[1, 2] * bra * BasisKet(2, hs=hs)
    )

    expr = ScalarIndexedSum.create(i, ranges=(IndexOverRange(i, 1, 2),))
    assert expr == ScalarIndexedSum(i, ranges=(IndexOverRange(i, 1, 2),))
    assert isinstance(expr.doit(), ScalarValue)
    assert expr.doit() == 3

    assert expr.real == expr
    assert expr.imag == Zero
    assert expr.conjugate() == expr

    assert 3 * expr == expr * 3 == Sum(i, 1, 2)(3 * i)
    assert a * expr == expr * a == Sum(i, 1, 2)(a * i)
    assert braket * expr == ScalarTimes(braket, Sum(i, 1, 2)(i))
    assert expr * braket == ScalarTimes(braket, Sum(i, 1, 2)(i))
    assert (2 * i) * expr == 2 * expr * i
    assert (2 * i) * expr == Sum(ip, 1, 2)(2 * i * ip)

    assert expr * expr == ScalarIndexedSum(
        ScalarValue(i * ip),
        ranges=(IndexOverRange(i, 1, 2), IndexOverRange(ip, 1, 2)),
    )

    sum3 = expr**3
    assert sum3 == ScalarIndexedSum(
        ScalarValue(i * ip * ipp),
        ranges=(
            IndexOverRange(i, 1, 2),
            IndexOverRange(ip, 1, 2),
            IndexOverRange(ipp, 1, 2),
        ),
    )

    assert expr**0 is One
    assert expr**1 is expr
    assert (expr**alpha).exp == alpha
    assert expr**-1 == 1 / expr
    assert (1 / expr).exp == -1
    assert (expr**-alpha).exp == -alpha

    sqrt_sum = sqrt(expr)
    assert sqrt_sum == ScalarPower(expr, ScalarValue(half))

    expr = ScalarIndexedSum.create(I * i, ranges=(IndexOverRange(i, 1, 2),))
    assert expr.real == Zero
    assert expr.imag == ScalarIndexedSum.create(
        i, ranges=(IndexOverRange(i, 1, 2),)
    )
    assert expr.conjugate() == -expr


def test_substitute_exponent_of_scalar_indexed_sum(braket):
    """Test that the power of a sum has the same form if the exponent or the
    base results from a substitution"""
    i = IdxSym('i')
    m = symbols('m')
    for s in (Sum(i, 0, 2)(i * braket), 2 * Sum(i, 0, 2)(i * braket)):
        for n in (2, 3, -1, -2, 2.0, sympify(2.0), ScalarValue(-2)):
            expected = s**n
            assert (s**m).substitute({m: n}) == expected
            assert ScalarPower.create(s, n) == expected
            assert (braket**n).substitute({braket: s}) == expected
            assert ((s**m) * braket).substitute({m: n}) == expected * braket
        assert isinstance(s**2, ScalarIndexedSum)
        assert (s**m).substitute({m: 0}) is One
        assert (s**m).substitute({m: 1}) == s
        for exp in (sympify(1) / 2, symbols('n', integer=True)):
            power = (s**m).substitute({m: exp})
            assert power == ScalarPower(s, ScalarValue(exp))


def test_scalar_indexed_sum_times_free_index():
    """Test that a product does not capture a free index in the scalar factor"""
    i = IdxSym('i')
    j = IdxSym('j')
    alpha = IndexedBase('alpha')
    sum_i = Sum(i, 1, 2)(ScalarValue(alpha[i]))
    for factor in (i, 2 * i, 1 / i, alpha[i], i * i.prime, j):
        expected = factor * (alpha[1] + alpha[2])
        for expr in (factor * sum_i, sum_i * factor):
            assert isinstance(expr, ScalarIndexedSum)
            assert expr.bound_symbols.isdisjoint(factor.free_symbols)
            assert factor.free_symbols <= expr.free_symbols
            assert sympy.expand(expr.doit().val - expected) == 0


def test_scalar_indexed_sum_repeated_index():
    """Test that renaming an index does not result in an index or a free symbol
    that is already in use"""
    i = IdxSym('i')
    s = Sum(i, 0, 2)(i)

    expr = (i.prime * s) * i
    assert expr == Sum(i.prime.prime, 0, 2)(i * i.prime * i.prime.prime)
    assert expr.doit() == 3 * i * i.prime

    expr = (s * s) * i
    assert len(expr.ranges) == 2
    assert expr.free_symbols == {i}
    assert expr.doit() == 9 * i


def test_sqrt(braket):
    """Test QAlgebra's scalar sqrt"""
    half = sympify(1) / 2
    expr = sqrt(braket)
    assert expr == ScalarPower(braket, ScalarValue(half))

    expr = 1 / sqrt(braket)
    assert expr == ScalarPower(braket, ScalarValue(-half))

    braket_abssq = braket * braket.dag()
    expr = sqrt(braket_abssq)
    assert expr**2 == braket_abssq

    assert sqrt(half) == sympy_sqrt(half)
    assert isinstance(sqrt(half), ScalarValue)
    v = sqrt(ScalarValue(half))
    assert isinstance(v, ScalarValue)
    assert v == sympy_sqrt(half)
    v = sqrt(2)
    assert v == sympy_sqrt(2)
    assert isinstance(v, ScalarValue)
    v = sqrt(0.5)
    assert v == np.sqrt(0.5)
    assert isinstance(v, ScalarValue)
    for v in (sqrt(-4.0), sqrt(np.float64(-4)), sqrt(ScalarValue(-4.0))):
        assert isinstance(v, ScalarValue)
        assert v == 2j
    assert sqrt(-1) == sqrt(-One) == sqrt(-sympify(1)) == ScalarValue(I)
    assert isinstance(sqrt(-1), ScalarValue)
    assert sqrt(One) is One
    assert sqrt(sympify(1)) is One
    assert sqrt(Zero) is Zero
    assert sqrt(sympify(0)) is Zero
    with pytest.raises(TypeError):
        assert sqrt(None) is Zero


def test_sympify_scalar(braket):
    """Test that ScalarValue can be converted to sympy"""
    two = ScalarValue.create(2)
    half = sympify(1) / 2
    assert One / 2 == 0.5
    assert ScalarValue.create(half) == half
    alpha = symbols('alpha')
    assert sympify(two) == sympify(2)
    assert sympify(ScalarValue.create(alpha)) == alpha
    with pytest.raises(SympifyError):
        sympify(braket)


def test_compare_sympy_to_expression(braket):
    """Test that comparing a SymPy object to an expression does not raise"""
    alpha = symbols('alpha')
    op = OperatorSymbol('A', hs=0)
    for expr in (braket, op, 2 * op):
        assert not (alpha == expr)
        assert not (expr == alpha)
        assert not (ScalarValue(alpha) == expr)


def test_float_one():
    """Test that a SymPy float with unit value is recognized as One"""
    assert ScalarValue.create(sympify(1.0)) is One
    assert ScalarValue.create(sympify(0.0)) is Zero


@pytest.mark.parametrize(
    'val',
    [
        float('nan'),
        np.nan,
        np.float64('nan'),
        complex('nan'),
        float('inf'),
        -float('inf'),
        np.float64('-inf'),
        complex(1, float('inf')),
        np.complex128(complex(0, float('nan'))),
        sympy.nan,
        sympy.oo,
        -sympy.oo,
        sympy.zoo,
    ],
)
def test_create_invalid_value(val, braket):
    """Test that infinite and undefined values are rejected"""
    with pytest.raises(ValueError, match='Invalid value'):
        ScalarValue.create(val)
    with pytest.raises(ValueError, match='Invalid value'):
        ScalarValue.create(ScalarValue(val))
    with pytest.raises(ValueError, match='Invalid value'):
        OperatorSymbol('A', hs=0) * val
    i = IdxSym('i')
    for s in (braket, 2 * braket, 1 + braket, Sum(i, 0, 2)(i * braket)):
        with pytest.raises(ValueError, match='Invalid value'):
            s**val
        with pytest.raises(ValueError, match='Invalid value'):
            val**s
        with pytest.raises(ValueError, match='Invalid value'):
            s + val
        if val != val or val is sympy.nan:
            with pytest.raises(ValueError, match='Invalid value'):
                s / val


def test_zero():
    """Test use of the scalar Zero"""
    alpha = ScalarValue(symbols('alpha'))
    expr = alpha - alpha
    assert expr is Zero
    assert expr == 0
    assert hash(expr) == hash(0)

    expr = alpha + Zero
    assert expr == alpha

    expr = alpha + 0
    assert expr == alpha

    assert ScalarValue.create(0) is Zero
    assert ScalarValue(0) == Zero
    assert sympify(0) == Zero
    assert Zero == sympify(0)
    assert 0 == Zero
    assert Zero == 0
    assert 0j == Zero

    assert Zero.val == 0
    assert len(Zero.args) == 0
    assert Zero.adjoint() == Zero.conjugate() == Zero


def test_scalar_invariant_create(braket):
    """Test that `ScalarValue.create` is invariant w.r.t existing scalars"""
    three = ScalarValue(3)
    assert ScalarValue.create(3) == three == 3
    assert ScalarValue.create(three) is three
    assert ScalarValue.create(braket) is braket
    assert ScalarValue.create(One) is One
    assert ScalarValue.create(Zero) is Zero
    with pytest.raises(TypeError):
        ScalarValue(ScalarValue(3))


def test_values_first(braket):
    """Test that in a product, ScalarValues come before ScalarExpressions"""
    assert ScalarTimes.create(3, braket).operands == (3, braket)
    assert ScalarTimes.create(braket, 3).operands == (3, braket)
    assert isinstance(3 * braket, ScalarTimes)
    assert (3 * braket).operands == (3, braket)
    assert (braket * 3).operands == (3, braket)
    assert (sympify(3) * braket).operands == (3, braket)
    assert (braket * sympify(3)).operands == (3, braket)


def test_one():
    """Test use of the scalar One"""
    alpha = ScalarValue(symbols('alpha'))

    expr = alpha * One
    assert expr == alpha

    expr = alpha * 1
    assert expr == alpha

    expr = alpha / alpha
    assert expr is One
    assert expr == 1
    assert hash(expr) == hash(1)

    assert ScalarValue.create(1) is One
    assert ScalarValue(1) == One
    assert sympify(1) == One
    assert One == sympify(1)
    assert 1 == One
    assert One == 1
    assert 1 + 0j == One

    assert One.val == 1
    assert len(One.args) == 0
    assert One.adjoint() == One.conjugate() == One


def test_real_complex():
    """Test converting ScalarValue to float/complex"""
    val = ScalarValue(1 - 2j)
    with pytest.raises(TypeError):
        float(val)
    c = complex(val)
    assert c == 1 - 2j
    assert c == val
    assert c.real == 1
    assert c.imag == -2
    assert isinstance(c, complex)

    val = ScalarValue(1.25)
    f = float(val)
    assert f == 1.25
    assert f == val
    assert isinstance(f, float)

    alpha = ScalarValue(symbols('alpha'))
    with pytest.raises(TypeError):
        assert float(alpha) == 0
    with pytest.raises(TypeError):
        assert complex(alpha) == 0


def test_scalar_conjugate(braket):
    """Test taking the complex conjugate (adjoint) of a scalar"""
    Psi = KetSymbol("Psi", hs=0)
    Phi = KetSymbol("Phi", hs=0)
    phi = symbols('phi', real=True)
    alpha = symbols('alpha')

    expr = ScalarValue(1 + 1j)
    assert expr.adjoint() == expr.conjugate() == 1 - 1j

    assert braket.adjoint() == BraKet.create(Phi, Psi)

    expr = 1j + braket
    assert expr.adjoint() == expr.conjugate() == braket.adjoint() - 1j

    expr = (1 + 1j) * braket
    assert expr.adjoint() == expr.conjugate() == (1 - 1j) * braket.adjoint()

    expr = braket ** (I * phi)
    assert expr.conjugate() == braket.adjoint() ** (-I * phi)

    expr = braket**alpha
    assert expr.conjugate() == braket.adjoint() ** (alpha.conjugate())


def test_scalar_real_imag(braket):
    """Test taking the real and imaginary part of a scalar"""
    alpha = symbols('alpha')
    a, b = symbols('a, b', real=True)
    braket_dag = braket.adjoint()

    expr = ScalarValue(1 + 1j)
    assert (expr.real, expr.imag) == (1, 1)

    expr = ScalarValue(a + I * b)
    assert (expr.real, expr.imag) == (a, b)

    expr = ScalarValue(alpha)
    assert (expr.real, expr.imag) == expr.as_real_imag()
    assert (expr.real, expr.imag) == alpha.as_real_imag()

    expr = Zero
    assert (expr.real, expr.imag) == (Zero, Zero)

    expr = One
    assert (expr.real, expr.imag) == (One, Zero)

    assert braket.real == (braket + braket_dag) / 2
    assert braket.imag == (I / 2) * (braket_dag - braket)

    expr = braket + One + I
    assert expr.real.expand().simplify_scalar() == 1 + braket.real.expand()
    assert expr.imag.expand().simplify_scalar() == 1 + braket.imag.expand()

    expr = I * braket
    assert expr.real.expand() == (-I / 2) * braket_dag + (I / 2) * braket
    assert expr.imag.expand() == braket / 2 + braket_dag / 2

    expr = braket**alpha
    assert expr.real == (expr.adjoint() + expr) / 2
    assert expr.imag == (I / 2) * (expr.adjoint() - expr)


def test_differentiation(braket):
    """Test symbolic differentiation of scalars"""
    t = symbols('t', real=True)
    alpha = symbols('alpha')
    expr = ScalarValue(alpha * t**2 / 2 + 2 * t)
    half = sympify(1) / 2
    assert expr.diff(t, 1) == alpha * t + 2
    assert expr.diff(t, 2) == alpha
    assert ScalarValue(2).diff(t, 1) is Zero
    assert ScalarValue(2)._diff(t) is Zero
    assert One.diff(t, 1) is Zero
    assert One._diff(t) is Zero
    assert Zero.diff(t, 1) is Zero
    assert Zero._diff(t) is Zero

    expr = braket * t**2 / 2 + 2 * t
    assert isinstance(expr, Scalar)
    assert expr.diff(t, 1) == braket * t + 2

    expr = sqrt(braket * t)
    assert expr.diff(t, 1) == half * braket * (braket * t) ** (-half)
    assert expr.diff(t, 2) == -(half * half) * braket**2 * (braket * t) ** (
        -3 * half
    )

    expr = braket**2
    assert expr.diff(t, 1) is Zero


@pytest.mark.parametrize(
    'z',
    [
        symbols('z'),
        symbols('z', complex=True),
        symbols('z', real=False),
        IndexedBase('z')[1],
    ],
)
def test_diff_real_change(z):
    """Test the derivative for a symbol that is not known to be real, which is
    defined for a real change of the symbol"""
    a = symbols('a')
    f = sympy.Function('f')
    conj, re, im = sympy.conjugate, sympy.re, sympy.im

    def diff(expr, n=1):
        return ScalarValue.create(expr).diff(z, n)

    assert diff(conj(z)) == diff(re(z)) == One
    assert diff(im(z)) == Zero
    assert diff(conj(z), 2) == diff(re(z), 2) == Zero
    assert diff(z * conj(z)) == z + conj(z)
    assert diff(Abs(z)) == re(z) / Abs(z)
    assert diff(Abs(z) ** 2) == 2 * re(z)
    assert diff(a * conj(a * z)) == a * conj(a)
    assert diff(conj(f(z))) == conj(f(z).diff(z))
    assert diff(conj(f(z)), 2) == conj(f(z).diff(z, 2))
    assert diff(f(z)) == f(z).diff(z)

    def complex_sign(val):
        # numpy.sign ignores the imaginary part in versions before 2.0
        return val / abs(val)

    z0 = 0.4 + 0.7j
    h = 1e-4
    for expr in (
        re(z**2),
        Abs(z),
        Abs(z) ** 3,
        Abs(z**2 + I),
        sympy.arg(z),
        sign(z),
        sign(z**2 + 1) * conj(z),
        conj(sympy_sqrt(z)),
        sympy.exp(I * conj(z)) * z**2,
        conj(sympy.log(z)) * im(z),
        sympy.Heaviside(re(z)) * conj(z),
    ):
        func = sympy.lambdify(z, expr, [{'sign': complex_sign}, 'numpy'])
        left, center, right = (func(z0 + d) for d in (-h, 0, h))
        for n, expected in (
            (1, (right - left) / (2 * h)),
            (2, (right - 2 * center + left) / h**2),
        ):
            val = complex(diff(expr, n).val.subs(z, z0).evalf())
            assert abs(val - expected) < 1e-6
            val = complex(diff(conj(expr), n).val.subs(z, z0).evalf())
            assert abs(val - np.conjugate(expected)) < 1e-6
        # The series expansion uses the same convention
        coeff = ScalarValue(expr.subs(z, a)).series_expand(a, z0, 1)[1]
        assert abs(complex(coeff) - (right - left) / (2 * h)) < 1e-6


def test_series_expand(braket):
    """Test expansion of scalar into a series"""
    t = symbols('t', real=True)
    alpha = symbols('alpha')
    three = ScalarValue(3)
    expr = ScalarValue(alpha * t**2 / 2 + 2 * t)

    assert expr.series_expand(t, about=0, order=4) == (
        Zero,
        2,
        alpha / 2,
        Zero,
        Zero,
    )

    assert expr.series_expand(t, about=0, order=1) == (Zero, 2)

    terms = expr.series_expand(t, about=1, order=4)
    for term in terms:
        assert isinstance(term, Scalar)
    expr_from_terms = sum(
        [terms[i] * (t - 1) ** i for i in range(1, 5)], terms[0]
    )
    assert expr_from_terms.val.expand() == expr

    assert expr.series_expand(alpha, about=0, order=4) == (
        2 * t,
        t**2 / 2,
        Zero,
        Zero,
        Zero,
    )

    assert expr.series_expand(symbols('x'), about=0, order=4) == (
        expr,
        Zero,
        Zero,
        Zero,
        Zero,
    )

    assert three.series_expand(symbols('x'), 0, 2) == (three, Zero, Zero)
    assert Zero.series_expand(symbols('x'), 0, 2) == (Zero, Zero, Zero)
    assert One.series_expand(symbols('x'), 0, 2) == (One, Zero, Zero)

    expr = One / ScalarValue(t)
    with pytest.raises(ValueError) as exc_info:
        expr.series_expand(t, 0, 2)
    assert "singular" in str(exc_info.value)

    expr = sqrt(ScalarValue(t))
    assert expr.series_expand(t, 1, 2) == (
        One,
        sympify(1) / 2,
        -sympify(1) / 8,
    )
    with pytest.raises(ValueError) as exc_info:
        expr.series_expand(t, 0, 2)
    assert "singular" in str(exc_info.value)

    expr = braket.bra
    assert expr.series_expand(t, 0, 2) == (
        braket.bra,
        Bra(ZeroKet),
        Bra(ZeroKet),
    )

    expr = braket
    assert expr.series_expand(t, 0, 2) == (braket, Zero, Zero)

    expr = t * braket
    assert expr.series_expand(t, 0, 2) == (Zero, braket, Zero)

    expr = (1 + t * braket) ** 2
    assert expr.series_expand(t, 0, 2) == (One, 2 * braket, braket**2)


def test_series_expand_scalar_power(braket):
    """Test the series expansion of a power of a scalar expression"""
    t, z = symbols('t, z')
    half = sympify(1) / 2
    p = braket
    q = BraKet.create(KetSymbol("Psi", hs=0), KetSymbol("Chi", hs=0))

    for exp in (half, -1, -half, z, q):
        expr = (1 + t * p) ** exp
        assert expr.series_expand(t, 0, 2) == (
            One,
            exp * p,
            (ScalarValue.create(half) * exp * (exp - 1) * p**2),
        )
        # no dependency on the expansion parameter
        assert (p**exp).series_expand(t, 0, 2) == (p**exp, Zero, Zero)
    assert sqrt(p + t).series_expand(t, 0, 2) == (
        sqrt(p),
        half / sqrt(p),
        -(half**3) * p ** (-3 * half),
    )
    assert (1 / (p + t**2)).series_expand(t, 0, 4) == (
        1 / p,
        Zero,
        -1 / p**2,
        Zero,
        1 / p**3,
    )
    # A zero of the base
    assert ((t * p) ** 3).series_expand(t, 0, 3) == (Zero, Zero, Zero, p**3)
    assert (t * p + t**2 * q) ** 2.0 == (t * p + t**2 * q) ** 2
    for exp in (half, -1, z, t):
        with pytest.raises(ValueError, match='singular'):
            ((t * p + t**2) ** exp).series_expand(t, 0, 2)
    with pytest.raises(ValueError, match='singular'):
        (sqrt(t * p) ** t).series_expand(t, 0, 2)


def test_scalar_power_symbolic_exponent(braket):
    """Test the derivative of a power with respect to a symbol in the
    exponent"""
    x, z = symbols('x, z')
    expr = (1 + x * braket) ** (2 * z)
    assert expr.free_symbols == {x, z}
    deriv = expr.diff(z)
    assert deriv == ScalarDerivative(expr, derivs={z: 1})
    assert deriv.diff(z) == ScalarDerivative(expr, derivs={z: 2})
    assert deriv.substitute({x: 0}) is Zero
    assert expr.diff(x) == 2 * z * braket * (1 + x * braket) ** (2 * z - 1)
    assert (braket**z).diff(z).diff(x) is Zero
    assert (x * braket**z).diff(z) == x * (braket**z).diff(z)

    c0, c1, c2 = (braket**z).series_expand(z, 0, 2)
    deriv = (braket**z).diff(z)
    assert c0 is One
    assert c1 == deriv.evaluate_at({z: 0})
    assert c2 == deriv.diff(z).evaluate_at({z: 0}) / 2

    # The derivative is a scalar like any other
    assert deriv * deriv == deriv**2 == ScalarPower(deriv, ScalarValue(2))
    assert sqrt(deriv) ** 2 == deriv
    assert deriv / deriv is One


def test_forwarded_attributes():
    """Test that ScalarValues forward unknown properties/methods to the wrapped
    value"""
    alpha_sym = symbols('alpha', positive=True)
    alpha = ScalarValue(alpha_sym)
    assert alpha.is_positive
    assert alpha.compare(-1) == alpha_sym.compare(-1)
    assert alpha.as_numer_denom() == (alpha_sym, 1)
    with pytest.raises(AttributeError):
        alpha.to_bytes(2, byteorder='big')

    five = ScalarValue(5)
    assert five.to_bytes(2, byteorder='big') == b'\x00\x05'
    with pytest.raises(AttributeError):
        five.is_positive
    with pytest.raises(AttributeError):
        five.as_numer_denom()


def test_one_arithmetic(braket):
    """Test conversion and subtraction for One"""
    assert complex(One) == 1
    assert One - braket == 1 - braket
    assert One - braket == One + (-1) * braket


@pytest.mark.parametrize('cls', [int, float, np.int64, np.float64])
def test_floor_divide_by_one(cls):
    """Test that a number can be divided by One with the `//` operator"""
    v = cls(7) // One
    assert v == 7
    assert isinstance(v, ScalarValue)
    assert cls(1) // One is One
    assert cls(0) // One is Zero
    assert 2.5 // One == 2
    with pytest.raises(TypeError):
        None // One


@pytest.mark.parametrize(
    'val', [3, 2.5, -2.5, Rational(3, 2), symbols('x'), IdxSym('i')]
)
def test_modulo_one(val):
    """Test that `//` and `%` with One are the same as with the number 1"""
    scalar = ScalarValue(val)
    assert scalar % One == scalar % 1 == val % 1
    assert scalar // One == scalar // 1 == val // 1


def test_expression_modulo_one(braket):
    """Test that `//` and `%` are not defined for a ScalarExpression"""
    for expr in (braket, 1 + braket, 2 * braket):
        for one in (1, 1.0, One):
            with pytest.raises(TypeError):
                expr // one
            with pytest.raises(TypeError):
                expr % one


@pytest.mark.parametrize(
    'zero',
    [
        0,
        0.0,
        0j,
        np.int64(0),
        np.float64(0),
        np.complex128(0),
        sympify(0),
        sympify(0.0),
        Zero,
        ScalarValue(0),
        ScalarValue(0.0),
    ],
)
def test_zero_division(braket, zero):
    """Test that the exception does not depend on the type of the zero"""
    numbers = [3, 2.5, 2j, np.int64(3), np.float64(2.5)]
    numbers += [Rational(3, 2), symbols('x')]
    scalars = [Zero, One] + [ScalarValue(v) for v in numbers]
    for expr in scalars + [braket, 1 + braket, 2 * braket]:
        with pytest.raises(ZeroDivisionError):
            expr / zero
        with pytest.raises(ZeroDivisionError):
            expr // zero
        with pytest.raises(ZeroDivisionError):
            expr % zero
    for expr in (OperatorSymbol('A', hs=0), KetSymbol('Psi', hs=0)):
        with pytest.raises(ZeroDivisionError):
            expr / zero
    if isinstance(zero, Scalar):
        # with a SymPy object on the left, SymPy determines the result
        for val in numbers[:5] + [0, 1]:
            with pytest.raises(ZeroDivisionError):
                val / zero
            with pytest.raises(ZeroDivisionError):
                val // zero
            with pytest.raises(ZeroDivisionError):
                val % zero


@pytest.mark.parametrize('other', [None, 'a', [1]])
@pytest.mark.parametrize('scalar', [Zero, One, ScalarValue(2)])
def test_multiply_invalid_type(scalar, other):
    """Test that Zero and One only act on objects of a suitable type"""
    with pytest.raises(TypeError):
        scalar * other
    with pytest.raises(TypeError):
        other * scalar
    if scalar is One:
        with pytest.raises(TypeError):
            other / scalar
        with pytest.raises(TypeError):
            other**scalar


def test_multiply_matrix():
    """Test multiplying Zero and One with a matrix or array"""
    A = OperatorSymbol('A', hs=0)
    M = Matrix([[A, 1], [0, 2.5]])
    assert One * M == M * One == M
    assert Zero * M == M * Zero == Matrix([[ZeroOperator, 0], [0, 0]])
    assert ((One * M.matrix) == M.matrix).all()
    assert (One * M).shape == (Zero * M).shape == (2, 2)


@pytest.mark.parametrize('array_cls', [Matrix, np.array])
def test_scalar_with_matrix_on_the_right(braket, array_cls):
    """Test that arithmetic with a matrix or array on the right is elementwise,
    for any type of scalar on the left"""
    A, B = (OperatorSymbol(s, hs=0) for s in ('A', 'B'))
    i = IdxSym('i')
    scalar_sum = Sum(i, 1, 2)(ScalarValue(i) * braket)
    scalars = [Zero, One, ScalarValue(2), ScalarValue(symbols('x'))]
    scalars += [braket, 1 + braket, 2 * braket, sqrt(braket)]
    # a matrix of only zeros or ones is itself equal to a number
    all_rows = [[[A, B]], [[A]], [[1, 2], [3, 4]], [[1, 1]], [[0, 0]]]

    def elementwise(func, rows):
        res = np.empty((len(rows), len(rows[0])), dtype=object)
        for idx in np.ndindex(res.shape):
            res[idx] = func(rows[idx[0]][idx[1]])
        return Matrix(res)

    for rows in all_rows:
        M = array_cls(rows)
        for c in scalars + [scalar_sum]:
            res = c * M
            assert isinstance(res, type(M))
            assert Matrix(res) == elementwise(lambda v: c * v, rows)
        for c in scalars:
            for res, func in (
                (c + M, lambda v: c + v),
                (c - M, lambda v: c - v),
            ):
                assert isinstance(res, type(M))
                assert Matrix(res) == elementwise(func, rows)
            if isinstance(M, Matrix):
                for name in ('truediv', 'floordiv', 'mod', 'pow'):
                    with pytest.raises(TypeError):
                        getattr(operator, name)(c, M)
    num = np.array([[1, 2], [3, 4]])
    assert (ScalarValue(2) / num).tolist() == [[2, 1], [2 / 3, 0.5]]
    assert (ScalarValue(2) ** num).tolist() == [[2, 4], [8, 16]]


def test_arithmetic_with_fraction(braket):
    """Test operators for numbers that cannot be wrapped in a ScalarValue"""
    assert Fraction(0) - One == -1
    assert Fraction(0) - ScalarValue(3) == -3
    assert One / Fraction(1, 2) == 2
    assert One / braket == ScalarPower(braket, ScalarValue(-1))
    assert One / One is One


def test_kronecker_delta():
    """Test of KroneckerDelta, in addition to the doctest"""
    i, j = IdxSym('i'), IdxSym('j')

    delta_ij = KroneckerDelta(i, j)
    assert isinstance(delta_ij, Scalar)
    assert delta_ij != Zero
    assert delta_ij != One
    assert isinstance(delta_ij.val, SympyKroneckerDelta)
    assert delta_ij.substitute({i: 1, j: 1}) == One
    assert delta_ij.substitute({i: 0, j: 1}) == Zero

    delta_i1 = KroneckerDelta(i, 1)
    assert isinstance(delta_i1, Scalar)
    assert delta_i1 != Zero
    assert delta_i1 != One
    assert isinstance(delta_i1.val, SympyKroneckerDelta)
    assert delta_i1.substitute({i: 1}) == One
    assert delta_i1.substitute({i: 0}) == Zero

    delta_1i = KroneckerDelta(1, i)
    assert isinstance(delta_1i, Scalar)
    assert delta_1i != Zero
    assert delta_1i != One
    assert isinstance(delta_1i.val, SympyKroneckerDelta)
    assert delta_i1.substitute({i: 1}) == One
    assert delta_i1.substitute({i: 0}) == Zero


def test_divide_state_by_sqrt_2():
    """Test that we can instantiate a state divided by √2."""
    ket0 = LocalSpace(0).basis_state(0)
    expr1 = ket0 / sqrt(2)
    expr2 = ket0 / sympy_sqrt(2)
    assert expr1 == expr2


@pytest.mark.parametrize('assumptions', [{}, {'nonnegative': True}])
def test_series_expand_symbolic_exponent(assumptions):
    """Test the series expansion of a power with a symbolic exponent"""
    x = symbols('x')
    n = IdxSym('n', **assumptions)
    for expr in (x**n, (-x) ** n, x**n + 1, (x**2 + x) ** n, (1 / x) ** n):
        with pytest.raises(ValueError, match='symbolic exponent'):
            ScalarValue(expr).series_expand(x, 0, 2)
    with pytest.raises(ValueError, match='symbolic exponent'):
        ScalarValue((x - 1) ** n).series_expand(x, 1, 2)
    with pytest.raises(ValueError, match='symbolic exponent'):
        Sum(n, 0, 2)(x**n).series_expand(x, 0, 2)
    assert Sum(n, 0, 2)(x**n).doit().series_expand(x, 0, 2) == (1, 1, 1)

    # The power is regular at the expansion point
    expected = (1, n, n * (n - 1) / 2)
    assert ScalarValue((1 + x) ** n).series_expand(x, 0, 2) == expected
    assert ScalarValue(x**n).series_expand(x, 1, 2) == expected


@pytest.mark.parametrize(
    'exponent',
    [
        -1,
        -1.0,
        np.int64(-1),
        sympify(-1),
        sympify(-1.0),
        Rational(-1, 2),
        -1 + I,
        ScalarValue(sympify(-1)),
        symbols('n', negative=True),
    ],
)
def test_negative_power_of_zero(exponent):
    """Test that a negative power of zero is a division by zero"""
    for zero in (Zero, ScalarValue(0), ScalarValue(sympify(0.0))):
        with pytest.raises(ZeroDivisionError):
            zero**exponent
        with pytest.raises(ZeroDivisionError):
            ScalarPower.create(zero, exponent)
    with pytest.raises(ZeroDivisionError):
        0 ** ScalarValue.create(exponent)


def test_series_expand_float_exponent():
    """Test the series expansion of a power with a floating point exponent"""
    x, a = symbols('x, a')
    for expr, about, expected in (
        (x**2.0, 0, (0, 0, 1)),
        ((1 + x) ** 2.0, 0, (1, 2, 1)),
        (a * x + x**2.0, a, (2 * a**2, 3 * a, 1)),
        (sympy_sqrt(1 + x**2.0), 0, (1, 0, Rational(1, 2))),
        ((1 + x) ** -1.0, 0, (1, -1, 1)),
        ((1 + x) ** 2.5, 0, (1, 2.5, 1.875)),
    ):
        coeffs = ScalarValue(expr).series_expand(x, about, 2)
        assert len(coeffs) == 3
        for coeff, val in zip(coeffs, expected):
            assert sympy.expand(coeff.val - val) in (0, 0.0)
    with pytest.raises(ValueError, match='singular'):
        ScalarValue(x**-2.0).series_expand(x, 0, 2)
    with pytest.raises(ValueError, match='singular'):
        ScalarValue(x**2.5).series_expand(x, 0, 3)


@pytest.mark.parametrize('assumptions', [{}, {'real': True}])
def test_series_expand_abs(assumptions):
    """Test the expansion of absolute values and discontinuous functions"""
    x = symbols('x', **assumptions)
    a = symbols('a', real=True)
    b = symbols('b', positive=True)

    def expand(expr, about, order=2):
        return ScalarValue.create(expr).series_expand(x, about, order)

    assert expand(Abs(x), 1) == (1, 1, 0)
    assert expand(Abs(x), -1) == (1, -1, 0)
    assert expand(Abs(x), a) == (Abs(a), sign(a), 0)
    assert expand(Abs(x - 1), 0) == (1, -1, 0)
    assert expand(sympy_sqrt(x**2), -1) == (1, -1, 0)
    assert expand(sign(x), -1) == (-1, 0, 0)
    assert expand(sympy.Heaviside(x), 1) == (1, 0, 0)
    assert expand(sympy.Max(x, 0), -1) == (0, 0, 0)
    assert expand(sympy.floor(x), Rational(1, 2)) == (0, 0, 0)

    # An absolute value may be regular up to a limited order
    assert expand(Abs(x) ** 2, 0) == (0, 0, 1)
    assert expand(Abs(x) ** 3, 0) == (0, 0, 0)
    assert expand(Abs(b + I * x), 0) == (b, 0, 1 / (2 * b))
    assert expand(Abs(x), 0, order=0) == (0,)
    for expr, about, order in (
        (Abs(x), 0, 1),
        (Abs(x) ** 3, 0, 3),
        (Abs(x - 1), 1, 1),
        (Abs(b * x), 0, 1),
        (sympy_sqrt(x**2), 0, 1),
        (x * Abs(x), 0, 2),
        (sign(x), 0, 0),
        (sympy.arg(x), 0, 0),
        (sympy.Heaviside(x), 0, 0),
        (sympy.DiracDelta(x), 0, 0),
        (sympy.Max(x, 0), 0, 1),
        (sympy.floor(x), 1, 0),
        (sympy.cos(sympy.floor(x)), 0, 0),
        (sympy.Piecewise((x**2, x > 0), (0, True)), 0, 2),
    ):
        with pytest.raises(ValueError, match='singular'):
            expand(expr, about, order)


@pytest.mark.parametrize(
    'assumptions', [{'real': False}, {'real': False, 'finite': True}]
)
def test_series_expand_abs_not_real(assumptions):
    """Test that the absolute value of a non-real parameter has no series"""
    x = symbols('x', **assumptions)
    for expr in (Abs(x), sympy.conjugate(x), sympy.re(x), sign(x)):
        for about in (0, 1, I):
            with pytest.raises(ValueError, match='not a real symbol'):
                ScalarValue(expr).series_expand(x, about, 1)
    assert ScalarValue(x**2).series_expand(x, 0, 2) == (0, 0, 1)


def test_series_expand_removable_singularity():
    """Test expressions that are undefined at the expansion point"""
    x = symbols('x')
    for expr, expected in (
        (sympy.sin(x) / x, (1, 0, Rational(-1, 6))),
        ((sympy.exp(x) - 1) / x, (1, Rational(1, 2), Rational(1, 6))),
        (sympy.sin(Abs(x)) / Abs(x), (1, 0, Rational(-1, 6))),
        (sign(x) ** 2, (1, 0, 0)),
        (sympy.exp(-1 / x**2), (0, 0, 0)),
    ):
        assert ScalarValue(expr).series_expand(x, 0, 2) == expected
    for expr in (1 / x, sympy.exp(1 / x), sympy.sin(1 / x)):
        with pytest.raises(ValueError, match='singular'):
            ScalarValue(expr).series_expand(x, 0, 2)


def test_series_expand_logarithm():
    """Test that a logarithmic singularity raises an exception"""
    x = symbols('x')
    for expr in (sympy.log(x), x * sympy.log(x)):
        with pytest.raises(ValueError, match='singular'):
            ScalarValue(expr).series_expand(x, 0, 2)
