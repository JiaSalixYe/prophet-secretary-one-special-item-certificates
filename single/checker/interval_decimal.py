"""Small outward-rounded Decimal interval arithmetic kernel.

This is deliberately tiny and auditable.  It is not meant to be fast; it is a
foundation for certificate checking where every bound is rounded outward.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext


DEFAULT_PREC = 90
EXP_SMALL_RADIUS = Decimal("0.125")
TAYLOR_TERMS = 90
ELEMENTARY_GUARD = Decimal("1e-70")


def dec(value: str | int | Decimal) -> Decimal:
    return value if isinstance(value, Decimal) else Decimal(str(value))


def _down(fn, prec: int = DEFAULT_PREC) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        return +fn()


def _up(fn, prec: int = DEFAULT_PREC) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        return +fn()


def _ceil_int(value: Decimal) -> int:
    with localcontext() as ctx:
        ctx.prec = DEFAULT_PREC
        ctx.rounding = ROUND_CEILING
        return int(value.to_integral_value(rounding=ROUND_CEILING))


def _mul_down(a: Decimal, b: Decimal) -> Decimal:
    return _down(lambda: a * b)


def _mul_up(a: Decimal, b: Decimal) -> Decimal:
    return _up(lambda: a * b)


def _div_down(a: Decimal, b: Decimal) -> Decimal:
    return _down(lambda: a / b)


def _div_up(a: Decimal, b: Decimal) -> Decimal:
    return _up(lambda: a / b)


def _add_down(a: Decimal, b: Decimal) -> Decimal:
    return _down(lambda: a + b)


def _add_up(a: Decimal, b: Decimal) -> Decimal:
    return _up(lambda: a + b)


def _exp_nonnegative_small(x: Decimal, terms: int = TAYLOR_TERMS) -> "Interval":
    """Enclose exp(x) for 0 <= x <= EXP_SMALL_RADIUS using Taylor tails.

    All series terms are nonnegative.  The lower bound is the partial sum.  The
    upper bound adds a geometric tail bound using the ratio bound
    x/(terms+2) for the first omitted term and all later terms.
    """

    if x < 0 or x > EXP_SMALL_RADIUS:
        raise ValueError(f"small-exp input outside range: {x}")

    term_lo = Decimal(1)
    term_hi = Decimal(1)
    sum_lo = Decimal(1)
    sum_hi = Decimal(1)
    for k in range(1, terms + 1):
        term_lo = _div_down(_mul_down(term_lo, x), Decimal(k))
        term_hi = _div_up(_mul_up(term_hi, x), Decimal(k))
        sum_lo = _add_down(sum_lo, term_lo)
        sum_hi = _add_up(sum_hi, term_hi)

    next_term_hi = _div_up(_mul_up(term_hi, x), Decimal(terms + 1))
    ratio_hi = _div_up(x, Decimal(terms + 2))
    tail_hi = _div_up(next_term_hi, _down(lambda: Decimal(1) - ratio_hi))
    return Interval(sum_lo, _add_up(sum_hi, tail_hi))


def _pow_positive(iv: "Interval", exponent: int) -> "Interval":
    if exponent < 0:
        raise ValueError("negative exponent not supported")
    result = Interval.point(1)
    base = iv
    n = exponent
    while n:
        if n & 1:
            result = result * base
        n >>= 1
        if n:
            base = base * base
    return result


def exp_scalar_taylor(x: str | int | Decimal) -> "Interval":
    """Enclose exp(x) with explicit Taylor remainders and range reduction."""

    value = dec(x)
    if value == 0:
        return Interval.point(1)
    if value < 0:
        pos = exp_scalar_taylor(value.copy_negate())
        raw = Interval(_div_down(Decimal(1), pos.hi), _div_up(Decimal(1), pos.lo))
        return Interval(max(Decimal(0), _down(lambda: raw.lo - ELEMENTARY_GUARD)),
                        _up(lambda: raw.hi + ELEMENTARY_GUARD))

    pieces = max(1, _ceil_int(_div_up(value, EXP_SMALL_RADIUS)) + 1)
    r = _div_up(value, Decimal(pieces))
    # r is rounded upward, so exp(value) <= exp(r)^pieces.  For the lower side,
    # use a downward-rounded substep.
    r_lo = _div_down(value, Decimal(pieces))
    small_lo = _exp_nonnegative_small(r_lo).lo
    small_hi = _exp_nonnegative_small(r).hi
    raw = _pow_positive(Interval(small_lo, small_hi), pieces)
    return Interval(max(Decimal(0), _down(lambda: raw.lo - ELEMENTARY_GUARD)),
                    _up(lambda: raw.hi + ELEMENTARY_GUARD))


def _ln_one_to_three(x: Decimal, terms: int = TAYLOR_TERMS) -> "Interval":
    """Enclose ln(x) for 1 <= x <= 3 by the atanh series."""

    if x < 1 or x > Decimal("3"):
        raise ValueError(f"ln reduced input outside range: {x}")
    t_lo = _div_down(_down(lambda: x - Decimal(1)), _up(lambda: x + Decimal(1)))
    t_hi = _div_up(_up(lambda: x - Decimal(1)), _down(lambda: x + Decimal(1)))

    power_lo = t_lo
    power_hi = t_hi
    sum_lo = t_lo
    sum_hi = t_hi
    t2_hi = _mul_up(t_hi, t_hi)
    for k in range(1, terms + 1):
        power_lo = _mul_down(_mul_down(power_lo, t_lo), t_lo)
        power_hi = _mul_up(_mul_up(power_hi, t_hi), t_hi)
        denom = Decimal(2 * k + 1)
        sum_lo = _add_down(sum_lo, _div_down(power_lo, denom))
        sum_hi = _add_up(sum_hi, _div_up(power_hi, denom))

    next_power_hi = _mul_up(_mul_up(power_hi, t_hi), t_hi)
    next_term_hi = _div_up(next_power_hi, Decimal(2 * terms + 3))
    tail_hi = _div_up(next_term_hi, _down(lambda: Decimal(1) - t2_hi))
    return Interval(_mul_down(Decimal(2), sum_lo), _mul_up(Decimal(2), _add_up(sum_hi, tail_hi)))


def _ln2() -> "Interval":
    # In particular, the atanh coordinate 1/3 must itself have two bounds.
    return _ln_one_to_three(Decimal(2))


def ln_scalar_taylor(x: str | int | Decimal) -> "Interval":
    """Enclose ln(x) for x>0 with a reduced atanh-series certificate."""

    value = dec(x)
    if value <= 0:
        raise ValueError(f"log of nonpositive value: {x}")
    if value == 1:
        return Interval.point(0)
    if value < 1:
        inv_lo = _div_down(Decimal(1), value)
        inv_hi = _div_up(Decimal(1), value)
        lo_pos = ln_scalar_taylor(inv_lo).lo
        hi_pos = ln_scalar_taylor(inv_hi).hi
        raw = Interval(hi_pos.copy_negate(), lo_pos.copy_negate())
        return Interval(_down(lambda: raw.lo - ELEMENTARY_GUARD),
                        _up(lambda: raw.hi + ELEMENTARY_GUARD))

    u_lo = u_hi = value
    k = 0
    while u_hi > Decimal("3"):
        u_lo = _div_down(u_lo, Decimal(2))
        u_hi = _div_up(u_hi, Decimal(2))
        k += 1
    core = Interval(_ln_one_to_three(u_lo).lo, _ln_one_to_three(u_hi).hi)
    ln2 = _ln2()
    raw = core + Interval.point(k) * ln2
    return Interval(_down(lambda: raw.lo - ELEMENTARY_GUARD),
                    _up(lambda: raw.hi + ELEMENTARY_GUARD))


@dataclass(frozen=True)
class Interval:
    lo: Decimal
    hi: Decimal

    def __post_init__(self) -> None:
        if self.lo > self.hi:
            raise ValueError(f"empty interval [{self.lo}, {self.hi}]")

    @classmethod
    def point(cls, value: str | int | Decimal) -> "Interval":
        v = dec(value)
        return cls(v, v)

    @classmethod
    def parse(cls, value: str | list[str] | tuple[str, str]) -> "Interval":
        if isinstance(value, str):
            return cls.point(value)
        if len(value) != 2:
            raise ValueError(f"interval needs two endpoints: {value}")
        return cls(dec(value[0]), dec(value[1]))

    def to_json(self) -> list[str]:
        return [str(self.lo), str(self.hi)]

    def is_strictly_negative(self) -> bool:
        return self.hi < 0

    def is_strictly_positive(self) -> bool:
        return self.lo > 0

    def __add__(self, other: "Interval") -> "Interval":
        return Interval(
            _down(lambda: self.lo + other.lo),
            _up(lambda: self.hi + other.hi),
        )

    def __sub__(self, other: "Interval") -> "Interval":
        return Interval(
            _down(lambda: self.lo - other.hi),
            _up(lambda: self.hi - other.lo),
        )

    def __neg__(self) -> "Interval":
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __mul__(self, other: "Interval") -> "Interval":
        products = [
            (self.lo, other.lo),
            (self.lo, other.hi),
            (self.hi, other.lo),
            (self.hi, other.hi),
        ]
        lows = [_down(lambda a=a, b=b: a * b) for a, b in products]
        highs = [_up(lambda a=a, b=b: a * b) for a, b in products]
        return Interval(min(lows), max(highs))

    def reciprocal(self) -> "Interval":
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError(f"interval crosses zero: {self}")
        return Interval(
            _down(lambda: Decimal(1) / self.hi),
            _up(lambda: Decimal(1) / self.lo),
        )

    def __truediv__(self, other: "Interval") -> "Interval":
        return self * other.reciprocal()

    def exp(self) -> "Interval":
        return Interval(exp_scalar_taylor(self.lo).lo, exp_scalar_taylor(self.hi).hi)

    def ln(self) -> "Interval":
        if self.lo <= 0:
            raise ValueError(f"log of nonpositive interval: {self}")
        return Interval(ln_scalar_taylor(self.lo).lo, ln_scalar_taylor(self.hi).hi)


def hull(values: list[Interval]) -> Interval:
    if not values:
        raise ValueError("cannot hull empty list")
    return Interval(min(v.lo for v in values), max(v.hi for v in values))
