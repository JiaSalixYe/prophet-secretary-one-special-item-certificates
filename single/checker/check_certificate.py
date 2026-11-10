#!/usr/bin/env python3
"""Check a finite J<0 certificate transcript.

Use verify.py single to check every claim and the full domain coverage.
"""

from __future__ import annotations

if not __debug__:
    raise RuntimeError("Run without -O: certificate assertions must remain enabled")

import json
from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from math import factorial
from pathlib import Path

from interval_decimal import Interval, dec


@dataclass
class CheckResult:
    claim_id: str
    ok: bool
    detail: str


@dataclass
class RangeCheck:
    ok: bool
    detail: str


def _down(fn) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = 100
        ctx.rounding = ROUND_FLOOR
        return +fn()


def _up(fn) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = 100
        ctx.rounding = ROUND_CEILING
        return +fn()


def consts(data: dict) -> tuple[Decimal, Interval]:
    gamma = dec(data["constants"]["Gamma0"])
    d0 = dec(data["constants"]["d0"])
    expected = Fraction(1) / Fraction(gamma) - 1
    # The transcript may round d0.  Require a tight declared enclosure when this
    # becomes final; for candidates, exact equality is not necessary.
    if abs(Fraction(d0) - expected) > Fraction("1e-70"):
        raise ValueError(f"d0 does not match Gamma0 closely enough: {d0} vs {expected}")
    d_iv = Interval(
        _down(lambda: Decimal(1) / gamma - Decimal(1)),
        _up(lambda: Decimal(1) / gamma - Decimal(1)),
    )
    return gamma, d_iv


def constants_metadata_ok(constants: dict, gamma: Decimal | None) -> RangeCheck:
    if gamma is None:
        return RangeCheck(True, "Gamma0 unavailable; skipped constants metadata check")
    gamma_text = constants.get("Gamma0")
    d0_text = constants.get("d0")
    if gamma_text is None or d0_text is None:
        return RangeCheck(False, "missing Gamma0 or d0 in row transcript constants")
    gamma_decl = dec(gamma_text)
    d0_decl = dec(d0_text)
    expected_d0 = Fraction(1) / Fraction(gamma) - 1
    gamma_ok = gamma_decl == gamma
    d0_ok = abs(Fraction(d0_decl) - expected_d0) <= Fraction("1e-70")
    return RangeCheck(
        gamma_ok and d0_ok,
        f"Gamma0={gamma_decl} matches {gamma}: {gamma_ok}, "
        f"d0_close={d0_ok}",
    )


def row_transcript_cover_ok(data: dict) -> RangeCheck:
    declared_range = data.get("range")
    rows = data.get("rows")
    if not isinstance(declared_range, list) or len(declared_range) != 2:
        return RangeCheck(False, "row transcript needs a two-endpoint range")
    if not isinstance(rows, list) or not rows:
        return RangeCheck(False, "row transcript must contain at least one row")

    range_lo = dec(declared_range[0])
    range_hi = dec(declared_range[1])
    if range_lo >= range_hi:
        return RangeCheck(False, f"invalid row transcript range {declared_range}")

    prev = range_lo
    zero_width_rows = 0
    for idx, row in enumerate(rows):
        row_s = row.get("s")
        if not isinstance(row_s, list) or len(row_s) != 2:
            return RangeCheck(False, f"row {idx} needs a two-endpoint s interval")
        lo = dec(row_s[0])
        hi = dec(row_s[1])
        if lo != prev:
            return RangeCheck(False, f"gap/overlap before row {idx}: expected {prev}, got {lo}")
        if lo > hi:
            return RangeCheck(False, f"row {idx} has reversed endpoints: {row_s}")
        if lo == hi:
            zero_width_rows += 1
        prev = hi
    if prev != range_hi:
        return RangeCheck(False, f"row transcript ends at {prev}, expected {range_hi}")
    return RangeCheck(
        True,
        f"range=[{range_lo},{range_hi}], rows={len(rows)}, "
        f"zero_width_rows={zero_width_rows}, no gaps",
    )


def F_interval(s: Interval, y: Interval, d0: Interval) -> Interval:
    d = d0
    one = Interval.point(1)
    return d * (y.exp() - one) - (s - y) * (-s).exp()


def Fy_interval(s: Interval, y: Interval, d0: Interval) -> Interval:
    d = d0
    return d * y.exp() + (-s).exp()


def square(x: Interval) -> Interval:
    return x * x


def cube(x: Interval) -> Interval:
    return x * x * x


def pow_int(x: Interval, n: int) -> Interval:
    if n < 0:
        raise ValueError("negative powers are not supported")
    out = Interval.point(1)
    base = x
    k = n
    while k:
        if k & 1:
            out = out * base
        k >>= 1
        if k:
            base = base * base
    return out


def branch_point_ok(s: Interval, y: Interval, d0: Interval) -> tuple[bool, str]:
    fy = Fy_interval(s, y, d0)
    lower_edge = F_interval(s, Interval.point(y.lo), d0)
    upper_edge = F_interval(s, Interval.point(y.hi), d0)
    ok = fy.is_strictly_positive() and lower_edge.hi <= 0 and upper_edge.lo >= 0
    detail = f"Fy={fy.to_json()}, F_lo={lower_edge.to_json()}, F_hi={upper_edge.to_json()}"
    return ok, detail


def j_derivative_intervals(s: Interval, y: Interval, d0: Interval) -> dict[str, Interval]:
    one = Interval.point(1)
    two = Interval.point(2)
    three = Interval.point(3)
    six = Interval.point(6)

    exp_y = y.exp()
    exp_s = s.exp()
    exp_neg_s = (-s).exp()

    fy = d0 * exp_y + exp_neg_s
    fss = exp_neg_s * (two - s + y)
    fsy = -exp_neg_s
    fyy = d0 * exp_y
    yp = exp_neg_s * (one - s + y) / fy
    ypp = -(fss + two * fsy * yp + fyy * square(yp)) / fy

    fsss = exp_neg_s * (s - y - three)
    fssy = exp_neg_s
    fyyy = d0 * exp_y
    y3 = -(
        fsss
        + three * fssy * yp
        + fyyy * cube(yp)
        + three * (fsy + fyy * yp) * ypp
    ) / fy

    r = (one + s) * exp_y - one - y
    b = (one + s) * exp_y - one
    rp = exp_y + yp * b
    rpp = two * exp_y * yp + (one + s) * exp_y * square(yp) + ypp * b
    r3 = (
        exp_y
        * (
            three * square(yp)
            + three * ypp
            + (one + s) * cube(yp)
            + three * (one + s) * yp * ypp
        )
        + y3 * b
    )

    ell = (r / s).ln()
    ellp = rp / r - one / s
    ellpp = rpp / r - square(rp / r) + one / square(s)
    ell3 = r3 / r - three * rp * rpp / square(r) + two * cube(rp / r) - two / cube(s)

    a = one + s + d0 * exp_s
    ap = one + d0 * exp_s
    app = d0 * exp_s
    theta3 = -app / square(a) + two * square(ap) / cube(a)
    jp = one / a + ellp / s - ell / square(s)
    jpp = -ap / square(a) + ellpp / s - two * ellp / square(s) + two * ell / cube(s)
    j3 = theta3 + ell3 / s - three * ellpp / square(s) + six * ellp / cube(s) - six * ell / pow_int(s, 4)

    return {
        "F_y": fy,
        "y_prime": yp,
        "y_second": ypp,
        "y_third": y3,
        "R": r,
        "ell": ell,
        "J_prime": jp,
        "J_second": jpp,
        "J_third": j3,
    }


def theta_f4_bound(Z: Decimal, d0: Interval) -> Interval:
    one = Interval.point(1)
    exp_z = Interval.point(Z).exp()
    B = d0 * exp_z
    A = one + B
    g0 = one + d0
    return (
        Interval.point(24) * pow_int(A, 4) / pow_int(g0, 5)
        + Interval.point(36) * square(A) * B / pow_int(g0, 4)
        + (Interval.point(6) * square(B) + Interval.point(8) * A * B) / cube(g0)
        + B / square(g0)
    )


def theta_simpson_interval(s_value: Decimal, n: int, f4_bound: Decimal, d0: Interval) -> tuple[Interval, Interval]:
    if n <= 0 or n % 2:
        raise ValueError("Simpson N must be a positive even integer")
    s = Interval.point(s_value)
    h = s / Interval.point(n)
    total = Interval.point(0)
    one = Interval.point(1)
    for k in range(n + 1):
        z = h * Interval.point(k)
        weight = 1 if k == 0 or k == n else 4 if k % 2 else 2
        fz = one / (one + z + d0 * z.exp())
        total = total + Interval.point(weight) * fz
    simpson = h * total / Interval.point(3)
    error = s / Interval.point(180) * pow_int(h, 4) * Interval.point(f4_bound)
    lower = (simpson - error).lo
    upper = (simpson + error).hi
    return Interval(lower, upper), error


def positive_series_upper(x: Decimal, start_factorial: int, terms: int = 80) -> Decimal:
    """Upper-bound sum_{k>=0} x^k/(k+start_factorial)! for 0<=x<1.

    `start_factorial=1` gives E1(x)=(e^x-1)/x.
    `start_factorial=2` gives E2(x)=(E1(x)-1)/x.
    """

    if x < 0 or x >= 1:
        raise ValueError(f"series helper expects 0<=x<1, got {x}")
    factorial = Decimal(1)
    for k in range(2, start_factorial + 1):
        factorial = _up(lambda factorial=factorial, k=k: factorial * Decimal(k))
    term = _up(lambda: Decimal(1) / factorial)
    total = term
    for k in range(terms):
        denom = Decimal(k + start_factorial + 1)
        term = _up(lambda term=term, denom=denom: term * x / denom)
        total = _up(lambda total=total, term=term: total + term)
    next_term = _up(lambda: term * x / Decimal(terms + start_factorial + 1))
    ratio = _up(lambda: x / Decimal(terms + start_factorial + 2))
    denominator = _down(lambda: Decimal(1) - ratio)
    tail = _up(lambda: next_term / denominator)
    return _up(lambda: total + tail)


def e1_derivative_positive_series_upper(x: Decimal, terms: int = 80) -> Decimal:
    """Upper-bound E1'(x) for E1(x)=(e^x-1)/x and 0<=x<1."""

    if x < 0 or x >= 1:
        raise ValueError(f"E1 derivative helper expects 0<=x<1, got {x}")
    term = Decimal("0.5")
    total = term
    # E1'(x)=sum_{k>=0} (k+1) x^k/(k+2)!.
    for k in range(terms):
        numerator = Decimal(k + 2)
        denominator = Decimal((k + 1) * (k + 3))
        term = _up(lambda term=term, numerator=numerator, denominator=denominator: term * x * numerator / denominator)
        total = _up(lambda total=total, term=term: total + term)
    ratio = _up(lambda: x * Decimal(terms + 2) / (Decimal(terms + 1) * Decimal(terms + 3)))
    denominator = _down(lambda: Decimal(1) - ratio)
    tail = _up(lambda: term * ratio / denominator)
    return _up(lambda: total + tail)


def endpoint_j_bundle(s_text: str, y_box: list[str], theta_n: int, f4_bound: Decimal, d0: Interval) -> dict[str, Interval | str | bool]:
    s = Interval.point(s_text)
    y = Interval.parse(y_box)
    branch_ok, branch_detail = branch_point_ok(s, y, d0)
    derivs = j_derivative_intervals(s, y, d0)
    theta, theta_error = theta_simpson_interval(dec(s_text), theta_n, f4_bound, d0)
    one = Interval.point(1)
    J = theta - one + derivs["ell"] / s
    out: dict[str, Interval | str | bool] = {
        "branch_ok": branch_ok,
        "branch_detail": branch_detail,
        "theta": theta,
        "theta_error": theta_error,
        "J": J,
    }
    out.update(derivs)
    return out


def check_negative_upper(claim: dict) -> CheckResult:
    iv = Interval.parse(claim["interval"])
    return CheckResult(
        claim["id"],
        iv.is_strictly_negative(),
        f"upper={iv.hi}",
    )


def check_positive_lower(claim: dict) -> CheckResult:
    iv = Interval.parse(claim["interval"])
    return CheckResult(
        claim["id"],
        iv.is_strictly_positive(),
        f"lower={iv.lo}",
    )


def check_branch_box(claim: dict, d0: Interval) -> CheckResult:
    s = Interval.parse(claim["s"])
    y = Interval.parse(claim["y"])
    fy = Fy_interval(s, y, d0)
    y_lo = Interval.point(y.lo)
    y_hi = Interval.point(y.hi)
    lower_edge = F_interval(s, y_lo, d0)
    upper_edge = F_interval(s, y_hi, d0)
    ok = fy.is_strictly_positive() and lower_edge.hi <= 0 and upper_edge.lo >= 0
    detail = (
        f"Fy={fy.to_json()}, "
        f"F(s,y_lo)={lower_edge.to_json()}, "
        f"F(s,y_hi)={upper_edge.to_json()}"
    )
    return CheckResult(claim["id"], ok, detail)


def check_branch_monotone_box(claim: dict, d0: Interval) -> CheckResult:
    s = Interval.parse(claim["s"])
    y = Interval.parse(claim["y"])
    fy = Fy_interval(s, y, d0)
    # F_s=e^{-s}(s-y-1).  If its sign is fixed on the rectangle, the two
    # appropriate corner checks cover the whole box because F_y>0.
    fs_factor = s - y - Interval.point(1)
    fs_factor_hi = fs_factor.hi
    fs_factor_lo = fs_factor.lo
    if fs_factor_hi < 0:
        lower_corner = F_interval(Interval.point(s.lo), Interval.point(y.lo), d0)
        upper_corner = F_interval(Interval.point(s.hi), Interval.point(y.hi), d0)
        fs_case = "Fs<0"
        corners_ok = lower_corner.hi <= 0 and upper_corner.lo >= 0
    elif fs_factor_lo > 0:
        lower_corner = F_interval(Interval.point(s.hi), Interval.point(y.lo), d0)
        upper_corner = F_interval(Interval.point(s.lo), Interval.point(y.hi), d0)
        fs_case = "Fs>0"
        corners_ok = lower_corner.hi <= 0 and upper_corner.lo >= 0
    else:
        lower_corner = F_interval(Interval.point(s.lo), Interval.point(y.lo), d0)
        upper_corner = F_interval(Interval.point(s.hi), Interval.point(y.hi), d0)
        fs_case = "Fs mixed"
        corners_ok = False
    ok = fy.is_strictly_positive() and corners_ok
    detail = (
        f"Fy={fy.to_json()}, Fs_case={fs_case}, "
        f"Fs_factor=[{fs_factor_lo},{fs_factor_hi}], "
        f"lower_corner={lower_corner.to_json()}, "
        f"upper_corner={upper_corner.to_json()}"
    )
    return CheckResult(claim["id"], ok, detail)


def check_branch_convex_s_box(claim: dict, d0: Interval) -> CheckResult:
    s = Interval.parse(claim["s"])
    y = Interval.parse(claim["y"])
    fy = Fy_interval(s, y, d0)

    # For fixed y, F_ss=e^{-s}(2-s+y).  When F_ss>0 on the box, F(s,y_lo)
    # is convex in s, so its maximum on the s-interval is at an endpoint.
    # For F(s,y_hi), the minimum is either at the stationary point s=1+y_hi
    # or at the relevant endpoint.
    fss_factor_lo = _down(lambda: Decimal(2) - s.hi + y.lo)
    convex_ok = fss_factor_lo > 0

    y_lo = Interval.point(y.lo)
    y_hi = Interval.point(y.hi)
    lower_left = F_interval(Interval.point(s.lo), y_lo, d0)
    lower_right = F_interval(Interval.point(s.hi), y_lo, d0)
    lower_ok = lower_left.hi <= 0 and lower_right.hi <= 0

    star_lo = _down(lambda: Decimal(1) + y.hi)
    star_hi = _up(lambda: Decimal(1) + y.hi)
    if star_lo >= s.lo and star_hi <= s.hi:
        upper_min = F_interval(Interval(star_lo, star_hi), y_hi, d0)
        upper_min_case = "stationary"
    elif s.hi < star_lo:
        # F_s<0 throughout the interval, so the minimum is at s_hi.
        upper_min = F_interval(Interval.point(s.hi), y_hi, d0)
        upper_min_case = "right_endpoint"
    elif s.lo > star_hi:
        # F_s>0 throughout the interval, so the minimum is at s_lo.
        upper_min = F_interval(Interval.point(s.lo), y_hi, d0)
        upper_min_case = "left_endpoint"
    else:
        # This should only happen if the rounded stationary interval straddles
        # an endpoint.  The full interval evaluation is conservative fallback.
        upper_min = F_interval(s, y_hi, d0)
        upper_min_case = "rounded_overlap"
    upper_ok = upper_min.lo >= 0

    ok = fy.is_strictly_positive() and convex_ok and lower_ok and upper_ok
    detail = (
        f"Fy={fy.to_json()}, Fss_factor_lo={fss_factor_lo}, "
        f"lower_endpoint_values=({lower_left.to_json()}, {lower_right.to_json()}), "
        f"upper_min_case={upper_min_case}, upper_min={upper_min.to_json()}"
    )
    return CheckResult(claim["id"], ok, detail)


def check_j_third_abs_bound(claim: dict, d0: Interval) -> CheckResult:
    s = Interval.parse(claim["s"])
    y = Interval.parse(claim["y"])
    bound = dec(claim["abs_bound"])
    j3 = j_derivative_intervals(s, y, d0)["J_third"]
    ok = j3.lo >= bound.copy_negate() and j3.hi <= bound
    return CheckResult(claim["id"], ok, f"J_third={j3.to_json()}, abs_bound={bound}")


def check_critical_window_concavity(claim: dict, d0: Interval) -> CheckResult:
    s = Interval.parse(claim["s"])
    y_window = Interval.parse(claim["y"])
    mu = dec(claim["mu"])
    j3_bound = dec(claim["j3_abs_bound"])
    theta_n = int(claim["theta_N"])
    f4_bound = dec(claim["theta_F4_bound"])
    f4_domain_right = dec(claim.get("theta_F4_domain_right", s.hi))

    parameters = (s.lo, s.hi, mu, j3_bound, f4_bound, f4_domain_right,
                  dec(claim["left"]["s"]), dec(claim["right"]["s"]))
    if not all(x.is_finite() for x in parameters):
        return CheckResult(claim["id"], False, "nonfinite critical-window parameter")
    if not (0 < s.lo < s.hi and mu > 0 and j3_bound >= 0 and f4_bound >= 0):
        return CheckResult(claim["id"], False, "require positive window and mu>0; nonnegative derivative bounds")
    if dec(claim["left"]["s"]) != s.lo or dec(claim["right"]["s"]) != s.hi:
        return CheckResult(claim["id"], False, "critical endpoints must equal window endpoints")
    if f4_domain_right < s.hi:
        return CheckResult(claim["id"], False, "F4 domain must cover both endpoint integrals")
    if theta_n < 2 or theta_n % 2:
        return CheckResult(claim["id"], False, "Simpson subdivision count must be positive and even")

    f4 = theta_f4_bound(f4_domain_right, d0)
    f4_ok = f4.hi <= f4_bound

    branch_claim = {"id": claim["id"], "s": claim["s"], "y": claim["y"]}
    branch = check_branch_monotone_box(branch_claim, d0)
    j3 = j_derivative_intervals(s, y_window, d0)["J_third"]
    j3_ok = j3.lo >= j3_bound.copy_negate() and j3.hi <= j3_bound

    left = endpoint_j_bundle(claim["left"]["s"], claim["left"]["y"], theta_n, f4_bound, d0)
    right = endpoint_j_bundle(claim["right"]["s"], claim["right"]["y"], theta_n, f4_bound, d0)
    endpoints_ok = bool(left["branch_ok"]) and bool(right["branch_ok"])

    left_j = left["J"]
    left_jp = left["J_prime"]
    left_jpp = left["J_second"]
    right_j = right["J"]
    right_jp = right["J_prime"]
    right_jpp = right["J_second"]
    assert isinstance(left_j, Interval)
    assert isinstance(left_jp, Interval)
    assert isinstance(left_jpp, Interval)
    assert isinstance(right_j, Interval)
    assert isinstance(right_jp, Interval)
    assert isinstance(right_jpp, Interval)

    width = _up(lambda: s.hi - s.lo)
    curvature_upper = _up(lambda: max(left_jpp.hi, right_jpp.hi) + j3_bound * width)
    curvature_ok = curvature_upper <= mu.copy_negate()

    left_slope = max(left_jp.hi, Decimal(0))
    right_slope = max(right_jp.lo.copy_negate(), Decimal(0))
    curvature_denom = _down(lambda: Decimal(2) * mu)
    left_correction = _up(lambda: (left_slope * left_slope) / curvature_denom)
    right_correction = _up(lambda: (right_slope * right_slope) / curvature_denom)
    left_upper = _up(lambda: left_j.hi + left_correction)
    right_upper = _up(lambda: right_j.hi + right_correction)
    ok = (
        f4_ok
        and branch.ok
        and j3_ok
        and endpoints_ok
        and curvature_ok
        and left_upper < 0
        and right_upper < 0
    )
    detail = (
        f"f4={f4.to_json()} <= {f4_bound}: {f4_ok}; "
        f"branch=({branch.ok}, {branch.detail}); "
        f"J3={j3.to_json()} <= {j3_bound}: {j3_ok}; "
        f"left_branch=({left['branch_ok']}, {left['branch_detail']}), "
        f"right_branch=({right['branch_ok']}, {right['branch_detail']}); "
        f"J_left={left_j.to_json()}, Jp_left={left_jp.to_json()}, Jpp_left={left_jpp.to_json()}; "
        f"J_right={right_j.to_json()}, Jp_right={right_jp.to_json()}, Jpp_right={right_jpp.to_json()}; "
        f"curvature_upper={curvature_upper}; "
        f"concavity_uppers=[{left_upper}, {right_upper}]"
    )
    return CheckResult(claim["id"], ok, detail)


def check_large_tail_left_rectangles(claim: dict, d0: Interval) -> CheckResult:
    """Verify the analytic tail bound for all s>=S.

    The proof uses a monotone left-rectangle bound for
    I_infty=int_0^infty dz/(1+z+d exp(z)) and the elementary correction bound
    recorded in the certificate plan.
    """

    S = dec(claim["S"])
    n = int(claim["N"])
    if S <= 0 or n <= 0:
        return CheckResult(claim["id"], False, "S and N must be positive")

    h = Interval.point(S) / Interval.point(n)
    total = Interval.point(0)
    one = Interval.point(1)
    for k in range(n):
        z = h * Interval.point(k)
        denom = one + z + d0 * z.exp()
        total = total + denom.reciprocal()
    integral_0_S = h * total

    s_iv = Interval.point(S)
    exp_minus_S = (-s_iv).exp()
    tail_integral = exp_minus_S / d0
    I_infty = integral_0_S + tail_integral

    first = exp_minus_S / d0
    second_factor = (s_iv + one) / square(s_iv)
    second_inner = Interval.point(S) * exp_minus_S / d0
    correction = first + second_factor * second_inner
    upper = I_infty - one + correction

    declared = Interval.parse(claim["declared_upper"]) if "declared_upper" in claim else None
    declared_ok = True
    if declared is not None:
        # The declared interval must contain the checker-computed upper bound.
        declared_ok = declared.lo <= upper.hi <= declared.hi
    ok = upper.hi < 0 and declared_ok
    detail = (
        f"S={S}, N={n}, integral_0_S={integral_0_S.to_json()}, "
        f"I_infty={I_infty.to_json()}, correction={correction.to_json()}, "
        f"tail_upper={upper.to_json()}"
    )
    if declared is not None:
        detail += f", declared_contains_computed_upper={declared_ok}"
    return CheckResult(claim["id"], ok, detail)


def check_small_endpoint_log_bound(claim: dict, gamma: Decimal, d0: Interval) -> CheckResult:
    S = dec(claim["S"])
    u = dec(claim["u_upper"])
    if S <= 0 or u <= 0 or u >= 1:
        return CheckResult(claim["id"], False, "S must be positive and u_upper must be in (0,1)")

    # For u=y/s, the branch equation becomes
    #   H(s,u)=d*u*E1(su)-(1-u)e^{-s}=0.
    # H_u>0 because all terms in d*(E1+s*u*E1')+e^{-s} are positive.
    # Since E1(su)>=1 and e^{-s}<=1, H(s,u_upper)>=d_lo*u_upper-(1-u_upper).
    h_lower = (d0 * Interval.point(u) - (Interval.point(1) - Interval.point(u))).lo
    branch_upper_ok = h_lower >= 0

    x = _up(lambda: S * u)
    e1_upper = positive_series_upper(x, 1)
    e2_upper = positive_series_upper(x, 2)
    theta_upper = _up(lambda: gamma * S)
    log_part_upper = _up(lambda: u * e1_upper + u * u * e2_upper)
    total_upper = _up(lambda: theta_upper - Decimal(1) + log_part_upper)
    ok = branch_upper_ok and total_upper < 0
    detail = (
        f"H_lower_at_u_upper={h_lower}, branch_upper_ok={branch_upper_ok}, "
        f"x=S*u={x}, E1_upper={e1_upper}, E2_upper={e2_upper}, "
        f"theta_upper={theta_upper}, log_part_upper={log_part_upper}, "
        f"small_endpoint_upper={total_upper}"
    )
    return CheckResult(claim["id"], ok, detail)


def check_right_value_cells(claim: dict, d0: Interval) -> CheckResult:
    left = dec(claim["left"])
    right = dec(claim["right"])
    cell_width = dec(claim["cell_width"])
    h_value = dec(claim["theta_mesh"])
    if left < 1 or right <= left or cell_width <= 0 or h_value <= 0:
        return CheckResult(claim["id"], False, "invalid right-value cell parameters")

    # Construct the partition in exact rational arithmetic.  Rounding a mesh
    # node upward would invalidate a decreasing-integrand left rectangle.
    left_q, right_q = Fraction(left), Fraction(right)
    width_q, mesh_q = Fraction(cell_width), Fraction(h_value)
    counts = [right_q / mesh_q, left_q / mesh_q,
              width_q / mesh_q, (right_q - left_q) / width_q]
    if any(q.denominator != 1 for q in counts):
        return CheckResult(claim["id"], False, "cell endpoints must align exactly with theta mesh")
    steps, first_index, cell_steps, cell_count = map(int, counts)
    endpoint_indices = {first_index + i * cell_steps for i in range(1, cell_count + 1)}

    one = Interval.point(1)
    h = Interval.point(h_value)
    total = Interval.point(0)
    theta_upper_by_index: dict[int, Interval] = {}
    for k in range(steps):
        z_iv = h * Interval.point(k)
        denom = one + z_iv + d0 * z_iv.exp()
        total = total + h * denom.reciprocal()
        if k + 1 in endpoint_indices:
            theta_upper_by_index[k + 1] = total

    worst_upper: Decimal | None = None
    worst_cell: tuple[Fraction, Fraction] | None = None
    all_ok = True
    for i in range(cell_count):
        a_q = left_q + i * width_q
        b_q = a_q + width_q
        a, b = interval_from_fraction(a_q), interval_from_fraction(b_q)
        theta_b = theta_upper_by_index[first_index + (i + 1) * cell_steps]
        exp_minus_a = (-a).exp()
        y_upper = (a * exp_minus_a / d0).hi
        exp_y_upper = Interval.point(y_upper).exp()
        ratio_upper = (((one + b) * exp_y_upper - one) / a).hi
        # This bound is >=1 for b>=a>=1, so replacing 1/s by 1/a is valid.
        if ratio_upper < 1:
            return CheckResult(claim["id"], False, "log-ratio upper must be nonnegative")
        log_upper = Interval.point(ratio_upper).ln().hi
        value_upper = (theta_b - one + Interval.point(log_upper) / a).hi
        if worst_upper is None or value_upper > worst_upper:
            worst_upper = value_upper
            worst_cell = (a_q, b_q)
        if value_upper >= 0:
            all_ok = False

    detail = (
        f"cells=[{left},{right}] width={cell_width}, theta_mesh={h_value}, "
        f"worst_cell={worst_cell}, worst_upper={worst_upper}"
    )
    return CheckResult(claim["id"], all_ok, detail)


def check_concavity_upper(claim: dict) -> CheckResult:
    value = Interval.parse(claim["value"])
    derivative = Interval.parse(claim["derivative"])
    mu = Interval.parse(claim["mu"])
    if not mu.is_strictly_positive():
        return CheckResult(claim["id"], False, f"mu must be positive: {mu.to_json()}")

    side = claim.get("side", "left")
    if side == "left":
        slope = max(derivative.hi, Decimal(0))
    elif side == "right":
        slope = max(derivative.lo.copy_negate(), Decimal(0))
    else:
        raise ValueError(f"unknown concavity side: {side}")

    slope_square_upper = _up(lambda: slope * slope)
    correction = Interval.point(slope_square_upper) / (Interval.point(2) * mu)
    upper = value + correction
    ok = upper.hi < 0
    return CheckResult(
        claim["id"],
        ok,
        f"side={side}, slope_part={slope}, concavity_upper={upper.to_json()}",
    )


def eval_power_series_interval(coeffs: list[list[str] | str], s: Interval) -> Interval:
    total = Interval.point(0)
    for raw in reversed(coeffs):
        total = total * s + Interval.parse(raw)
    return total


def interval_from_fraction(value: Fraction) -> Interval:
    numerator = Decimal(value.numerator)
    denominator = Decimal(value.denominator)
    return Interval(_down(lambda: numerator / denominator), _up(lambda: numerator / denominator))


def decimal_rational(value: str | Decimal) -> Fraction:
    return Fraction(str(value))


def poly_mul_frac(a: list[Fraction], b: list[Fraction], n: int) -> list[Fraction]:
    out = [Fraction(0)] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < n:
                out[i + j] += x * y
    return out


def poly_sub_frac(a: list[Fraction], b: list[Fraction], n: int) -> list[Fraction]:
    return [
        (a[i] if i < len(a) else Fraction(0))
        - (b[i] if i < len(b) else Fraction(0))
        for i in range(n)
    ]


def poly_scale_frac(a: list[Fraction], c: Fraction, n: int) -> list[Fraction]:
    return [(a[i] if i < len(a) else Fraction(0)) * c for i in range(n)]


def poly_exp_frac(a: list[Fraction], n: int) -> list[Fraction]:
    out = [Fraction(0)] * n
    out[0] = Fraction(1)
    if a[0] != 0:
        raise ValueError("exact series exp helper expects zero constant term")
    for k in range(1, n):
        total = Fraction(0)
        for j in range(1, k + 1):
            total += j * a[j] * out[k - j]
        out[k] = total / k
    return out


def implicit_f_coeffs_frac(y: list[Fraction], n: int, d: Fraction) -> list[Fraction]:
    ey = poly_exp_frac(y, n)
    term1 = [d * (ey[i] - (1 if i == 0 else 0)) for i in range(n)]
    ems = [Fraction((-1) ** k, factorial(k)) for k in range(n)]
    s_minus_y = [Fraction(0)] * n
    s_minus_y[1] = Fraction(1)
    for i in range(n):
        s_minus_y[i] -= y[i]
    term2 = poly_mul_frac(s_minus_y, ems, n)
    return [term1[i] - term2[i] for i in range(n)]


def solve_y_series_frac(n: int, d: Fraction) -> list[Fraction]:
    # Differentiating d*exp(s)*(exp(y)-1)=s-y gives
    # (1+d*exp(s)+s-y)*y' = 1-s+y.
    # At degree k, all terms except (1+d)*(k+1)*y[k+1]
    # depend only on coefficients already computed. Arithmetic stays exact.
    y = [Fraction(0)] * n
    for k in range(n - 1):
        rhs = Fraction(1) if k == 0 else y[k] - (1 if k == 1 else 0)
        known = sum(
            ((d / factorial(i) + (1 if i == 1 else 0) - y[i])
             * (k - i + 1) * y[k - i + 1] for i in range(1, k + 1)),
            Fraction(0),
        )
        y[k + 1] = (rhs - known) / ((1 + d) * (k + 1))
    return y


def reciprocal_series_frac(a: list[Fraction], n: int) -> list[Fraction]:
    out = [Fraction(0)] * n
    out[0] = Fraction(1) / a[0]
    for k in range(1, n):
        total = Fraction(0)
        for j in range(1, k + 1):
            total += a[j] * out[k - j]
        out[k] = -total / a[0]
    return out


def e1_series_of_zero_constant_frac(x: list[Fraction], n: int) -> list[Fraction]:
    """Return E1(x)=sum_{k>=0} x^k/(k+1)! through degree n-1."""

    if x[0] != 0:
        raise ValueError("E1 composition expects zero constant term")
    # Exact formal division x*E1(x)=exp(x)-1. Factoring out the first
    # nonzero power makes the divisor invertible. Zero-pad the polynomial
    # before exp so all coefficients needed by the division are available.
    m = next((i for i in range(1, n) if x[i]), None)
    if m is None:
        return [Fraction(1)] + [Fraction(0)] * (n - 1)
    extended = x[:n] + [Fraction(0)] * m
    ex = poly_exp_frac(extended, n + m)
    out = [Fraction(0)] * n
    for k in range(n):
        known = sum((extended[m+j] * out[k-j] for j in range(1, k+1)), Fraction(0))
        out[k] = (ex[m+k] - known) / x[m]
    return out


def phi_u_series_frac(u: list[Fraction], n: int, d: Fraction) -> list[Fraction]:
    """Return Phi(s,u)=1/(1+d exp(s) E1(su)) through degree n-1."""

    s = [Fraction(0)] * n
    if n > 1:
        s[1] = Fraction(1)
    su = poly_mul_frac(s, u, n)
    e1 = e1_series_of_zero_constant_frac(su, n)
    exp_s = [Fraction(1, factorial(k)) for k in range(n)]
    denom = poly_scale_frac(poly_mul_frac(exp_s, e1, n), d, n)
    denom[0] += Fraction(1)
    return reciprocal_series_frac(denom, n)


def log_one_plus_series_frac(u: list[Fraction], n: int) -> list[Fraction]:
    if u[0] != 0:
        raise ValueError("exact log series helper expects zero constant term")
    out = [Fraction(0)] * n
    # (1+u)*(log(1+u))'=u', compared coefficient by coefficient.
    for k in range(1, n):
        known = sum((j * out[j] * u[k-j] for j in range(1, k)), Fraction(0))
        out[k] = u[k] - known/k
    return out


def left_j_series_frac(n: int, gamma: Fraction) -> list[Fraction]:
    # R/s and log(R/s)/s each shift coefficients down by one.  Compute two
    # extra orders so the last returned coefficients are not truncated away.
    requested_order = n
    n += 2
    d = Fraction(1) / gamma - 1
    y = solve_y_series_frac(n, d)
    ey = poly_exp_frac(y, n)
    one_plus_s = [Fraction(0)] * n
    one_plus_s[0] = Fraction(1)
    one_plus_s[1] = Fraction(1)
    prod = poly_mul_frac(one_plus_s, ey, n)
    r = prod[:]
    r[0] -= 1
    for i in range(n):
        r[i] -= y[i]
    r_over_s = [r[i + 1] if i + 1 < n else Fraction(0) for i in range(n)]

    r0 = r_over_s[0]
    u = [Fraction(0)] * n
    for i in range(1, n):
        u[i] = r_over_s[i] / r0
    log_r_over_s = log_one_plus_series_frac(u, n)

    denom = [Fraction(0)] * n
    denom[0] = 1 + d
    denom[1] = 1
    for k in range(1, n):
        denom[k] += d / factorial(k)
    integrand = reciprocal_series_frac(denom, n)
    integral = [Fraction(0)] * n
    for k in range(n - 1):
        integral[k + 1] = integrand[k] / (k + 1)

    # The constant log(r0) only contributes to J[0], so it is irrelevant for
    # J'' and J''' and is omitted from this exact rational coefficient list.
    j = [Fraction(0)] * n
    for i in range(n):
        j[i] += integral[i]
    for i in range(n - 1):
        j[i] += log_r_over_s[i + 1]
    return j[:requested_order]


def left_derivative_coefficients(
    gamma: Decimal | None,
    order: int,
    derivative: int,
    degree: int,
) -> list[Interval]:
    if gamma is None:
        raise ValueError("left series coefficient check requires Gamma0")
    if order < degree + derivative + 1:
        raise ValueError("series order is too small for requested derivative degree")
    j = left_j_series_frac(order, decimal_rational(gamma))
    coeffs: list[Interval] = []
    for n in range(degree + 1):
        k = n + derivative
        multiplier = Fraction(1)
        for shift in range(derivative):
            multiplier *= k - shift
        coeffs.append(interval_from_fraction(multiplier * j[k]))
    return coeffs


def weighted_norm_upper_frac(coeffs: list[Fraction], radius: Decimal) -> Decimal:
    if radius < 0:
        raise ValueError("weighted norm radius must be nonnegative")
    total = Decimal(0)
    power = Decimal(1)
    for coeff in coeffs:
        term = interval_from_fraction(abs(coeff)).hi
        total = _up(lambda total=total, term=term, power=power: total + term * power)
        power = _up(lambda power=power: power * radius)
    return total


def check_left_series_majorant_candidate(
    claim: dict,
    d0: Interval,
    gamma: Decimal | None,
) -> CheckResult:
    b = dec(claim["B"])
    b_interval = Interval.point(b)
    mu = dec(claim["mu"])
    j2_tail = dec(claim["j2_tail_abs_bound"])
    j3_tail = dec(claim["j3_tail_abs_bound"])
    f4_bound = dec(claim["theta_F4_bound"])
    f4_domain_right = dec(claim.get("theta_F4_domain_right", b))
    endpoint_s = dec(claim["endpoint"]["s"])
    theta_n = int(claim["theta_N"])
    if not all(x.is_finite() for x in (b, mu, j2_tail, j3_tail, f4_bound, f4_domain_right, endpoint_s)):
        return CheckResult(claim["id"], False, "nonfinite left-series parameter")
    if b <= 0 or mu <= 0 or j2_tail < 0 or j3_tail < 0 or f4_bound < 0:
        return CheckResult(claim["id"], False, "require B>0, mu>0 and nonnegative error bounds")
    if endpoint_s != b:
        return CheckResult(claim["id"], False, "left-series endpoint must equal B")
    if f4_domain_right < b:
        return CheckResult(claim["id"], False, "F4 domain must cover the endpoint integral")
    if theta_n < 2 or theta_n % 2:
        return CheckResult(claim["id"], False, "Simpson subdivision count must be positive and even")
    f4 = theta_f4_bound(f4_domain_right, d0)
    if f4.hi > f4_bound:
        return CheckResult(claim["id"], False, f"F4 bound not proved: {f4.to_json()} exceeds {f4_bound}")

    series_order = int(claim.get("series_order", 40))
    j2_degree = int(claim.get("j2_degree", len(claim.get("j2_coefficients", [])) - 1))
    j3_degree = int(claim.get("j3_degree", len(claim.get("j3_coefficients", [])) - 1))
    j2_coefficients = left_derivative_coefficients(gamma, series_order, 2, j2_degree)
    j3_coefficients = left_derivative_coefficients(gamma, series_order, 3, j3_degree)

    j2_at_b = eval_power_series_interval([c.to_json() for c in j2_coefficients], b_interval)
    j2_upper = _up(lambda: j2_at_b.hi + j2_tail)
    j2_ok = j2_upper <= mu.copy_negate()

    j3_box = eval_power_series_interval([c.to_json() for c in j3_coefficients], Interval(Decimal(0), b))
    j3_lower = _down(lambda: j3_box.lo - j3_tail)
    j3_ok = j3_lower >= 0

    endpoint = endpoint_j_bundle(
        claim["endpoint"]["s"],
        claim["endpoint"]["y"],
        int(claim["theta_N"]),
        dec(claim["theta_F4_bound"]),
        d0,
    )
    endpoint_ok = bool(endpoint["branch_ok"])
    endpoint_j = endpoint["J"]
    endpoint_jp = endpoint["J_prime"]
    assert isinstance(endpoint_j, Interval)
    assert isinstance(endpoint_jp, Interval)

    slope = max(endpoint_jp.lo.copy_negate(), Decimal(0))
    curvature_denom = _down(lambda: Decimal(2) * mu)
    correction = _up(lambda: (slope * slope) / curvature_denom)
    concavity_upper = _up(lambda: endpoint_j.hi + correction)

    ok = j2_ok and j3_ok and endpoint_ok and concavity_upper < 0
    detail = (
        f"B={b}, mu={mu}, J2_poly_at_B={j2_at_b.to_json()}, "
        f"J2_upper_with_tail={j2_upper}, J3_poly_box={j3_box.to_json()}, "
        f"J3_lower_with_tail={j3_lower}, "
        f"series_order={series_order}, j2_degree={j2_degree}, j3_degree={j3_degree}, "
        f"endpoint_branch=({endpoint_ok}, {endpoint['branch_detail']}), "
        f"endpoint_J={endpoint_j.to_json()}, endpoint_Jp={endpoint_jp.to_json()}, "
        f"concavity_upper={concavity_upper}; "
        "candidate note: finite coefficients are recomputed exactly over rationals; "
        "the infinite tail majorant must be discharged separately before this "
        "can be a final proof claim"
    )
    return CheckResult(claim["id"], ok, detail)


def check_left_u_contraction_bound(claim: dict, d0: Interval) -> CheckResult:
    b = dec(claim["B"])
    u_norm = dec(claim["u_norm_bound"])
    target = dec(claim["L_upper_bound"])
    if b <= 0 or u_norm <= 0 or target <= 0:
        return CheckResult(claim["id"], False, "B, u_norm_bound, and L_upper_bound must be positive")
    x = _up(lambda: b * u_norm)
    if x >= 1:
        return CheckResult(claim["id"], False, f"B*u_norm_bound must be <1 for this helper, got {x}")

    exp_b = Interval.point(b).exp().hi
    e1 = positive_series_upper(x, 1)
    e1p = e1_derivative_positive_series_upper(x)
    a0_lower = _down(lambda: Decimal(1) + d0.lo)
    rest_upper = _up(lambda: d0.hi * (exp_b * e1 - Decimal(1)))
    denom_lower = _down(lambda: a0_lower - rest_upper)
    if denom_lower <= 0:
        return CheckResult(
            claim["id"],
            False,
            f"Neumann denominator lower is nonpositive: {denom_lower}",
        )
    inv_norm_upper = _up(lambda: Decimal(1) / denom_lower)
    l_upper = _up(lambda: d0.hi * exp_b * b * e1p * inv_norm_upper * inv_norm_upper)
    ok = l_upper <= target
    detail = (
        f"B={b}, u_norm_bound={u_norm}, x=B*U={x}, expB_upper={exp_b}, "
        f"E1_upper={e1}, E1p_upper={e1p}, A0_lower={a0_lower}, "
        f"rest_upper={rest_upper}, denom_lower={denom_lower}, "
        f"inv_norm_upper={inv_norm_upper}, L_upper={l_upper}, target={target}"
    )
    return CheckResult(claim["id"], ok, detail)


def check_left_u_residual_bound(
    claim: dict,
    d0: Interval,
    gamma: Decimal | None,
) -> CheckResult:
    if gamma is None:
        raise ValueError("left_u_residual_bound requires Gamma0")
    b = dec(claim["B"])
    aux_radius = dec(claim["aux_radius"])
    degree = int(claim["polynomial_degree"])
    residual_order = int(claim["residual_order"])
    declared_residual = dec(claim["residual_norm_upper_bound"])
    declared_error = dec(claim["u_error_norm_upper_bound"])
    declared_l = dec(claim["L_upper_bound"])
    if b <= 0 or aux_radius <= b or degree <= 0 or residual_order <= degree:
        return CheckResult(
            claim["id"],
            False,
            "need 0<B<aux_radius and residual_order>polynomial_degree>0",
        )

    gamma_frac = decimal_rational(gamma)
    d_frac = Fraction(1) / gamma_frac - 1
    y = solve_y_series_frac(degree + 1, d_frac)
    p = [y[i + 1] for i in range(degree)]
    p_padded = p + [Fraction(0)] * (residual_order - degree)
    phi = phi_u_series_frac(p_padded, residual_order, d_frac)
    residual = poly_sub_frac(p_padded, phi, residual_order)

    low_coeffs_zero = all(c == 0 for c in residual[:degree])
    finite_residual = weighted_norm_upper_frac(residual, b)

    p_aux_norm = weighted_norm_upper_frac(p, aux_radius)
    x_aux = _up(lambda: aux_radius * p_aux_norm)
    if x_aux >= 1:
        return CheckResult(claim["id"], False, f"aux_radius*||p|| must be <1, got {x_aux}")
    exp_aux = Interval.point(aux_radius).exp().hi
    e1_aux = positive_series_upper(x_aux, 1)
    a0_lower = _down(lambda: Decimal(1) + d0.lo)
    rest_upper = _up(lambda: d0.hi * (exp_aux * e1_aux - Decimal(1)))
    denom_lower = _down(lambda: a0_lower - rest_upper)
    if denom_lower <= 0:
        return CheckResult(claim["id"], False, f"aux Neumann denominator is nonpositive: {denom_lower}")
    phi_aux_norm = _up(lambda: Decimal(1) / denom_lower)
    rho = _up(lambda: b / aux_radius)
    rho_power = Decimal(1)
    for _ in range(residual_order):
        rho_power = _up(lambda rho_power=rho_power: rho_power * rho)
    analytic_tail = _up(lambda: phi_aux_norm * rho_power)
    residual_total = _up(lambda: finite_residual + analytic_tail)

    contraction_claim = {
        "id": claim["id"] + "-contraction",
        "kind": "left_u_contraction_bound",
        "B": claim["B"],
        "u_norm_bound": claim.get("u_norm_bound", "1"),
        "L_upper_bound": claim["L_upper_bound"],
    }
    contraction = check_left_u_contraction_bound(contraction_claim, d0)
    if contraction.ok:
        l_for_error = declared_l
    else:
        l_for_error = Decimal(1)
    if l_for_error >= 1:
        error_bound = Decimal("Infinity")
    else:
        error_denom = _down(lambda: Decimal(1) - l_for_error)
        error_bound = _up(lambda: residual_total / error_denom)
    derived_u_norm_bound = None
    derived_u_norm_ok = True
    if "derived_u_norm_upper_bound" in claim:
        declared_u_norm = dec(claim["derived_u_norm_upper_bound"])
        p_norm_b = weighted_norm_upper_frac(p, b)
        derived_u_norm_bound = _up(lambda: p_norm_b + error_bound)
        derived_u_norm_ok = derived_u_norm_bound <= declared_u_norm and declared_u_norm <= dec(
            contraction_claim["u_norm_bound"]
        )

    ok = (
        low_coeffs_zero
        and contraction.ok
        and residual_total <= declared_residual
        and error_bound <= declared_error
        and derived_u_norm_ok
    )
    detail = (
        f"B={b}, degree={degree}, residual_order={residual_order}, "
        f"low_coeffs_zero={low_coeffs_zero}, finite_residual_norm={finite_residual}, "
        f"aux_radius={aux_radius}, p_aux_norm={p_aux_norm}, x_aux={x_aux}, "
        f"exp_aux={exp_aux}, E1_aux={e1_aux}, denom_lower={denom_lower}, "
        f"phi_aux_norm={phi_aux_norm}, rho={rho}, analytic_tail={analytic_tail}, "
        f"residual_total={residual_total} <= {declared_residual}, "
        f"contraction=({contraction.ok}, {contraction.detail}), "
        f"u_error_bound={error_bound} <= {declared_error}"
    )
    if derived_u_norm_bound is not None:
        detail += (
            f", derived_u_norm_bound={derived_u_norm_bound} <= "
            f"{claim['derived_u_norm_upper_bound']} <= contraction_ball="
            f"{contraction_claim['u_norm_bound']}"
        )
    return CheckResult(claim["id"], ok, detail)


def log_one_minus_abs_series_upper(z: Decimal) -> Decimal:
    """Upper-bound -log(1-z)/z for 0<z<1."""

    if z <= 0 or z >= 1:
        raise ValueError(f"log majorant expects z in (0,1), got {z}")
    ln_iv = Interval.point(_down(lambda: Decimal(1) - z)).ln()
    return _up(lambda: ln_iv.lo.copy_negate() / z)


def derivative_cauchy_factor(derivative: int, start_k: int, b: Decimal, radius: Decimal) -> Decimal:
    rho = _up(lambda: b / radius)
    total = Decimal(0)
    power = Decimal(1)
    for _ in range(start_k):
        power = _up(lambda power=power: power * rho)
    k = start_k
    # The tail after this many terms is far below the checker precision for the
    # radii used here; we still add a geometric remainder for auditability.
    max_k = start_k + 1000
    while k < max_k:
        multiplier = Decimal(1)
        for shift in range(derivative):
            multiplier = _up(lambda multiplier=multiplier, shift=shift: multiplier * Decimal(k - shift))
        term = _up(lambda multiplier=multiplier, power=power: multiplier * power)
        total = _up(lambda total=total, term=term: total + term)
        k += 1
        power = _up(lambda power=power: power * rho)

    next_multiplier = Decimal(1)
    for shift in range(derivative):
        next_multiplier = _up(lambda next_multiplier=next_multiplier, shift=shift: next_multiplier * Decimal(k - shift))
    next_term = _up(lambda: next_multiplier * power)
    ratio = _up(lambda: rho * Decimal(k + 1) / Decimal(k + 1 - derivative))
    if ratio >= 1:
        return Decimal("Infinity")
    denominator = _down(lambda: Decimal(1) - ratio)
    remainder = _up(lambda: next_term / denominator)
    raw = _up(lambda: total + remainder)
    scale = Decimal(1)
    for _ in range(derivative):
        scale = _down(lambda scale=scale: scale * b)
    return _up(lambda: raw / scale)


def check_left_j_derivative_tail_majorant(
    claim: dict,
    gamma: Decimal | None,
    d0: Interval,
) -> CheckResult:
    if gamma is None:
        raise ValueError("left_j_derivative_tail_majorant requires Gamma0")
    b = dec(claim["B"])
    radius = dec(claim["norm_radius"])
    u_norm = dec(claim["u_norm_bound"])
    series_order = int(claim["series_order"])
    j2_degree = int(claim["j2_degree"])
    j3_degree = int(claim["j3_degree"])
    j2_target = dec(claim["j2_tail_abs_bound"])
    j3_target = dec(claim["j3_tail_abs_bound"])
    if b <= 0 or radius <= b or u_norm <= 0 or series_order <= j3_degree + 4:
        return CheckResult(claim["id"], False, "invalid tail-majorant parameters")

    exp_r = Interval.point(radius).exp().hi
    theta_rest = _up(lambda: radius + d0.hi * (exp_r - Decimal(1)))
    theta_a0 = _down(lambda: Decimal(1) + d0.lo)
    theta_denom = _down(lambda: theta_a0 - theta_rest)
    if theta_denom <= 0:
        return CheckResult(claim["id"], False, f"theta norm denominator is nonpositive: {theta_denom}")
    theta_norm = _up(lambda: radius / theta_denom)

    x = _up(lambda: radius * u_norm)
    if x >= 1:
        return CheckResult(claim["id"], False, f"radius*u_norm must be <1, got {x}")
    e2 = positive_series_upper(x, 2)
    c_norm = _up(lambda: u_norm + (Decimal(1) + radius) * u_norm * u_norm * e2)
    z = _up(lambda: radius * c_norm)
    if z >= 1:
        return CheckResult(claim["id"], False, f"log argument norm radius*C must be <1, got {z}")
    elog = log_one_minus_abs_series_upper(z)
    log_part_norm = _up(lambda: c_norm * elog)
    j_norm = _up(lambda: theta_norm + Decimal(1) + log_part_norm)

    j = left_j_series_frac(series_order, decimal_rational(gamma))

    def finite_derivative_tail(derivative: int, degree: int) -> Decimal:
        start_k = degree + derivative + 1
        total = Decimal(0)
        for k in range(start_k, series_order):
            multiplier = Fraction(1)
            for shift in range(derivative):
                multiplier *= k - shift
            coeff = abs(multiplier * j[k])
            coeff_up = interval_from_fraction(coeff).hi
            power = Decimal(1)
            for _ in range(k - derivative):
                power = _up(lambda power=power: power * b)
            total = _up(lambda total=total, coeff_up=coeff_up, power=power: total + coeff_up * power)
        return total

    j2_finite = finite_derivative_tail(2, j2_degree)
    j3_finite = finite_derivative_tail(3, j3_degree)
    j2_cauchy_factor = derivative_cauchy_factor(2, series_order, b, radius)
    j3_cauchy_factor = derivative_cauchy_factor(3, series_order, b, radius)
    j2_cauchy = _up(lambda: j_norm * j2_cauchy_factor)
    j3_cauchy = _up(lambda: j_norm * j3_cauchy_factor)
    j2_total = _up(lambda: j2_finite + j2_cauchy)
    j3_total = _up(lambda: j3_finite + j3_cauchy)

    ok = j2_total <= j2_target and j3_total <= j3_target
    detail = (
        f"B={b}, norm_radius={radius}, u_norm_bound={u_norm}, "
        f"theta_norm={theta_norm}, C_norm={c_norm}, z=R*C={z}, "
        f"Elog_abs_norm={elog}, J_norm={j_norm}, series_order={series_order}, "
        f"J2_finite_tail={j2_finite}, J2_cauchy={j2_cauchy}, "
        f"J2_total={j2_total} <= {j2_target}, "
        f"J3_finite_tail={j3_finite}, J3_cauchy={j3_cauchy}, "
        f"J3_total={j3_total} <= {j3_target}"
    )
    return CheckResult(claim["id"], ok, detail)


def check_left_compact_series_proof(
    claim: dict,
    d0: Interval,
    gamma: Decimal | None,
) -> CheckResult:
    """Verify the whole left compact series route as one derived claim."""

    finite_claim = {
        "id": claim["id"] + "-finite-series",
        "kind": "left_series_majorant_candidate",
        "B": claim["B"],
        "mu": claim["mu"],
        "series_order": claim["finite_series_order"],
        "j2_degree": claim["j2_degree"],
        "j3_degree": claim["j3_degree"],
        "j2_tail_abs_bound": claim["j2_tail_abs_bound"],
        "j3_tail_abs_bound": claim["j3_tail_abs_bound"],
        "endpoint": claim["endpoint"],
        "theta_N": claim["theta_N"],
        "theta_F4_bound": claim["theta_F4_bound"],
        "theta_F4_domain_right": claim["theta_F4_domain_right"],
    }
    tail_claim = {
        "id": claim["id"] + "-tail-majorant",
        "kind": "left_j_derivative_tail_majorant",
        "B": claim["B"],
        "norm_radius": claim["norm_radius"],
        "u_norm_bound": claim["u_norm_bound"],
        "series_order": claim["tail_series_order"],
        "j2_degree": claim["j2_degree"],
        "j3_degree": claim["j3_degree"],
        "j2_tail_abs_bound": claim["j2_tail_abs_bound"],
        "j3_tail_abs_bound": claim["j3_tail_abs_bound"],
    }
    u_radius_claim = {
        "id": claim["id"] + "-u-radius",
        "kind": "left_u_residual_bound",
        "B": claim["norm_radius"],
        "aux_radius": claim["u_aux_radius"],
        "polynomial_degree": claim["u_polynomial_degree"],
        "residual_order": claim["u_residual_order"],
        "u_norm_bound": claim["u_ball_norm_bound"],
        "L_upper_bound": claim["u_L_upper_bound"],
        "residual_norm_upper_bound": claim["u_residual_norm_upper_bound"],
        "u_error_norm_upper_bound": claim["u_error_norm_upper_bound"],
        "derived_u_norm_upper_bound": claim["u_norm_bound"],
    }
    u_radius = check_left_u_residual_bound(u_radius_claim, d0, gamma)
    finite = check_left_series_majorant_candidate(finite_claim, d0, gamma)
    tail = check_left_j_derivative_tail_majorant(tail_claim, gamma, d0)
    ok = u_radius.ok and finite.ok and tail.ok
    detail = (
        f"u_radius=({u_radius.ok}, {u_radius.detail}); "
        f"finite_series=({finite.ok}, {finite.detail}); "
        f"tail_majorant=({tail.ok}, {tail.detail})"
    )
    return CheckResult(claim["id"], ok, detail)


def check_curvature_decreasing_file(
    claim: dict,
    d0: Interval,
    base_dir: Path,
    gamma: Decimal | None,
) -> CheckResult:
    path = Path(claim["rows_file"])
    if not path.is_absolute():
        path = base_dir / path
    data = json.loads(path.read_text(encoding="utf-8"))
    constants_ok = constants_metadata_ok(data.get("constants", {}), gamma)
    rows_cover = row_transcript_cover_ok(data)

    endpoint = data["endpoint"]
    endpoint_bundle = j_derivative_intervals(
        Interval.point(endpoint["s"]),
        Interval.parse(endpoint["y"]),
        d0,
    )
    endpoint_branch_ok, endpoint_branch_detail = branch_point_ok(
        Interval.point(endpoint["s"]),
        Interval.parse(endpoint["y"]),
        d0,
    )
    endpoint_jp = endpoint_bundle["J_prime"]
    endpoint_at_range_left = rows_cover.ok and dec(endpoint["s"]) == dec(data["range"][0])
    endpoint_ok = endpoint_branch_ok and endpoint_jp.hi < 0 and endpoint_at_range_left

    worst_j2_hi: Decimal | None = None
    worst_row: dict | None = None
    failed_detail: str | None = None
    for idx, row in enumerate(data["rows"]):
        branch = check_branch_monotone_box({"id": f"row-{idx}", "s": row["s"], "y": row["y"]}, d0)
        if not branch.ok:
            failed_detail = f"branch row {idx} failed: {branch.detail}"
            break
        derivs = j_derivative_intervals(Interval.parse(row["s"]), Interval.parse(row["y"]), d0)
        j2 = derivs["J_second"]
        if worst_j2_hi is None or j2.hi > worst_j2_hi:
            worst_j2_hi = j2.hi
            worst_row = {"index": idx, "s": row["s"], "J_second": j2.to_json()}
        if j2.hi >= 0:
            failed_detail = f"J_second row {idx} nonnegative: {j2.to_json()}"
            break

    ok = constants_ok.ok and rows_cover.ok and endpoint_ok and failed_detail is None
    detail = (
        f"file={path.name}, rows={len(data['rows'])}, "
        f"constants=({constants_ok.ok}, {constants_ok.detail}), "
        f"row_cover=({rows_cover.ok}, {rows_cover.detail}), "
        f"endpoint_at_range_left={endpoint_at_range_left}, "
        f"endpoint_branch=({endpoint_branch_ok}, {endpoint_branch_detail}), "
        f"endpoint_J_prime={endpoint_jp.to_json()}, "
        f"worst_row={worst_row}"
    )
    if failed_detail is not None:
        detail += f", failure={failed_detail}"
    return CheckResult(claim["id"], ok, detail)


def check_derivative_negative_file(
    claim: dict,
    d0: Interval,
    base_dir: Path,
    gamma: Decimal | None,
) -> CheckResult:
    path = Path(claim["rows_file"])
    if not path.is_absolute():
        path = base_dir / path
    data = json.loads(path.read_text(encoding="utf-8"))
    constants_ok = constants_metadata_ok(data.get("constants", {}), gamma)
    rows_cover = row_transcript_cover_ok(data)

    worst_jp_hi: Decimal | None = None
    worst_row: dict | None = None
    failed_detail: str | None = None
    for idx, row in enumerate(data["rows"]):
        branch_claim = {"id": f"row-{idx}", "s": row["s"], "y": row["y"]}
        branch = check_branch_monotone_box(branch_claim, d0)
        if not branch.ok:
            fallback_branch = check_branch_convex_s_box(branch_claim, d0)
            if fallback_branch.ok:
                branch = fallback_branch
        if not branch.ok:
            fallback_branch = check_branch_box(branch_claim, d0)
            if fallback_branch.ok:
                branch = fallback_branch
        if not branch.ok:
            failed_detail = f"branch row {idx} failed: {branch.detail}"
            break
        derivs = j_derivative_intervals(Interval.parse(row["s"]), Interval.parse(row["y"]), d0)
        jp = derivs["J_prime"]
        if worst_jp_hi is None or jp.hi > worst_jp_hi:
            worst_jp_hi = jp.hi
            worst_row = {"index": idx, "s": row["s"], "J_prime": jp.to_json()}
        if jp.hi >= 0:
            failed_detail = f"J_prime row {idx} nonnegative: {jp.to_json()}"
            break

    ok = constants_ok.ok and rows_cover.ok and failed_detail is None
    detail = (
        f"file={path.name}, rows={len(data['rows'])}, "
        f"constants=({constants_ok.ok}, {constants_ok.detail}), "
        f"row_cover=({rows_cover.ok}, {rows_cover.detail}), "
        f"worst_row={worst_row}"
    )
    if failed_detail is not None:
        detail += f", failure={failed_detail}"
    return CheckResult(claim["id"], ok, detail)


def check_claim(
    claim: dict,
    d0: Interval,
    gamma: Decimal | None = None,
    base_dir: Path | None = None,
) -> CheckResult:
    kind = claim["kind"]
    if kind == "negative_upper":
        return check_negative_upper(claim)
    if kind == "positive_lower":
        return check_positive_lower(claim)
    if kind == "branch_box":
        return check_branch_box(claim, d0)
    if kind == "branch_monotone_box":
        return check_branch_monotone_box(claim, d0)
    if kind == "branch_convex_s_box":
        return check_branch_convex_s_box(claim, d0)
    if kind == "j_third_abs_bound":
        return check_j_third_abs_bound(claim, d0)
    if kind == "critical_window_concavity":
        return check_critical_window_concavity(claim, d0)
    if kind == "large_tail_left_rectangles":
        return check_large_tail_left_rectangles(claim, d0)
    if kind == "small_endpoint_log_bound":
        if gamma is None:
            raise ValueError("small_endpoint_log_bound requires Gamma0")
        return check_small_endpoint_log_bound(claim, gamma, d0)
    if kind == "right_value_cells":
        return check_right_value_cells(claim, d0)
    if kind == "curvature_decreasing_file":
        if base_dir is None:
            raise ValueError("curvature_decreasing_file requires certificate base_dir")
        return check_curvature_decreasing_file(claim, d0, base_dir, gamma)
    if kind == "derivative_negative_file":
        if base_dir is None:
            raise ValueError("derivative_negative_file requires certificate base_dir")
        return check_derivative_negative_file(claim, d0, base_dir, gamma)
    if kind == "concavity_upper":
        return check_concavity_upper(claim)
    if kind == "left_series_majorant_candidate":
        return check_left_series_majorant_candidate(claim, d0, gamma)
    if kind == "left_u_contraction_bound":
        return check_left_u_contraction_bound(claim, d0)
    if kind == "left_u_residual_bound":
        return check_left_u_residual_bound(claim, d0, gamma)
    if kind == "left_j_derivative_tail_majorant":
        return check_left_j_derivative_tail_majorant(claim, gamma, d0)
    if kind == "left_compact_series_proof":
        return check_left_compact_series_proof(claim, d0, gamma)
    raise ValueError(f"unknown claim kind: {kind}")


def _claim_range(claim: dict, cutoffs: dict, base_dir: Path) -> tuple[Decimal, Decimal | None] | None:
    kind = claim.get("kind")
    if kind == "small_endpoint_log_bound":
        return Decimal(0), dec(claim["S"])
    if kind == "left_compact_series_proof":
        return dec(cutoffs["small_endpoint"]), dec(claim["B"])
    if kind == "critical_window_concavity":
        return dec(claim["s"][0]), dec(claim["s"][1])
    if kind in {"curvature_decreasing_file", "derivative_negative_file"}:
        path = Path(claim["rows_file"])
        if not path.is_absolute():
            path = base_dir / path
        data = json.loads(path.read_text(encoding="utf-8"))
        row_range = data["range"]
        return dec(row_range[0]), dec(row_range[1])
    if kind == "right_value_cells":
        return dec(claim["left"]), dec(claim["right"])
    if kind == "large_tail_left_rectangles":
        return dec(claim["S"]), None
    return None


def _endpoint_text(value: Decimal | None) -> str:
    return "infinity" if value is None else str(value)


def check_certificate_cover(data: dict, base_dir: Path) -> CheckResult:
    cutoffs = data.get("cutoffs", {})
    required_keys = [
        "small_endpoint",
        "critical_left",
        "critical_right",
        "right_mid",
        "right_tail",
        "large_endpoint",
    ]
    missing = [key for key in required_keys if key not in cutoffs]
    if missing:
        return CheckResult("certificate-cover", False, f"missing cutoffs: {missing}")

    expected = [
        ("small_endpoint_log_bound", Decimal(0), dec(cutoffs["small_endpoint"])),
        ("left_compact_series_proof", dec(cutoffs["small_endpoint"]), dec(cutoffs["critical_left"])),
        ("critical_window_concavity", dec(cutoffs["critical_left"]), dec(cutoffs["critical_right"])),
        ("curvature_decreasing_file", dec(cutoffs["critical_right"]), dec(cutoffs["right_mid"])),
        ("derivative_negative_file", dec(cutoffs["right_mid"]), dec(cutoffs["right_tail"])),
        ("right_value_cells", dec(cutoffs["right_tail"]), dec(cutoffs["large_endpoint"])),
        ("large_tail_left_rectangles", dec(cutoffs["large_endpoint"]), None),
    ]

    claims_by_kind: dict[str, list[dict]] = {}
    for claim in data.get("claims", []):
        claims_by_kind.setdefault(claim.get("kind"), []).append(claim)

    details = []
    for kind, lo, hi in expected:
        claims = claims_by_kind.get(kind, [])
        if len(claims) != 1:
            return CheckResult("certificate-cover", False, f"expected exactly one {kind}, got {len(claims)}")
        actual = _claim_range(claims[0], cutoffs, base_dir)
        if actual is None:
            return CheckResult("certificate-cover", False, f"{kind} has no checkable range")
        actual_lo, actual_hi = actual
        if actual_lo != lo or actual_hi != hi:
            return CheckResult(
                "certificate-cover",
                False,
                f"{kind} covers [{_endpoint_text(actual_lo)},{_endpoint_text(actual_hi)}], "
                f"expected [{_endpoint_text(lo)},{_endpoint_text(hi)}]",
            )
        details.append(f"{kind}=[{_endpoint_text(lo)},{_endpoint_text(hi)}]")

    return CheckResult("certificate-cover", True, "; ".join(details))
