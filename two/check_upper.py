"""Strict global upper certificate from one frozen input and one policy.

Only the forward controlled solution and its Bellman decision losses are
needed. No compact worst-input domain, optimizer, adjoint, or lower certificate.
The present exponential primitive supports 0 < L <= 1; this limits the inputs
accepted by this checker, not the theorem or the adversarial model.
"""
import time
from fractions import Fraction as Q

from dyadic import I, imax, phi, psi, expneg, decimal_bound

def certify(data):
    started = time.monotonic()
    L = Q(data["L"])
    widths = list(map(Q, data["widths"]))
    f = list(map(Q, data["f"]))
    t0, t1 = (list(map(Q, data[k])) for k in ("t0", "t1"))
    star = Q(data["special_crossing"])
    J = len(f)
    assert 0 < L <= 1 and J > 0
    assert len(widths) == J and all(w > 0 for w in widths) and sum(widths) == 1
    assert len(t0) == len(t1) == J
    assert all(x >= 1 for x in f)
    assert all(a >= b for values in (f, t0, t1) for a, b in zip(values, values[1:]))
    assert all(0 <= a <= b <= 1 for a, b in zip(t1, t0))
    assert 0 < star <= 1
    rates = [L * width for width in widths]
    knots = sorted(set([Q(0), Q(1), star] + t0 + t1))
    v = w = I(0)
    q = I(1)
    defect = I(0)
    for a, b in zip(knots, knots[1:]):
        h, mid = b - a, (a + b) / 2
        active0 = [x > mid for x in t0]
        active1 = [x > mid for x in t1]
        l0 = sum(rate for rate, active in zip(rates, active0) if active)
        l1 = sum(rate for rate, active in zip(rates, active1) if active)
        beta = int(mid > star)
        A0 = sum(rate * x for rate, x, z in zip(rates, f, active0) if z)
        A1 = sum(rate * x for rate, x, z in zip(rates, f, active1) if z)
        assert 0 <= l1 <= l0 <= 1
        d, c = I(A0) - l0 * v, 1 - beta + beta * v
        vend = v + d * phi(l0, h)
        wend = (
            expneg(I(l1) * h) * w
            + (c + A1 * a) * phi(l1, h)
            + A1 * psi(0, l1, h)
            + beta * d * psi(l0, l1, h)
        )
        qend = wend / b
        assert d.lo >= 0, "v is not certified monotone"
        U = imax(q, imax(1, vend) + b * A1)
        assert (I(A1) - l1 * U).lo >= 0, "q forcing not certified positive"
        qder = (c + a * A1 - (1 + a * l1) * q) / a if a else I((A1 - l1) / 2)
        assert qder.lo >= 0, "q is not certified monotone"
        e0 = sum(rate * ((vend - x) if z else (x - v)).positive()
                 for rate, x, z in zip(rates, f, active0))
        e1 = sum(rate * ((qend - x) if z else (x - q)).positive()
                 for rate, x, z in zip(rates, f, active1))
        special_loss = ((1 - v) if beta else (vend - 1)).positive()
        defect += h * ((1 - a) * e0 + special_loss + b * e1)
        v, w, q = vend, wend, qend
    boundaries = [Q(0)]
    for width in widths:
        boundaries.append(boundaries[-1] + width)
    exps = [expneg(I(L) * rank) for rank in boundaries]
    prophet = exps[-1] + sum(x * (exps[j] - exps[j + 1]) for j, x in enumerate(f))
    assert prophet.lo > 0
    ratio = (w + defect) / prophet
    return {
        "scope": "global Gamma upper bound, from OPT on one bounded step input",
        "L": str(L), "bounded_input": True, "blocks": J, "time_slabs": len(knots) - 1,
        "upper": decimal_bound(ratio, True),
        "upper_interval": ratio.enclosing(),
        "controlled_reward_interval": w.enclosing(),
        "prophet_interval": prophet.enclosing(),
        "policy_optimality_defect_upper": decimal_bound(defect, True, 25),
        "all_monotonicity_checks_passed": True,
        "rigorous_arithmetic": True, "arithmetic_bits": 120, "taylor_degree": 32,
        "seconds": time.monotonic() - started,
    }
