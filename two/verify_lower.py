"""Recompute every curve, then cover every parameter interval. No cache or solver."""
from bisect import bisect_right
from fractions import Fraction as Q
from pathlib import Path
import json

from checker_prefix import check
from continuous_kernel import curve_data

TARGET = Q('0.722635375')
ROOT = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def exact(value):
    require(isinstance(value, (str, int)) and not isinstance(value, bool),
            'Use rational strings or integers, not floating-point numbers')
    return Q(value)


def load(path):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            require(key not in result, 'Duplicate JSON key: '+key)
            result[key] = value
        return result
    return json.loads(path.read_text(), object_pairs_hook=unique)


def interpolate(ranks, times, x):
    if x == ranks[-1]:
        return times[-1]
    j = bisect_right(ranks, x)-1
    return times[j]+(times[j+1]-times[j])*(x-ranks[j])/(ranks[j+1]-ranks[j])


def distance(left, right):
    """Sum of two curve sup distances and the special-time distance."""
    s, t = curve_data(left)
    u, v = curve_data(right)
    knots = sorted(set(s+u))
    return abs(exact(left['special_crossing'])-exact(right['special_crossing'])) + sum(
        max(abs(interpolate(s, a, x)-interpolate(u, b, x)) for x in knots)
        for a, b in zip(t, v))


def cover_parameters(parameters):
    require(len(parameters) >= 2 and parameters[0] == Q(1, 10)
            and parameters[-1] == Q(7, 2), 'Wrong parameter endpoints')
    require(all(a < b for a, b in zip(parameters, parameters[1:])),
            'Parameters must be strictly increasing')
    # Every adjacent pair is checked below: no gaps or selected-edge list.


def iid_bound():
    # CFHOV Theorem 2: beta_* solves a decreasing integral equal to one.
    from interval_decimal import Interval as I
    one, h, d = I.point(1), I.point('0.01'), I.point(13)/I.point(37)
    total = I.point(0)
    for k in range(1200):
        s = h*I.point(k)
        total += h/(one+s+d*s.exp())
    total += I.point(-12).exp()/d
    require(total.hi < 1, 'Cannot establish IID constant 37/50')
    return str(total.hi)


def verify():
    if not __debug__:
        raise RuntimeError('Run without -O')
    cover = load(ROOT/'cover.json')
    parameters = [exact(row['lambda']) for row in cover]
    cover_parameters(parameters)
    require(TARGET <= min(Q(43427, 60000), Q(1184, 1637)), 'Outside bounds insufficient')
    iid_integral = iid_bound()
    previous = None
    minimum_margin = None
    for index, (lam, row) in enumerate(zip(parameters, cover), 1):
        filename = row['curve']
        require(isinstance(filename, str) and Path(filename).name == filename,
                'Curve must be a local filename')
        data = load(ROOT/'curves'/filename)
        require(exact(data['L']) == lam, 'Curve parameter mismatch')
        for key in ('rank_knots', 't0_curve', 't1_curve'):
            for value in data[key]:
                exact(value)
        exact(data['special_crossing'])
        result = check(data, target=TARGET, subdiv=2, order=12)
        slack = exact(result['target_coefficient_slack'])
        require(slack >= 0, 'Curve failed: '+str(lam))
        if previous is not None:
            old_lam, old_data, old_slack = previous
            h = lam-old_lam
            margin = min(slack, old_slack)-h*h/8-distance(old_data, data)*h/2
            require(margin >= 0, 'Parameter interval failed: '+str((old_lam, lam)))
            minimum_margin = margin if minimum_margin is None else min(minimum_margin, margin)
        previous = lam, data, slack
        print(f'Checked curve {index}/{len(cover)} at lambda={lam}', flush=True)
    return dict(verified=True, lower=str(TARGET), nodes=len(cover), intervals=len(cover)-1,
                minimum_margin=str(minimum_margin), iid_integral_upper=iid_integral,
                theoretical_dependency='CFHOV2021 Theorem 2 and docs/proof.md')
