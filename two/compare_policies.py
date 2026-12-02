"""Evaluate three published rules on the same Appendix A upper-certificate input.

Run: python3 compare_policies.py  (NumPy and SciPy). Deterministic quadrature,
not interval certification. Clocks and record tie-breakers are independent U[0,1].
"""
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.optimize import brentq

INPUT = Path(__file__).with_name("upper_input.json")
# Feng et al., arXiv:2610.24711v1, Figure 1, prophet secretary panel.
FENG = [.71987853048, .697157345745, .67443616101, .651714976275, .62899379154,
        .606272606805, .58355142207, .5605213421, .535934859795, .50937548407,
        .48123512577, .451412318035, .420814514945, .388682900985, .35518907771,
        .319841642715, .276142125695, .227177521185, .168117391995, .102213400975, 0]
# Li, arXiv:2611.40741v1, Table 1 and Algorithm 2.1.
LI_TIME = [0, .2, .4, .6, .84, .92, 1]
LI = [.740, .595, .460, .345, .320, .145, 0]
SWITCH = .84


def chen(prophet, x):
    """Chen et al., arXiv:2411.01191v1, Appendix C, (11)-(12), and Appendix D.

    The special item wins with probability x. At s=2 the formula for h_2(x)
    gives h_ot=1-x on this input. Consequently every ordinary rate z equals
    its prophet winning probability rho and the sum of the ordinary rates
    is k at all times. The only free choice affecting actual reward is the
    special activation schedule. Equalize the four published guarantee terms
    for a representative schedule, then optimize over arbitrary special gates.
    """
    h, k = 2*x - 1, 1-x
    assert x > .6 and 1 + 2*x - 2*np.sqrt(x) - h >= k
    def survival(t):
        return np.exp(-k*t)

    def tail(t):
        return survival(t) * -np.expm1(-k*(1-t)) / k

    def last_gate(a):
        return -np.log((survival(a) + survival(1))/2)/k

    def ordinary(a, c, start=0):
        def integrand(t):
            special_mass = h*max(0, t-a) + (1-h)*max(0, t-c)
            return survival(t)*(1-special_mass)
        return quad(integrand, start, 1, points=[v for v in (a,c) if start<v<1])[0]

    a = brentq(lambda t: ordinary(t, last_gate(t))-tail(t), 0, 1)
    c = last_gate(a)
    b = brentq(lambda t: 2*ordinary(a,c,t)-ordinary(a,c), 0, 1)
    assert 0 <= a <= b <= c <= 1
    assert min(tail(a), 2*tail(c), ordinary(a,c), 2*ordinary(a,c,b)) > .688
    reward = h*tail(a) + (1-h)*tail(c) + (prophet-x)*ordinary(a,c)
    # Given survival, accepting the special at t displaces ordinary expected
    # reward (prophet-x)*(1-exp(-k*(1-t)))/k. The best gate opens at equality.
    best = brentq(lambda t: (prophet-x)*tail(t)/survival(t)-1, 0, 1)
    ceiling = tail(best) + (prophet-x)*quad(
        lambda t: survival(t)*(1-max(0,t-best)), 0, 1, points=[best])[0]
    return reward/prophet, ceiling/prophet, (a,b,float(c))


def load_profile():
    data = json.loads(INPUT.read_text())
    intensity = float(Fraction(data["L"]))
    rates = intensity*np.array([float(Fraction(v)) for v in data["widths"]])
    values = np.array([float(Fraction(v)) for v in data["f"]])
    assert len(values) == 513 and np.all(np.diff(values)<0) and values[-1]>1
    return rates, values


def evaluate(n, order):
    rates, values = load_profile()
    left = np.r_[0., np.cumsum(rates)[:-1]]
    x = np.exp(-rates.sum())
    # Highest occupied class law is identical for all n. expm1 retains the
    # extraordinarily rare first class and its order-one reward contribution.
    prophet = x + np.dot(values, np.exp(-left)*(-np.expm1(-rates)))
    if np.isfinite(n):
        # Each IID item has these class probabilities divided by n, else zero.
        # The probability all n ranks miss [0,z] is exactly exp(-z).
        rates = np.exp(-left/n)*(-n*np.expm1(-rates/n))
    total = rates.sum()
    gross = rates*values
    nodes, weights = leggauss(order)
    nodes, weights = (nodes+1)/2, weights/2
    # Within a value class, smaller marked rank means the higher tie-breaker.
    rank = np.r_[0., np.cumsum(rates)[:-1]][:,None] + rates[:,None]*nodes
    def void(u, others):
        # A set of marked arrivals of mass u is missed by n-others IID items.
        if np.isinf(n):
            return np.exp(-u)
        return np.exp((n-others)*np.log1p(-u/n))
    def density(u, others):
        if np.isinf(n):
            return np.exp(-u)
        return ((n-others)/n)*void(u, others+1)

    def integrate(record):
        times, heights = (LI_TIME, LI) if record else (np.linspace(0,1,len(FENG)), FENG)
        openings = np.interp(np.r_[values,1.]/prophet, heights[::-1], times[::-1])
        gates, special = openings[:-1], openings[-1]
        if record:
            assert openings.max() < SWITCH
        cuts = np.unique(np.r_[0., openings, SWITCH, 1.])
        result = 0.
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            for t, w in zip(lo+(hi-lo)*nodes, (hi-lo)*weights):
                active = t > gates
                special_free = 1-max(0,t-special)
                if not record:
                    blocked = rates @ np.maximum(0.,t-gates)
                    ordinary = (gross @ active)*void(blocked,1)*special_free
                    fixed = (t>special)*void(blocked,0)
                elif t < SWITCH:
                    # If a prior positive ordinary item exists, its largest
                    # marked value must have arrived before its own opening.
                    # Smaller past marks may be in this candidate's own class.
                    d = density(t*rank,1)
                    early = rates*np.minimum(t,gates)
                    class_mass = early*(d @ weights)
                    worse = np.r_[np.cumsum(class_mass[:0:-1])[::-1],0.]
                    same = early*(d @ (weights*nodes))
                    ordinary = (gross*active) @ (void(t*total,1)*special_free+worse+same)
                    fixed = (t>special)*void(t*total,0)
                else:
                    # No ordinary arrival between SWITCH and t; an earlier
                    # maximum, if present, had to arrive before its opening.
                    u = (t-SWITCH)*total + SWITCH*rank
                    early = rates*np.minimum(SWITCH,gates)
                    past = early @ (density(u,1) @ weights)
                    ordinary = gross.sum()*(special_free*void(t*total,1)+(1-t+SWITCH)*past)
                    fixed = void(t*total,0) + early @ (density(u,0) @ weights)
                result += w*(ordinary+fixed)
        return result/prophet
    return prophet, *chen(prophet,x)[:2], integrate(False), integrate(True)


if __name__ == "__main__":
    print("n       prophet          Chen             Chen ceiling     Feng             Li")
    for n in (100, 10000, 1000000, np.inf):
        coarse, fine = evaluate(n,4), evaluate(n,8)
        assert np.allclose(coarse, fine, rtol=0, atol=2e-12)
        print(f"{n:7} " + " ".join(f"{v:.12f}" for v in fine))
    rates, _ = load_profile()
    print("Chen beta:", chen(fine[0], np.exp(-rates.sum()))[2])
