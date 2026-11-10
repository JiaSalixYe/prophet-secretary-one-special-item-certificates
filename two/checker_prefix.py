"""Target-specific rigorous prefix checker, with no polynomial subdivision.

All time integration and exponential arithmetic are reused unchanged from
continuous_kernel.py. Only the rank-cell certificate is different.
"""
from __future__ import annotations
from fractions import Fraction as Q
import time

import continuous_kernel as kernel
I, decimal_bound = kernel.I, kernel.decimal_bound
exp_negative = kernel.exp_negative
validated_step, picard_reference = kernel.validated_step, kernel.picard_reference


def check(data, subdiv=2, order=12, *, target, reference=False):
    if not __debug__:
        raise ValueError("Do not run with -O: proof checks must remain enabled.")
    target = Q(target)
    assert 0 <= target <= 1
    start=time.monotonic()
    assert isinstance(subdiv,int) and subdiv>=1
    assert isinstance(order,int) and order>=0
    L=Q(data['L']);special=Q(data['special_crossing'])
    assert 0<L and 0<=special<=1
    s,curves=kernel.curve_data(data)
    rank=[];times=[[],[]];slopes=[]
    for j,(a,b) in enumerate(zip(s,s[1:])):
        d=[(t[j+1]-t[j])/(b-a) for t in curves]
        for k in range(subdiv):
            x=a+(b-a)*k/subdiv
            rank.append(x);slopes.append(d)
            for i,t in enumerate(curves):times[i].append(t[j]+d[i]*(x-a))
    rank.append(Q(1))
    for i,t in enumerate(curves):times[i].append(t[-1])
    knots=sorted(set([Q(0),Q(1),special]+times[0]+times[1]))
    dense=[knots[0]]
    for a,b in zip(knots,knots[1:]):
        # Keep h(L+1)<=1/8, making the elementary Picard remainder tiny.
        v=(b-a)*(L+1)*8
        pieces=max(1,-(-v.numerator//v.denominator))
        dense.extend(a+(b-a)*k/pieces for k in range(1,pieces+1))
    state=(I(0),I(1),I(0),I(0));saved={Q(1):state}
    max_width=Q(0)
    for a,b in reversed(list(zip(dense,dense[1:]))):
        hazards=[kernel.hazard_affine(s,t,a,b) for t in curves]
        la=[L*x[0] for x in hazards];lb=[L*x[1] for x in hazards]
        beta=int((a+b)/2>special)
        step=kernel.picard_reference if reference else kernel.validated_step
        state=step(state,b-a,b,la,lb,beta,order)
        saved[a]=state
        max_width=max(max_width,*(x.upper()-x.lower() for x in state))
    baseline=I(1)-state[0];E=state[2]+state[3]
    rs=[E-saved[t0][2]-saved[t1][3] for t0,t1 in zip(*times)]
    qs=[kernel.exp_negative(L*x) for x in rank]
    residuals = [r.lower()-target*q.upper() for r,q in zip(rs,qs)]
    prefix = Q(0)
    eta = None
    worst = None
    negative_curvature_cells = 0
    for k,(a,b) in enumerate(zip(rank,rank[1:])):
        h = b-a
        d0,d1 = slopes[k]
        # On a strictly decreasing affine branch lambda_i(t_i(s))=L*s;
        # on a flat branch d_i=0. This bounds phi'' for phi=r-target*q.
        M = (L*b*(1-times[0][k+1])*d0*d0
             +(1+L*b*times[1][k])*d1*d1
             -target*L*L*qs[k+1].lower())
        negative_curvature_cells += int(M < 0)
        A,B = residuals[k:k+2]
        end = prefix+h*(A+B)/2-M*h**3/12
        coefficients = (prefix, prefix+h*A/3, end-h*B/3, end)
        for j,value in enumerate(coefficients):
            z = a+h*j/3
            if z == 0:
                assert k == 0 and j == 0 and value == 0
                continue
            ratio = value/z
            if eta is None or ratio < eta:
                eta = ratio
                worst = dict(cell=k, coefficient=j, rank=str(z))
        prefix = end
    assert eta is not None
    baseline_slack = baseline.lower()-target
    slack = min(baseline_slack, eta)
    result = dict(
        method="rational affine curves; validated Taylor ODE; signed rank-aware prefix cubic",
        proof_version="prefix_sup_distance_v1", L=str(L), target=str(target),
        subdivisions=subdiv, picard_order=order, rank_nodes=len(rank),
        time_slabs=len(dense)-1, target_coefficient_slack=str(slack),
        target_slack_decimal=decimal_bound(I(slack),False,22), passed=slack>=0,
        prefix_normalized_margin_exact=str(eta), baseline_margin_exact=str(baseline_slack),
        baseline_lower_exact=str(baseline.lower()), tail_lower_exact=str(E.lower()),
        terminal_prefix_lower_exact=str(prefix), negative_curvature_cells=negative_curvature_cells,
        maximum_state_interval_width=str(max_width), worst=worst,
        reference_picard=reference, rigorous_arithmetic=True, arithmetic_bits=120,
        scope="all integrable monotone input profiles at this exact L; no global claim",
        seconds=time.monotonic()-start)
    if slack >= 0:
        # q<=1 implies integral_0^z q<=z. Never use this gain if slack<0.
        result.update(lower_exact=str(target+slack), lower=decimal_bound(I(target+slack),False,18))
    return result
