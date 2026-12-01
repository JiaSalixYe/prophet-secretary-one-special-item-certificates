"""Certify a whole parameter interval for one explicit family of policies."""
from fractions import Fraction as Q
from functools import lru_cache
from dyadic import I, expneg, imin
from math import factorial

g = Q('0.722635375')


def exp_negative(x):
    pieces=max(1,-(-x.numerator//x.denominator))
    factor=expneg(x/pieces)
    out=I(1)
    for _ in range(pieces):
        out*=factor
    return out

@lru_cache(None)
def integrand(x):
    return 1/(1+I(x)+(1-g)/g/exp_negative(x))


def integral(a,b):
    # Convex integrand on [0,3]: midpoint below, trapezoid above.
    lower = (b-a)*integrand((a+b)/2)
    upper = (b-a)*(integrand(a)+integrand(b))/2
    return I(lower.lo,upper.hi)


mesh = 128
prefix = [I(0)]
for i in range(3*mesh):
    prefix.append(prefix[-1]+integral(Q(i,mesh),Q(i+1,mesh)))


@lru_cache(None)
def opening(x):
    i = int(x*mesh)
    return prefix[i]+integral(Q(i,mesh),x)


def covers_interval(a,b):
    # p decreases. Use the earliest safe special opening and bound the
    # ordinary integral in elapsed time s after the last ordinary class opens.
    T = opening(b).upper()
    pa = 1-g+g*(1+a)*exp_negative(a)
    pb = 1-g+g*(1+b)*exp_negative(b)
    if T >= 1:
        return False
    f_upper = pa*exp_negative(a*(1-T))
    u = imin(1,(1-g)/f_upper).lower()
    if u < T:
        return False
    f = pb*exp_negative(b*(1-T))
    d = b*(1-u)
    r = (pb-f)/b-f*(1/exp_negative(d)-1-d)/(b*b)
    return (r-g*exp_negative(a)).lo >= 0


def cover(a,b,depth=0):
    if covers_interval(a,b):
        return 1
    assert depth < 22, (a,b)
    m = (a+b)/2
    return cover(a,m,depth+1)+cover(m,b,depth+1)


def p8(x):
    return sum(x**k / factorial(k) for k in range(9))


def verify():
    # For lambda <= 1/10 the paper gives these elementary analytic bounds.
    assert min(Q(1457,2000), Q(43427,60000)) > g
    left = cover(Q(1,10),Q(5,16))
    right = cover(Q(723,1280),Q(3))
    gain = Q(29,40)
    step = Q(3,16)
    ordinates = [1/(1+x+(1-gain)*p8(x)/gain) for x in (i*step for i in range(17))]
    T_upper = step*(sum(ordinates)-(ordinates[0]+ordinates[-1])/2)
    assert T_upper < Q(1717,2000)
    ratio_upper = 1+4*gain/((1-gain)*p8(Q(3)))
    assert ratio_upper < Q(1528,1000)
    assert p8(3*(1-Q(1717,2000))) > Q(1528,1000)
    return [left,right]
