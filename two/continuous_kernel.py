"""Validated ODE and exponential helpers copied unchanged from the research kernel.

The legacy pointwise checker and its CLI are deliberately omitted.
"""
from fractions import Fraction as Q
from math import factorial
from bisect import bisect_right
from dyadic import I, expneg, decimal_bound

def pad(x,err):
    e=I(err).hi
    return I(x.lo-e,x.hi+e)

def physical(x,lo,hi):
    a,b=I(lo),I(hi)
    return I(max(x.lo,a.lo),min(x.hi,b.hi))

def picard_reference(state,h,b,la,lb,beta,order=12):
    """Backward normalized-time polynomial and rigorous uniform remainder."""
    p0,p1,c0,c1=state
    m=h*(1+max(la+lb))
    assert 0<=m<=Q(1,2)
    assert max(p0.upper(),p1.upper())<=1
    a0,a1=I(-h*lb[0]),I(-h*lb[1])
    d0,d1=I(-h*(la[0]-lb[0])),I(-h*(la[1]-lb[1]))
    e=I(h*beta)
    poly0,poly1=[p0],[p1]
    for _ in range(order):
        new0=[I(0) for _ in range(len(poly0)+2)]
        new1=[I(0) for _ in range(len(poly1)+2)]
        new0[0],new1[0]=p0,p1
        for j,(v0,v1) in enumerate(zip(poly0,poly1)):
            new0[j+1]+=(a0*v0+e*v1)/(j+1)
            new0[j+2]+=d0*v0/(j+2)
            new1[j+1]+=a1*v1/(j+1)
            new1[j+2]+=d1*v1/(j+2)
        poly0,poly1=new0,new1
    err=2*m**(order+1)/factorial(order+1)
    out0=physical(pad(sum(poly0,I(0)),err),0,1-(b-h))
    out1=physical(pad(sum(poly1,I(0)),err),0,1)
    inc0=sum((v*Q(1,j+1) for j,v in enumerate(poly0)),I(0))*h
    inc1=sum((v*(b*Q(1,j+1)-h*Q(1,j+2)) for j,v in enumerate(poly1)),I(0))*h
    return (out0,out1,c0+pad(inc0,h*err),c1+pad(inc1,h*err))

def validated_step(state,h,b,la,lb,beta,order=12):
    """Taylor recurrence, with an independently proved Picard-majorant tail.

    Degree >2K only receives terms of Picard order >K. Coefficientwise
    absolute values are dominated by |A|+u|B|; its jth positive Picard
    term at u=1 is bounded componentwise by m**j/j!. The same tail as
    the slower Picard reference therefore bounds the omitted powers.
    """
    assert all(x>=y>=0 for x,y in zip(la,lb))
    p0,p1,c0,c1=state
    m=h*(1+max(la))
    assert 0<=m<=Q(1,2) and max(p0.upper(),p1.upper())<=1
    a0,a1=I(-h*lb[0]),I(-h*lb[1])
    d0,d1=I(-h*(la[0]-lb[0])),I(-h*(la[1]-lb[1]))
    e=I(h*beta);poly0,poly1=[p0],[p1]
    for j in range(2*order):
        u0=a0*poly0[j]+e*poly1[j]
        u1=a1*poly1[j]
        if j:u0+=d0*poly0[j-1];u1+=d1*poly1[j-1]
        poly0.append(u0/(j+1));poly1.append(u1/(j+1))
    err=2*m**(order+1)/factorial(order+1)
    out0=physical(pad(sum(poly0,I(0)),err),0,1-(b-h))
    out1=physical(pad(sum(poly1,I(0)),err),0,1)
    inc0=sum((v*Q(1,j+1) for j,v in enumerate(poly0)),I(0))*h
    inc1=sum((v*(b*Q(1,j+1)-h*Q(1,j+2)) for j,v in enumerate(poly1)),I(0))*h
    return (out0,out1,c0+pad(inc0,h*err),c1+pad(inc1,h*err))

def exp_negative(x):
    """exp(-x) at any nonnegative rational x, from the [0,1] primitive."""
    x=Q(x);assert x>=0
    pieces=max(1,-(-x.numerator//x.denominator))
    factor=expneg(x/pieces);out=I(1)
    for _ in range(pieces):out*=factor
    return out

def curve_data(data):
    if 'rank_knots' in data:
        s=list(map(Q,data['rank_knots']))
        curves=[list(map(Q,data[key])) for key in ('t0_curve','t1_curve')]
        assert len(s)>=2 and all(len(t)==len(s) for t in curves)
        assert s[0]==0 and s[-1]==1 and all(a<b for a,b in zip(s,s[1:]))
        assert all(t[0]==1 for t in curves)
        for t in curves:
            assert all(0<=x<=1 for x in t)
            assert all(a>=b for a,b in zip(t,t[1:]))
        assert all(a>=b for a,b in zip(*curves))
        return s,curves
    j=len(data['t0'])
    assert j>=2 and len(data['t1'])==j
    s=[Q(0)]+[Q(2*k+1,2*j) for k in range(j)]+[Q(1)]
    curves=[]
    for key in ('t0','t1'):
        old=list(map(Q,data[key]))
        bottom=max(Q(0),min(Q(1),old[-1]+(old[-1]-old[-2])/2))
        curves.append([Q(1)]+old+[bottom])
    for t in curves:
        assert all(0<=x<=1 for x in t)
        assert all(a>=b for a,b in zip(t,t[1:]))
    assert all(a>=b for a,b in zip(*curves))
    return s,curves

def hazard_affine(s,t,a,b):
    """Exact one-sided limits on a time slab containing no curve-node time."""
    mid=(a+b)/2
    if mid<t[-1]:return Q(1),Q(1)
    if mid>t[0]:return Q(0),Q(0)
    k=len(t)-2-bisect_right(t[::-1],mid)
    # bisect locates the interval in increasing reversed heights.
    k+=1
    assert 0<=k<len(t)-1 and t[k]>mid>t[k+1]
    scale=(s[k+1]-s[k])/(t[k]-t[k+1])
    ans=(s[k]+(t[k]-a)*scale,s[k]+(t[k]-b)*scale)
    assert all(0<=x<=1 for x in ans)
    return ans
