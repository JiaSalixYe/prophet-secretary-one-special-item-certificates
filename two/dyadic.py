"""Outward dyadic intervals, using only integer/rational arithmetic."""
from fractions import Fraction
from math import factorial
if not __debug__:
    raise RuntimeError('Run without -O: certificate assertions must remain enabled')

BITS = 120
SCALE = 1 << BITS

def ceildiv(a,b):
    return -((-a)//b)

class I:
    __slots__=('lo','hi')
    def __init__(self, x=0, hi=None):
        if hi is not None:
            self.lo,self.hi=int(x),int(hi)
        elif isinstance(x,I):
            self.lo,self.hi=x.lo,x.hi
        else:
            v=Fraction(x)
            self.lo=(v.numerator*SCALE)//v.denominator
            self.hi=ceildiv(v.numerator*SCALE,v.denominator)
        assert self.lo<=self.hi
    def __add__(self,x):
        x=I(x);return I(self.lo+x.lo,self.hi+x.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,x):return self+-I(x)
    def __rsub__(self,x):return I(x)+-self
    def __mul__(self,x):
        x=I(x);v=[self.lo*x.lo,self.lo*x.hi,self.hi*x.lo,self.hi*x.hi]
        return I(min(v)//SCALE,ceildiv(max(v),SCALE))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=I(x)
        assert x.lo>0 or x.hi<0, 'interval division through zero'
        if x.hi<0:return (-self)/(-x)
        a=[Fraction(v*SCALE,w) for v in (self.lo,self.hi) for w in (x.lo,x.hi)]
        return I(min(a).numerator//min(a).denominator,ceildiv(max(a).numerator,max(a).denominator))
    def __rtruediv__(self,x):return I(x)/self
    def lower(self):return Fraction(self.lo,SCALE)
    def upper(self):return Fraction(self.hi,SCALE)
    def positive(self):return I(max(0,self.lo),max(0,self.hi))
    def enclosing(self):return {'lower':str(self.lower()),'upper':str(self.upper())}

def imax(*xs):
    a=[I(x) for x in xs];return I(max(x.lo for x in a),max(x.hi for x in a))
def imin(*xs):
    a=[I(x) for x in xs];return I(min(x.lo for x in a),min(x.hi for x in a))

# Terms k=0,...,32. For 0<=x,y<=1, each omitted absolute tail
# (exp, Phi/h, or Psi/h^2) is bounded by 2/33!.
TAIL=I(Fraction(2,factorial(33)))

def padded(value):return I(value.lo-TAIL.hi,value.hi+TAIL.hi)

def expneg(x):
    x=I(x);assert 0<=x.lo<=x.hi<=SCALE
    term=I(1);total=term
    for k in range(1,33):
        term=term*(-x)/k;total+=term
    return padded(total)

def phi(rate,h):
    h=I(h);x=I(rate)*h;assert 0<=x.lo<=x.hi<=SCALE
    term=I(1);total=term
    for k in range(1,33):
        term=term*(-x)/(k+1);total+=term
    return h*padded(total)

def psi(rate0,rate1,h):
    h=I(h);x=I(rate0)*h;y=I(rate1)*h
    assert 0<=x.lo<=x.hi<=SCALE and 0<=y.lo<=y.hi<=SCALE
    hom=I(1);power=I(1);total=I(Fraction(1,2))
    for k in range(1,33):
        power*=y;hom=x*hom+power
        total+=hom*Fraction((-1)**k,factorial(k+2))
    return h*h*padded(total)

def decimal_bound(x, upper, digits=15):
    value=x.upper() if upper else x.lower();scale=10**digits
    v=ceildiv(value.numerator*scale,value.denominator) if upper else value.numerator*scale//value.denominator
    sign='-' if v<0 else ''; magnitude=abs(v)
    return f'{sign}{magnitude//scale}.{magnitude%scale:0{digits}d}'
