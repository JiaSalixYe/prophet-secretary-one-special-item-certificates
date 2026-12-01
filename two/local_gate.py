"""Validated Taylor integration at one rational intensity for the ideal clock."""
from fractions import Fraction as Q
from dyadic import I, expneg

g,h,k,L=map(Q,('0.722635375','5/16','3/7','0.40714'))
s0=k*(L-h)
D=4

# Normalized Taylor coefficients. The order zero case is interval evaluation.
class Jet:
    def __init__(self,c): self.c=c
    def lift(self,x): return x if isinstance(x,Jet) else Jet([I(x)]+[I(0)]*(len(self.c)-1))
    def __add__(self,x): return Jet([a+b for a,b in zip(self.c,self.lift(x).c)])
    __radd__=__add__
    def __neg__(self): return Jet([-a for a in self.c])
    def __sub__(self,x): return self+-self.lift(x)
    def __rsub__(self,x): return -self+x
    def __mul__(self,x):
        b=self.lift(x).c
        return Jet([sum((self.c[j]*b[i-j] for j in range(i+1)),I(0)) for i in range(len(b))])
    __rmul__=__mul__
    def __truediv__(self,x):
        b=self.lift(x).c
        out=[]
        for i,a in enumerate(self.c):
            out.append((a-sum((b[j]*out[i-j] for j in range(1,i+1)),I(0)))/b[0])
        return Jet(out)

def hull(a,b): return I(min(a.lo,b.lo),max(a.hi,b.hi))
def series(fun,x,y,n):
    co=[[v] for v in y]
    for i in range(n):
        time=Jet(([x,I(1)]+[I(0)]*i)[:i+1])
        ds=fun(time,[Jet(t) for t in co])
        for a,d in zip(co,ds): a.append(d.c[i]/(i+1))
    return co

def step(fun,x,y,d):
    # Validate an invariant tube for this step via a first-exit bound.
    X=hull(I(x),I(x+d))
    pad=4*d
    while True:
        tube=[v+hull(I(-pad),I(pad)) for v in y]
        rates=series(fun,X,tube,1)
        if all(max(abs(a[1].upper()),abs(a[1].lower()))*d<pad for a in rates): break
        pad*=2
        assert pad<1
    co=series(fun,I(x),y,D-1)
    tail=series(fun,X,tube,D)
    out=[]
    for a,b in zip(co,tail):
        v=b[-1]
        for c in reversed(a): v=v*d+c
        out.append(v)
    return out,tube

def early(t,y):
    X,R,E,P,V,Z,K,K1=y
    speed=(1-t)*E*R/g
    return (speed,R*speed,-X*E,E-(h+t/k)*P,(L-X)*V,(t-s0)*Z/k,
            V*(Z-1),V*((1-s0)*Z-(1-t)))

def eval_clock(n):
    z=1/expneg(s0*s0/(2*k))
    early_y=list(map(I,[0,1,1,0,1,z,0,0]))
    early_steps=[]
    for i in range(n):
        a=s0*i/n
        nxt,tube=step(early,a,early_y,s0/n)
        early_steps.append((early_y,tube))
        early_y=nxt
    # t, exp(H), g exp(-x), exp(L t-H), integral V dt, integral (1-t)V dt
    y=list(map(I,[0,1,g,1,0,0]))
    for left,right,active in [(Q(0),h,False),(h,L,True)]:
        for i in range(n):
            x=left+(right-left)*i/n
            d=(right-left)/n
            if active:
                a=s0*i/n
                start,tube=early_steps[i]
                ext=hull(I(a),I(a+s0/n))
                # P(k(x-h)) derivatives in rank x for point and tube evaluations.
                pcoeff={}
                for point,xx,yy in [(True,I(a),start),(False,ext,tube)]:
                    pcoeff[point]=[v*k**j for j,v in enumerate(series(early,xx,yy,D-1)[3])]
            def rhs(rank,state):
                t,R,e,V,J,J1=state
                m=len(t.c)
                P=Jet(pcoeff[rank.c[0].lo==I(x).lo and rank.c[0].hi==I(x).hi][:m]) if active else 0
                speed=(e-k*P)*R/(1-t)
                return (speed,rank*R*speed,-e,(L-rank)*V*speed,V*speed,(1-t)*V*speed)
            y,_=step(rhs,x,y,d)
    t,R,e,V,J,J1=y
    # log(1+y) = 2 atanh(y/(2+y)), with a positive geometric remainder.
    z=g*L/(2*V+g*L)
    power=z
    total=I(0)
    for i in range(12):
        total+=power/(2*i+1)
        power=power*z*z
    log=2*(total+hull(I(0),power/(25*(1-z*z))))
    u=1-log/L
    du=((1-u)-g*(1-L*t)/(V+g*L))/L
    F=expneg(L)*V
    b=1-expneg(L)*(J+early_y[-2])-F*(u-t)
    db=expneg(L)*(J1+early_y[-1])+F*((u-t)*(1-t)-du)
    assert (b-g).lower() > Q('3.609e-9')
    grad=max(abs(db.lower()),abs(db.upper()))
    assert grad < Q('1.045e-7')
    assert (b-g).lower()-grad**2/(2*Q(9,2000)) > Q('3e-9')
