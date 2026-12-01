"""Lower bound for b''/F on the central window using outward dyadic arithmetic."""
from fractions import Fraction as Q
from dyadic import I, expneg

g,h,k,end = map(Q,('0.722635375','5/16','3/7','723/1280'))
def box(a,b):
    return I(I(a).lo,I(b).hi)

# t=T1, A=H1(t), M=integral T1. CENTRAL.md gives 0<=t'<2g and t<1/2.
def verify():
    t=A=M=I(0)
    x=Q(0)
    cells=128
    zs=[box(Q(i,cells),Q(i+1,cells)) for i in range(cells)]
    worst=1
    while x<end:
        d=min(Q(1,1024),end-x)
        L=box(x,x+d)
        T=box(t,t+2*g*d)
        hazard=box(A,A+2*g*(x+d)*d)
        moment=box(M,M+d*T)
        s=k*(L-h).positive()
        correction=I(0)
        if x>=h:
            correction=k*box(s*expneg((end+h+s/k)*s),s)
        speed=(g*expneg(L)-correction)/(expneg(hazard)*(1-T))
        if x>=h:
            B=1/(g*expneg(moment))
            first=second=length=I(0)
            for z in zs:
                f=1/(B+L*z)
                v=B*T+z
                length+=f
                first+=f*f*v
                second+=2*f*f*f*v*v-f*f*B*(T*T+speed)
            u=1-length/cells
            assert (u-T).lo > 0, f'Special opening not certified later on [{x}, {x+d}]'
            # integral of w^2 plus the two moving-opening contributions
            a=1-s
            b=1-T
            cost=s*(a*a+k)+(T-s)*(a*a+a*b+b*b)/3+(u-T)*(b*b+speed)
            bound=(second+2*b*first)/cells-cost
            worst=min(worst,bound.lower())
        M=M+d*T
        A=A+d*L*speed
        t=t+d*speed
        x+=d
    assert worst>Q(9,1000)
    return str(Q(int(worst*10**6),10**6))
