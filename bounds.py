"""Small outward-rounded integer interval library for replay. Standard library only."""
from functools import lru_cache
from fractions import Fraction
from math import isqrt
if not __debug__:
    raise RuntimeError('enable assertions')
UNIT=10**26
def rounded(n,d):
    return I(n//d,-((-n)//d))
class I:
    __slots__=('l','h')
    def __init__(s,n,h=None):
        assert type(n) is int
        if h is None:s.l=s.h=n*UNIT
        else:
            assert type(h) is int and n<=h
            s.l=n;s.h=h
    def __repr__(s):
        return f'[{s.l/UNIT:.15g},{s.h/UNIT:.15g}]'
    def __neg__(s):return I(-s.h,-s.l)
    def __add__(s,t):
        if type(t) is int:return I(s.l+t*UNIT,s.h+t*UNIT)
        return I(s.l+t.l,s.h+t.h)
    __radd__=__add__
    def __sub__(s,t):return s+(-t)
    def __rsub__(s,t):return t+-s
    def __mul__(s,t):
        if type(t) is int:
            return I(s.l*t,s.h*t) if t>=0 else I(s.h*t,s.l*t)
        q=(s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h)
        return I(min(q)//UNIT,-((-max(q))//UNIT))
    __rmul__=__mul__
    def __truediv__(s,t):
        if type(t) is int:
            assert t>0
            return I(s.l//t,-((-s.h)//t))
        return s*inv(t)
    def __rtruediv__(s,t):return t*inv(s)
    def sq(s):
        a=min(abs(s.l),abs(s.h)) if not s.l<=0<=s.h else 0
        b=max(abs(s.l),abs(s.h))
        return I(a*a//UNIT,-((-b*b)//UNIT))
    def lo(s):return I(s.l,s.l)
    def hi(s):return I(s.h,s.h)
def Q(n,d=1):
    assert type(n) is int and type(d) is int and d>0
    return rounded(UNIT*n,d)
def inv(x):
    assert x.l>0,x
    return I(UNIT**2//x.h,-((-UNIT**2)//x.l))
def sqrt(x):
    assert x.l>=0,x
    return I(isqrt(x.l*UNIT),isqrt(x.h*UNIT)+1)
def low(*xs):return I(min(z.l for z in xs),min(z.h for z in xs))
def high(*xs):return I(max(z.l for z in xs),max(z.h for z in xs))
@lru_cache(300000)
def _ep(n):
    if n<0:return inv(_ep(-n))
    assert n<=48*UNIT
    # Taylor at n/64 in [0,.75]. The remainder after term 24
    # is at most the final term by the ratio bound.
    u=v=a=b=UNIT
    for k in range(1,25):
        denom=64*k*UNIT
        u=u*n//denom; v=-((-v*n)//denom)
        a+=u;b+=v
        if v<=1:break
    y=I(a,b+v)
    for _ in range(6):y=y.sq()
    return y
def exp(x):
    if x.l==x.h:return _ep(x.l)
    return I(_ep(x.l).l,_ep(x.h).h)
def _lg(n):
    if n<UNIT:return -_lg_positive(inv(I(n,n)))
    return _lg_positive(I(n,n))
def _lg_positive(x):
    z=(x-1)/(x+1)
    assert z.l>=0 and 2*z.h<=UNIT
    acc=t=z;q=z.sq()
    for j in range(1,56):
        t=t*q;acc+=t/(2*j+1)
    return I(2*acc.l,2*acc.h+2*t.h)
def log(x):
    return I(_lg(x.l).l,_lg(x.h).h)
def _atan(q):
    y=sum(Fraction((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(48))
    rem=Fraction(1,97*q**97)
    return I((y*UNIT).__floor__(),((y+rem)*UNIT).__ceil__())
PI=16*_atan(5)-4*_atan(239)
C=inv(sqrt(2*PI))
def phi(x):return C*exp(-x.sq()/2)
@lru_cache(130000)
def _cdf(n):
    if n<0:return 1-_cdf(-n)
    if n>8*UNIT:return I(_cdf(8*UNIT).l,UNIT)
    # Integrate the normal by its positive Mills series about zero.
    # The ratio after term 144 is at most 64/291.
    a=b=u=v=n
    n2=n*n
    for k in range(1,145):
        den=(2*k+1)*UNIT**2
        u=u*n2//den;v=-((-v*n2)//den)
        a+=u;b+=v
        if k>=2 and v<=1 and 2*n2<=den:break
    return Q(1,2)+phi(I(n,n))*I(a,b+v)
def cdf(x):
    if x.l==x.h:return _cdf(x.l)
    return I(_cdf(x.l).l,_cdf(x.h).h)
def mills(x):return cdf(x)/phi(x)
def gaussian(S,D):
    s=sqrt(S)
    return exp(D/2)*cdf(-s/2-D/s)+exp(-D/2)*cdf(-s/2+D/s)
def tangent(S0,D):
    # For S>=D^2 the second derivative of F(S,D) is nonnegative.
    s=sqrt(S0)
    f=gaussian(S0,D)
    g=-phi(s/2)*exp(-D.sq()/(2*S0))/(2*s)
    return lambda S:f+g*(S-S0)
def lower_floor(Slo,Shi,Sm,D,floor):
    if high(Slo,floor).l<=D.sq().h:
        k=gaussian(high(Shi,floor),D)
        return lambda S:k
    line=tangent(high(Sm,floor),D)
    f0=gaussian(floor,D)
    return lambda S:low(line(S),f0)
def mills_price(si,hi):
    """Find a rational loss using two global lower tangents for the Mills sum."""
    s=Q(si,1000);h=Q(hi,100)
    assert 1<=si<=5000 and 0<=hi<=100
    def val(z):
        x=-s/2-z;y=-s/2+z
        a=mills(x);b=mills(y)
        return a,b,1+x*a,1+y*b
    # A binary search for an approximate maximizer of the required
    # coefficient. Correctness depends solely on the final tangents.
    left=0;right=3000000
    for _ in range(23):
        j=(left+right)//2
        a,b,g,k=val(Q(j,10**6))
        P=((1-h).sq()/s-a-h.sq()*b)/(a+b)
        if (-(1+P)*g+(h.sq()+P)*k).h<0:left=j
        else:right=j
    a,b,g,k=val(Q(right,10**6))
    p=max(0,((((1-h).sq()/s-a-h.sq()*b)/(a+b)).h*10**6)//UNIT+2)
    def check(q):
        P=Q(q,10**6)
        def test(z):
            a,b,g,k=val(z)
            v=(1+P)*a+(h.sq()+P)*b-(1-h).sq()/s
            return v,-(1+P)*g+(h.sq()+P)*k
        lo=-2000000;hi=3000000
        if test(Q(lo,10**6))[1].h>=0 or test(Q(hi,10**6))[1].l<=0:return False
        while hi-lo>1:
            j=(lo+hi)//2
            if test(Q(j,10**6))[1].h<0:lo=j
            else:hi=j
        a,u=test(Q(lo,10**6));b,v=test(Q(hi,10**6))
        return u.h<0 and v.l>=0 and (a+u*Q(1,10**6)).l>=0 and b.l>=0
    if p<=2 and check(0):return I(0)
    for delta in [0,5,10,50,100,200,1000]:
        if check(p+delta):return Q(p+delta,10**6)
    raise AssertionError(('Mills bounds',si,hi,p))
mills_price=lru_cache(10000)(mills_price)
if __name__=='__main__':
    print('pi',PI,'cdf(2)',cdf(I(2)),'log(2)',log(I(2)))
    print([(i,k,mills_price(i,k)) for i in [370,500,650] for k in [0,20,30,40]])
