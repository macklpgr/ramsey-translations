"""Exact check of scalar mark comparison in comparison.md."""
from bounds import I,Q,exp,sqrt,UNIT,low,high
from functools import lru_cache
C=Q(2,5)
@lru_cache(40000)
def f(a,b):
    A=Q(a,UNIT);B=Q(b,UNIT)
    return (exp(A*B)-1-A*B)*exp(-B)/B.sq()
def norm(a,b):
    return f(a.l,b.h)
def g(a,b):
    return (1-exp(-a*b))/b
def check(B,U,y,z,d,e):
    # Mark maximum between B and U. Parameter y in [y,z], d in [d,e].
    p=exp(-C*y*B);q=exp(-C*z*U)
    V=(1-d)*norm(1-C*z,U)+d*norm(I(1),U)+norm(y,U)
    h=(1-e)*p+e
    k=(1-e)/e
    def term(r0,r1,x):
        def den(r):
            assert r.l>=0 and r.h<=UNIT
            return (sqrt(1+k*r)+sqrt(1-r)).sq()
        r0=high(I(0),r0);r1=low(I(1),r1)
        return x.sq()/low(den(r0),den(r1))
    # r1 increases with B,y,d. r2 increases with B,d and decreases with y.
    r11=1-p/((1-d)*p+d)
    r12=1-q/((1-e)*q+e)
    r21=1-exp((z-1)*B)/((1-d)*exp(-C*z*B)+d)
    r22=1-exp((y-1)*U)/((1-e)*exp(-C*y*U)+e)
    x1=e*g(C*z,B)/((1-e)*q+e)
    r=high(I(0),1-(1+C)*y)
    x2=(e*g(1-y,B)+(1-e)*p*g(r,B))/((1-e)*exp(-C*y*U)+e)
    L=2*h*(term(r11,r12,x1)+term(r21,r22,x2))
    return (Q(101,100)*V-L).l>0
def run():
    n=0
    small=Q(1,200)
    assert (exp(small)/(1-small/2)-Q(101,100)).h<0
    stack=[(small,I(9),I(0),Q(5,7),Q(8,100),Q(44,100),0)]
    while stack:
        a,b,y,z,d,e,k=stack.pop()
        if check(a,b,y,z,d,e):
            n+=1
            continue
        assert k<48,(a,b,y,z,d,e)
        # split the widest dimension, in units chosen for efficiency only
        h=[(b-a).h/(b.h+UNIT//2),3*(z-y).h/UNIT,1.3*(e-d).h/UNIT]
        if max(h)==h[0]:
            m=(a+b)/2
            stack.extend([(a,m,y,z,d,e,k+1),(m,b,y,z,d,e,k+1)])
        elif max(h)==h[1]:
            m=(y+z)/2
            stack.extend([(a,b,y,m,d,e,k+1),(a,b,m,z,d,e,k+1)])
        else:
            m=(d+e)/2
            stack.extend([(a,b,y,z,d,m,k+1),(a,b,y,z,m,e,k+1)])
    print('scalar mark boxes',n,flush=True)
if __name__=='__main__':run()
