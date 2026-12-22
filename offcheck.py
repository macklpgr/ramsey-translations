"""Replay off-diagonal improvement against the public v3 profile only."""
from functools import lru_cache
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import math,sys,json,os
from records import old,upgraded,check_exact,UP,PUB,S,rates
from bounds import I,Q,UNIT,log,phi,cdf
if not __debug__:raise RuntimeError('enable assertions')
os.environ['R']=str(UP.parent)
sys.path.insert(0,str(PUB/'revision3'))
from joint import inner
HERE=Path(__file__).resolve().parent
PROFILE=dict(tuple(map(int,s.split())) for s in (PUB/'revision3/profile.txt').read_text().splitlines())
assert set(PROFILE)=={0,*range(4,201)}
PROFILE.update({400-i:v for i,v in PROFILE.items()})
ROWS=check_exact.source()
COUNT=Counter()
MARGIN={}
def positive(name,g):
    assert g>0,(name,g)
    MARGIN[name]=min(MARGIN.get(name,g),g)
    COUNT[name]+=1
def up(x):
    return -((-x.numerator)//x.denominator)
@lru_cache(None)
def logcost(d,unit):
    assert 0<d<=unit
    x=Q(d,unit)
    k=0
    while 2*x.l<UNIT:
        x=x*2
        k+=1
    return F((k*log(I(2))-log(x)).h,UNIT)
@lru_cache(None)
def grants():
    import windows
    data=json.loads((PUB/'revision3/prices.json').read_text())
    reductions=[tuple(map(int,s.split())) for s in (PUB/'revision3/reductions.tsv').read_text().splitlines()]
    windows.grants(data,reductions)
    for (i,h),cap in zip(reductions,windows.arrays("Heat/Inputs.lean")):
        assert cap[2]==cap[9]==upgraded()[200,i+2][1]
@lru_cache(None)
def legacy(i,j):
    if i==200:
        grants()
        (row,witness),gain=upgraded()[i,j]
    else:
        row,witness=old()[i,j]
        gain=0
    # The inner checker reserves four support slots. Discard the old
    # supports. The fees and scalar proof use none of these slots.
    sp=row[:]
    for k in (6,8,12,14):sp[k]=S+sp[2]
    positive('old scalar gap',inner(sp,witness))
    for _,_,a,b in witness[2]:
        for side in (a,b):assert (side//10**160)%10**10==0
    p,q,D,E,w,u,r,s=rates((row,witness))
    assert max(r,s)<=44
    boost=1+F(gain,10**6)
    return (F(p,S),F(D,S)*boost,F(S,w),F(r,100)),(F(q,S),F(E,S)*boost,F(u,w),F(s,100))
def allowable(record,x):
    p,D,mu,r=record
    assert 0<x<1
    if x>=p:return mu
    a=x*(1-p)/(p*(1-x))
    if x<=F(236,1000) and p<=F(1,2):
        COUNT['sharp Gaussian extension']+=1
        return mu*a
    COUNT['selector extension']+=1
    return mu*a*a*(1-r)/(1-a*r)
def price(d,mu,cap):
    return up(S*(logcost(cap.numerator,cap.denominator)+mu*logcost(d.numerator,d.denominator)))
def supports(profile):
    @lru_cache(None)
    def sup(mu,A):
        # Integer numerators of A and B in trillionths. mu is exact.
        m,n=mu.numerator,mu.denominator
        assert A*n>m*profile[400]
        return max(-((i*A*n-400*m*h)//((400-i)*n)) for i,h in profile.items() if i<400)
    return sup
def pair(plan):
    l,h,i,j,rev,m,n=plan
    assert rev in [0,1] and 0<l<h<10**6 and min(m,n)>0
    a,b=legacy(i,j)
    if rev:a,b=b,a
    m,n=F(m,10**6),F(n,10**6)
    L,H=threshold(l)[0],threshold(h)[1]
    assert m<=allowable(a,L) and n<=allowable(b,H)
    for z in (l,h):
        p,q=threshold(z)
        yield F(1),m,n,price(p,m,a[1]),price(q,n,b[1])
def threshold(d):
    t=d*100
    return F(t-1,10**8),F(10**8-t-1,10**8)
def single(i,j,rev,d):
    stop,w,u,p,_,A,_,C,_=ROWS[i][j]
    z=10**6-d if rev else d
    assert u==0 and p<stop<=z*10**6
    if rev:return F(w,S),F(0),F(1),C,A
    return F(w,S),F(1),F(0),A,C
def oracle(profile):
    sup=supports(profile)
    def check(x,H,row):
        w,m,n,A,C=row
        B=sup(m,A)
        D=sup(n,C)
        height=F((400-x)*(A+D)+x*(C+B),400)/(w+m+n)
        positive('budget slack',(H-height)/S)
    return check
def sharp():
    # The real y with Phi(-y)=.236 lies above .7192.
    t=Q(7192,10000);p=Q(236,1000)
    assert (cdf(-t)-p).l>0
    assert (p*t-Q(55,100)*phi(t)).l>0
def load():
    a=json.loads((HERE/'off.json').read_text())
    assert len(a)>0
    return a
def run():
    sharp()
    rows=load()
    first,last=rows[0][0],rows[-1][1]
    assert first==57 and last==81
    check=oracle(PROFILE)
    nxt=first;v=PROFILE[first]
    out=PROFILE.copy()
    for i,j,H,K,plans in rows:
        assert i==nxt<j and i<j<=last and v==H and min(H,K)>0
        def test(plan):
            check(i,H,plan)
            check(j,K,plan)
        test(single(90,1,True,610000))
        left=610000
        for plan in plans:
            assert plan[0]==left<plan[1]
            left=plan[1]
            COUNT['new intervals']+=1
            for row in pair(plan):test(row)
        assert left==835000
        test(single(47,0,False,835000))
        for k in range(i,j+1):
            f=up(F((j-k)*H+(k-i)*K,j-i))
            assert f<=PROFILE[k]
            out[k]=out[400-k]=f
        nxt,v=j,K
    assert nxt==last and v==PROFILE[last]
    print(dict(COUNT))
    print({k:float(v) for k,v in MARGIN.items()})
    for k in [57,60,64,68,71,74,78,81]:print('knot',k,PROFILE[k],out[k])
    return out
if __name__=='__main__':run()
