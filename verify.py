"""Independent exact replay. No search code or floating point acceptance tests."""
import json,sys,re
from pathlib import Path
from functools import lru_cache
from collections import Counter
from bounds import I,Q,exp,log,phi,cdf,gaussian,tangent,sqrt,low,high,UNIT,lower_floor,mills_price
import marks
if not __debug__:raise RuntimeError('enable assertions')
HERE=Path(__file__).resolve().parent
from inputs import UP,PUB
RAW=list(map(int,re.findall(r'^(\d+)',(UP/'RateData.lean').read_text(),re.M)))
assert len(RAW)==526
RATES={}
for p in range(236,762):
    for t in range(99,0,-1):
        a=RAW[p-236]//(10**16)**t%(10**16)
        RATES[p,t]=min(a or 10**13,RATES.get((p-1,t),10**13),RATES.get((p,t+1),10**13))
COUNT=Counter()
MARGIN={}
def positive(key,x):
    assert x.l>0,(key,x)
    MARGIN[key]=min(MARGIN.get(key,UNIT),x.l)
    COUNT[key]+=1
def coverage(g,l,w,delta,C,P,R,B,T,cuts,h):
    assert g.l>0 and l.l>0 and w.l>0 and delta.l>=0
    if not cuts:
        positive('single shifted',g-P*low(B,T))
        return
    assert P.l>0
    start=g/P
    j0=0
    common=(cuts[0]==1)
    if common:
        cuts=cuts[1:]
        u=low(I(1),2*sqrt(Q(116,100)*T))
        kappa=((1-h)/(1-h*u)).sq()*(1+u)/4
        lq=l*exp(-B)
        lm=B*l/(1-exp(-B))
    for a,(j,f) in enumerate(cuts):
        assert j0<j and 8<=j<=44
        j0=j
        d=Q(j,100)
        denom=1-d-d*R/w
        assert denom.l>0
        end=(1-d)*T+d*(delta-g)/w
        A=C*Q(101,100).sq()*(1-d)/(16*d*d*d)
        if f<0:
            assert a==len(cuts)-1 and f==-1
            stop=low(end,B)
        else:
            assert f>0 and a<len(cuts)-1
            stop=Q(f,10**6)
            assert stop.l>start.h
        if start.l<=stop.h:
            if common:
                # Common Gaussian reference in both estimates.
                # On q_j,x <= B the discount 1-exp(-q_j-x) is at least
                # x(1-x/2)+exp(-B)h_B q_j. Use x <= c_d/d.
                for x in (start,stop):
                    H=A*x.sq()/C
                    z=high(I(0),C*kappa*(d+sqrt(2*d*H))-lq)
                    positive('common mixture',g-d*delta-C*H+lm*x*(1-x/(2*d))-z*B)
                start=stop
                continue
            # Convex on either side of the crossing. Checking the
            # crossing even when it is just outside the interval is safe.
            inter=(end+denom*g/l)/(1+denom*P/l)
            points=[start,stop]
            if start.l<=inter.h and inter.l<=stop.h:points.append(inter)
            for x in points:
                q=low((P*x-g)/l,(end-x)/denom)
                positive('mixture endpoint',g-R*q-d*delta-A*x.sq()+l*x)
        start=stop
    assert cuts[-1][1]==-1
class Verify:
    def __init__(self,plan):
        lo,hi,m,n,u,v=plan
        assert 500000<=lo<hi<=600000 and min(m,n,u,v)>0
        self.p=[lo*100-1,10**8-hi*100-1]
        self.m=[Q(m,10**5),Q(n,10**5)]
        self.u=[Q(u,10**7),Q(v,10**7)]
        # Each Gaussian variance is bounded by twice the log of the full
        # exponential moment, bounded in turn by the graph Gram test.
        bound=-2*sum(M*log(Q(p,10**8)) for M,p in zip(self.m,self.p))
        assert bound.h<=8*UNIT,bound
    @lru_cache(None)
    def rates(self,j,k):
        assert 0<=k<=40
        if k==0:return I(0),I(0)
        t=Q(k,100);x=self.p[1-j];p=Q(x,10**8)
        mu=self.m[1-j]
        b=p+(1-p)*t
        J=mu*(b*log(b/p)+(1-b)*log(1-t))
        # Monotonicity in both variables as in the public checker.
        k0=next(t0 for t0 in [12,18,22,25,27,29,31,33,*range(34,41)] if t0>=k)
        K=mu*t.sq()*Q(RATES[x//10**5,k0],10**8)
        assert K.l>0 and J.l>=K.h,(j,k,K,J)
        return K,J
    def bids(self,ij,D):
        r,t=[Q(i,100) for i in ij]
        k,x=self.rates(0,ij[0]);l,y=self.rates(1,ij[1])
        data=[]
        for v,w in self.corners:
            a=D/2-self.u[0]-(v+r.sq()*w)/2
            b=-D/2-self.u[1]-(w+t.sq()*v)/2
            S=(1-t).sq()*v+(1-r).sq()*w
            data.append((S,exp(a+k),exp(b+l),exp(a+x),exp(b+y)))
        return data
    def aux(self,rec):
        b,d,e=rec
        assert 0<=b<20000
        B=Q(b,10000);disc=exp(-B)
        for j,D in enumerate([Q(d,100),Q(e,100)]):
            rows=self.bids([40,40],D)
            sl,sh=rows[0][0],rows[-1][0]
            line=lower_floor(sl,sh,(sl+sh)/2,D,Q(37,100).sq())
            for S,_,_,X,Y in rows:
                val=X+Y*disc if j else X*disc+Y
                positive('no loss',line(S)-val)
        return B
    def recip(self,rows,B):
        end=2*B
        r0=t0=25
        for line in rows:
            separate=len(line)>=4
            if separate:i,j,k,d=line[:4]
            else:
                i,j,d=line
                k=j
            assert 0<=j<=r0 and 0<=k<=t0
            r0,t0=j,k
            start=Q(i,10**4)
            assert 0<=start.l and start.h<end.l
            D=Q(d,100);r=Q(j,100);t=Q(k,100)
            data=self.bids([j,k],D)
            sl,sh=data[0][0],data[-1][0]
            assert (3*sh).h<=4*UNIT
            if len(line)==5:
                self.norm(data,D,r,t,Q(line[4],1000),start,end)
                end=start
                COUNT['norm bands']+=1
                continue
            assert len(line)<=4
            S0=(sl+sh)/2;s0=sqrt(S0)
            c=2*cdf(s0/2)-1
            slope=c*phi(s0/2)/s0
            m=(exp(D/2)+exp(-D/2))/2
            b=((exp(D/2)-exp(-D/2))/2).sq()
            d1=-D if separate else Q(abs(d),100)
            d2=D if separate else Q(abs(d),100)
            def n1(y):return (exp((1-t).sq()*y)-1)*exp(d1)/8
            def n2(y):return (exp((1-r).sq()*y)-1)*exp(d2)/8
            y0=(start+end)/2
            q=b+c.sq()+(n1(y0)+n2(y0))/2
            for y in (start,end):
                p=exp(-y);a1=n1(y);a2=n2(y)
                for S,_,_,X,Y in data:
                    upper=b+c.sq()+slope*(S-S0)
                    L=m-(q+upper)/(2*sqrt(q))
                    positive('common colour',L-high(X*p+Y+a1/(2*sqrt(q)),Y*p+X+a2/(2*sqrt(q))))
            end=start
            COUNT['bands']+=1
        return end
    def norm(self,data,D,r,t,k,start,end):
        sl,sh=data[0][0],data[-1][0]
        floor=Q(8,100)
        lowS,top=high(sl,floor),high(sh,floor)
        rho=2*D/(3*top)
        det4=2*k-1-rho.sq()
        assert det4.l>0
        assert (k-1-(1-3*top/2)*sqrt(k.sq()-rho.sq())).h<=0
        eta=4*phi(sqrt(lowS)/2)*exp(-D.sq()/(2*top))/(sqrt(lowS)*det4)
        line=lower_floor(sl,sh,(sl+sh)/2,D,floor)
        def n1(y):return (exp((1-t).sq()*y)-1)*(k-rho)/4
        def n2(y):return (exp((1-r).sq()*y)-1)*(k+rho)/4
        mid=(start+end)/2
        q=1+(n1(mid)+n2(mid))/2
        for y in (start,end):
            p=exp(-y)
            L=eta*(1-(q+1)/(2*sqrt(q)))
            a=eta*n1(y)/(2*sqrt(q))
            b=eta*n2(y)/(2*sqrt(q))
            for S,_,_,X,Y in data:
                positive('tilted norm',line(S)+L-high(X*p+Y+a,Y*p+X+b))
    def mix(self,rec,B,T):
        i,j,d,cuts=rec
        D=Q(d,1000)
        rows=self.bids([i,j],D)
        sl,sh=rows[0][0],rows[-1][0]
        assert sl.l>D.sq().h
        line=tangent((sl+sh)/2,D)
        gs=[];ls=[];ws=[];ds=[];fs=[]
        E=exp(Q(126,10**5)*B)
        hB=(1-exp(-B))/B
        for S,U,V,X,Y in rows:
            F=line(S)
            assert F.l>0
            fs.append(F)
            gs.append(1-E*(U+V)/F)
            ls.append(E*low(U,V)*hB)
            ws.append(E*low(X,Y)*hB)
            ds.append(E*(X+Y-U-V)/F)
        g=low(*gs).lo()-Q(2,10**8)
        l=(low(*ls)/high(*fs)).lo()
        w=(low(*ws)/high(*fs)).lo()
        delta=high(*ds).hi()
        s=sqrt(sl);si=s.l*1000//UNIT
        C=(4*phi(s/2)/s/low(*fs)).hi()
        P=mills_price(si,0);R=mills_price(si,min(i,j))
        coverage(g,l,w,delta,C,P,R,B,T,cuts,Q(min(i,j),100))
    def branch(self,node,bounds=None):
        if bounds is None:bounds=I(0),I(8),I(0),I(8)
        a,b,c,d=bounds
        if node[0]==0:
            assert len(node)==3
            if (b-a).l>=(d-c).h:
                m=(a+b)/2
                assert m.l==m.h
                halves=[(a,m,c,d),(m,b,c,d)]
            else:
                assert (b-a).h<(d-c).l
                m=(c+d)/2
                assert m.l==m.h
                halves=[(a,b,c,m),(a,b,m,d)]
            self.branch(node[1],halves[0]);self.branch(node[2],halves[1])
            return
        self.corners=[(a,c),(a,d),(b,c),(b,d)]
        COUNT['boxes']+=1
        try:
            B=self.aux(node[0])
            if B.h==0:
                assert len(node)==1
                return
            T=self.recip(node[1],B)
            if T.h==0:
                assert len(node)==2
                return
            assert len(node)==3
            self.mix(node[2],B,T)
        except Exception:
            print('failed',self.corners,node,flush=True)
            raise
def run(file,tail=False):
    marks.run()
    assert (Q(10)/(exp(I(9))-10)).h<Q(126,10**5).l
    assert mills_price(370,40).h==0
    target,rows,*extra=json.loads(file.read_text())
    assert len(extra)==int(tail)
    left=500000
    for i,(plan,node) in enumerate(rows):
        assert plan[0]==left
        Verify(plan).branch(node)
        left=plan[1]
        print('verified degree family',i,plan[:2],'boxes so far',COUNT['boxes'],flush=True)
    print(dict(COUNT))
    print('min local margins', {k:round(v/UNIT,13) for k,v in MARGIN.items()})
    return target,[x[0] for x in rows]
if __name__=='__main__':run(HERE/(sys.argv[1] if len(sys.argv)>1 else 'trial.json'))
