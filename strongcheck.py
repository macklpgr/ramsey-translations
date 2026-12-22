"""Check the common law certificate, then price against the revised public profile."""
import public_check as p
from bounds import Q,UNIT,exp
from verify import HERE,run
import json,sys
def check(file):
    goal,plans=run(file,tail=True)
    profile=p.final()
    test=p.oracle(profile)
    H=p.F(goal*p.S,2*10**6)
    assert 0<goal<=1088500
    ledger=[]
    support=p.supports(profile)
    def budget(row):
        test(200,H,row)
        w,m,n,A,C=row
        B,D=support(m,A),support(n,C)
        assert all(int(y)==y for y in (A,C,B,D,(w+m+n)*10**12))
        ledger.append([int(A),int(C),int(B),int(D),int((w+m+n)*10**12)])
    p.MARGIN.pop('budget slack')
    count=p.COUNT['budget slack']
    for lo,hi,m,n,u,v in plans:
        a=p.F(m,10**5)
        b=p.F(n,10**5)
        for d in (lo,hi):
            x,y=p.threshold(d)
            A=u*(p.S//10**7)+p.up(p.S*a*p.logcost(x.numerator,x.denominator))
            C=v*(p.S//10**7)+p.up(p.S*b*p.logcost(y.numerator,y.denominator))
            budget((p.F(1),a,b,A,C))
    tail=json.loads(file.read_text())[2]
    p.cover(tail,plans[-1][1],620000,budget)
    budget(p.single(163,0,False,620000))
    assert all(all(type(i)==int for i in r) for r in ledger)
    assert ledger==json.loads((HERE/'budgets.json').read_text())
    print('central families',len(plans),'outer families',len(tail)+1)
    print('new budgets',p.COUNT['budget slack']-count,'slack',float(p.MARGIN['budget slack']))
    b=exp(Q(goal,10**6))
    print('conditional log bound',goal,'/1000000, base strictly below',1+(b.h*10**7//UNIT),'/10000000')
if __name__=='__main__':check(HERE/(sys.argv[1] if len(sys.argv)>1 else 'strong.json'))
