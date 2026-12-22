"""Two applications of the off-diagonal descent and then the diagonal."""
from offcheck import *
from bounds import exp
def load2():
    return json.loads((HERE/'descent.json').read_text())
def cover(plans,left,end,test):
    for plan in plans:
        assert plan[0]==left<plan[1]
        left=plan[1]
        for row in pair(plan):test(row)
        COUNT['new intervals']+=1
    assert left==end
def stage2(early,heights,rows):
    assert len(heights)==len(rows)+1
    start=rows[0][0]
    assert 81<=start<start+len(rows)<200
    assert early[start]==heights[0] and early[start+len(rows)]==heights[-1]
    check=oracle(early)
    out=early.copy()
    for k,(j,L,R,plans) in enumerate(rows):
        v,w=heights[k:k+2]
        assert start+k==j and 0<v<=early[j] and 0<w<=early[j+1]
        out[j]=out[400-j]=v
        if not plans:
            assert v==early[j] and w==early[j+1]
            continue
        def test(row):
            check(j,v,row)
            check(j+1,w,row)
        lo,li,lj=L
        hi,ri,rj=R
        test(single(li,lj,True,lo))
        test(single(ri,rj,False,hi))
        cover(plans,lo,hi,test)
    return out
def diagonal(profile,target,plans):
    check=oracle(profile)
    assert 0<target<=1092746
    def test(row):check(200,F(target*S,2*10**6),row)
    cover(plans,500000,620000,test)
    test(single(163,0,False,620000))
    b=exp(Q(target,10**6))
    print('log bound',target,'/1000000, base strictly below',1+(b.h*10**7//UNIT),'/10000000')
def final():
    first=run()
    H,rows,last=load2()
    second=stage2(first,H,rows)
    print('second profile, selected knots')
    for k in [90,94,97,100,104,110,118,119]:print(k,first[k],second[k])
    diagonal(second,*last)
    print(dict(COUNT))
    print({k:float(v) for k,v in MARGIN.items()})
    return second
if __name__=='__main__':final()
