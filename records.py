"""Read pinned Ramsey proof price data, with no mutation."""
from pathlib import Path
from hashlib import sha256
from functools import lru_cache
from fractions import Fraction as Q
import sys,re,json
from inputs import UP,PUB
sys.path.insert(0,str(PUB))
import check_exact
S=10**12
@lru_cache(None)
def old():
    rows=check_exact.source()
    out={}
    for file in sorted((UP/'Joint').glob('Cases*.lean')):
        for k,v in re.findall(r'def joints(\d+) : List Joint :=(.*?)theorem',file.read_text(),re.S):
            i=int(k)
            data=list(map(int,re.findall(r'\d+',v)))
            assert len(data)==50*(len(rows[i])-2),(i,len(data),len(rows[i]))
            for j in range(2,len(rows[i])):
                a,b,*parts=data[50*(j-2):50*(j-1)]
                o=[a,b,[parts[t:t+4] for t in range(0,48,4)]]
                out[i,j]=(rows[i][j],o)
    assert len(out)==sum(len(rows[i])-2 for i in range(72,200))
    return out
def rates(rec):
    r,o=rec
    d,w,u,p,q,a,b,c,e,p2,q2,A,B,C,E=r
    D=o[0]%10**16;H=o[1]%10**16
    r1=max([12]+[(z[3]//10**160)//10**10 for z in o[2]])
    r2=max([12]+[(z[2]//10**160)//10**10 for z in o[2]])
    return p,q2,D,H,w,u,r1,r2
if __name__=='__main__':
    R=old()
    print(len(R),rates(R[72,3]))
    from collections import Counter
    print(Counter(rates(row)[-2] for row in R.values()))
    print(Counter(rates(row)[-1] for row in R.values()))

@lru_cache(None)
def upgraded():
    r=PUB/'revision3'
    names=[int(s.split()[0]) for s in (r/'reductions.tsv').read_text().splitlines()]
    prices=json.loads((r/'prices.json').read_text())
    gains={i:int(g) for i,g in zip(names,re.findall(r'decode "(\d+) ',(r/'Window/Records.lean').read_text()))}
    assert len(gains)==159
    return {(200,k+2):(rec,gains.get(k,0)) for k,rec in enumerate(prices)}
