"""Mutation tests for the local and diagonal checkers. No files written."""
from contextlib import redirect_stdout
from io import StringIO
from copy import deepcopy
from verify import HERE, Verify

from bounds import Q,I
import json
if not __debug__:raise RuntimeError('enable assertions')
def reject(name,fn):
    try:
        with redirect_stdout(StringIO()):fn()
    except AssertionError:
        print('rejected',name)
        return
    raise RuntimeError('accepted damaged certificate '+name)
def example(node,bounds=(I(0),I(8),I(0),I(8))):
    if node[0]!=0:
        if len(node)>2 and len(node[1])>1 and len(node[2][3])>1:return node,bounds
        return
    a,b,c,d=bounds
    if (b-a).l>=(d-c).h:
        m=(a+b)/2
        return example(node[1],(a,m,c,d)) or example(node[2],(m,b,c,d))
    m=(c+d)/2
    return example(node[1],(a,b,c,m)) or example(node[2],(a,b,m,d))
target,rows,tail=json.loads((HERE/'strong.json').read_text())
plan,tree=rows[0]
leaf,bounds=example(tree)
V=Verify(plan)
V.branch(leaf,bounds)
def damaged(name,indices,value):
    c=deepcopy(leaf)
    z=c
    for i in indices[:-1]:z=z[i]
    z[indices[-1]]=value
    reject(name,lambda:V.branch(c,bounds))
damaged('extreme split multiplier',(0,2),150)
damaged('moment range reset',(1,1,0),leaf[1][0][0]+1)
damaged('increasing opposite coefficient',(1,1,1),leaf[1][0][1]+1)
damaged('coefficient outside likelihood proof',(1,0,1),26)
damaged('missing final mixture endpoint',(2,3,-1,1),30000)
damaged('reversed mixture order',(2,3,1,0),leaf[2][3][0][0])
damaged('oversized first mixture interval',(2,3,0,1),1000000)
damaged('one multiplier for impossible strip',(1,0,-1),125)
def oversized():
    V.corners=[(a,b) for a in [I(0),I(4)] for b in [I(0),I(4)]]
    V.recip([[100,20,20,1]],Q(1,2))
reject('variance outside Gaussian minimum proof',oversized)
from public_check import cover,oracle,PROFILE,F
reject('gap in degree cover',lambda:cover(tail,548001,620000,lambda row: None))
reject('exponent below budget',lambda:oracle(PROFILE)(200,F(1),(F(1),F(0),F(0),10**12,10**12)))
print('all mutation tests passed')
