"""Check the two manifests as trees of dyadic boxes. This does not verify
the geometry inside closed boxes; rerun the C++ searches for that."""
from pathlib import Path
from collections import Counter
from itertools import product
from fractions import Fraction as F
import sys
if not __debug__:raise RuntimeError("Run without -O")
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent

def read(fn,cols):
    d={}
    with (base/fn).open(encoding="ascii") as stream:
        for l in stream:
            x=l.split()
            assert len(x)==cols
            name=tuple(map(int,x[:4]))
            assert name not in d
            d[name]=(x[4],*map(int,x[5:]))
    return d

def children(l,i,j,k):
    for u,v,w in product(range(2), repeat=3):
        yield l+1,2*i+u,2*j+v,2*k+w

# A box containing the exact regular example must not be discarded globally.
d0=F('0.8506508083520399321815404971')
k0=F('0.6180339887498948482045868344')
e=F(1,10**28)
assert (k0-e)**2+k0-e<1<(k0+e)**2+k0+e
assert (d0-e)**2*(2-k0+e)<1<(d0+e)**2*(2-k0-e)
def regular(l,i,j,h):
    s=2**l
    return (i<s*(d0-e) and s*(d0+e)<i+1 and
            j<-s*(d0+e)*(k0+e) and -s*(d0-e)*(k0-e)<j+1 and h+1==s)

roots=[(5,i,j,h) for i in range(25,42) for j in range(-i-1,0) for h in range(32)]
assert len(roots)==18496
O=read('outer.tree',6);I=read('inner.tree',8)
batches=[]
for stage,A in enumerate([O,I]):
    total=hits=split=done=regular_closures=0
    leaves=Counter()
    stack=list(roots if stage==0 else batches)
    n0=len(stack);size=len(A)
    assert len(set(stack))==n0 and n0>0
    while stack:
        b=stack.pop()
        l,i,j,h=b
        assert (5<=l<=15 if stage==0 else 9<=l<=26)
        flag,cost,*more=A.pop(b)
        assert cost>=0
        total+=cost
        if stage:
            depth,loc=more
            assert 0<=depth<=50 and 0<=loc<=cost
            assert (i>=107*(1<<(l-7)) and i+1<=111*(1<<(l-7)) and
                    j>=-74*(1<<(l-7)) and j+1<=-61*(1<<(l-7)) and
                    h>=121*(1<<(l-7)) and h+1<=2**l)
        if flag=='split':
            stack.extend(children(*b));split+=1
        elif flag=='pass':
            assert not stage and l==9
            batches.append(b)
        else:
            assert flag=='closed'
            if stage: hits+=loc
            if regular(*b):
                assert stage and loc>0
                regular_closures+=1
                print('Regular instance enters local lemma in',b,'visits',cost,'local calls',loc)
            done+=1
            leaves[l]+=1
    assert not A and size==n0+8*split
    if stage: assert regular_closures==1
    else: assert sum(regular(*b) for b in batches)==1
    print('PASS',('outer','inner')[stage],'input',n0,'boxes',size,'split',split,
          'closed',done,'sent',0 if stage else len(batches),'visits',total,'local',hits)
    print('closed by level',sorted(leaves.items()))

