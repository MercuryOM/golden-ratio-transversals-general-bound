"""Check logs, compare solver kernels and check a rational control family."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from fractions import Fraction
import sys
if not __debug__: raise RuntimeError("Python -O is not supported")
root=Path(__file__).parent
where=Path(sys.argv[1]) if len(sys.argv)>1 else root
def txt(p): return p.read_text(encoding='utf-8-sig')
def prefix(name):
    source=txt(root/(name+'.cpp')).split('int blocks[')[0] if name!='shell' else txt(root/'shell.cpp').split('int slots[')[0]
    on=False
    rows=[]
    for s in source.splitlines():
        if s=='#ifdef VALIDATE': on=True
        elif s=='#endif': on=False
        elif not on and not s.lstrip().startswith('//') and not s.startswith('constexpr int target='):
            rows.append(''.join(s.split()))
    assert not on
    return ''.join(rows)
assert prefix('refine')==prefix('shell')==prefix('hole')
for name,t in [('refine',1618500),('hole',1618033),('shell',1618033)]:
    assert 'constexpr int target='+str(t)+';' in txt(root/(name+'.cpp'))
print('PASS same geometric kernel apart from optional validation and threshold')
def stats(name,first):
    log=txt(where/(name+'.log')).splitlines()
    row=log[-1].split()
    assert row[0]==first
    levels=list(map(int,row[row.index('levels')+1:]))
    skipped=int(row[row.index('retained')+1]) if name=='hole' else 0
    assert sum(levels)==int(row[row.index('domains')+1])+skipped
    assert all(x%8==0 for x in levels[1:])
    assert all(x*8>=y for x,y in zip(levels,levels[1:]))
    assert not any('UNRESOLVED' in s for s in log)
    if first=='PASS':
        assert levels[0]==sum(32*(i+1) for i in range(25,42))
        assert [int(s.split()[1]) for s in log if s.startswith('d-bin')]==list(range(25,42))
    else:
        assert levels[0]==4*13*7
    print(name,log[-1])
    return log
stats('refine','PASS')
stats('hole','PASS')
log=stats('shell','DONE')
R=[tuple(map(int,s.split()[1:])) for s in log if s.startswith('retain ')]
assert len(R)==len(set(R))==int(log[-1].split()[2])
assert all(428<=i<444 and -296<=j<-244 and 484<=h<512 for i,j,h in R)
print('Envelope denominators 512',[(min(t),max(t)+1) for t in zip(*R)])
print('Half-diameter bins',sorted(Counter(i for i,j,h in R).items()))
M=10**9
d,q,h,k=850650640,525731006,999999800,618033864
X=[(-d,0),(0,-k),(d,0),(q,h),(-q,h)]
def det(a,b,x):return (b[0]-a[0])*(x[1]-a[1])-(b[1]-a[1])*(x[0]-a[0])
def d2(a,b):return sum((p-q)**2 for p,q in zip(a,b))
assert max(abs(x)+2*abs(y) for x,y in X)==q+2*h
assert max(d2(a,b) for a,b in combinations(X,2))==4*d*d
for a,b,c in combinations(X,3):
    assert det(a,b,c)**2<M*M*max(d2(a,b),d2(a,c),d2(b,c))
sq=[]
for a,b in combinations(X,2):
    z=[det(a,b,p) for p in X]
    sq.append(Fraction((max(z)-min(z))**2,M*M*d2(a,b)))
assert Fraction(1618033,10**6)**2<min(sq)<Fraction(1618033988,10**9)**2
cell=tuple(512*u//M for u in (d,-q,h))
assert cell in R
print('PASS rational control, width squared',min(sq),'retained',cell)


