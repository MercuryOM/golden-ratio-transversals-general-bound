"""Optional adversarial and legacy checks. No access to folders other than the specified four."""
import os,sys,subprocess as sp,random,json
from itertools import combinations
from fractions import Fraction as F
from pathlib import Path
if not __debug__:raise RuntimeError()
root=Path(__file__).resolve().parent
os.chdir(root);os.environ.update(TMP=str(root),TEMP=str(root))
A3=root.parent/'Audit3'
sp.run(['g++','-std=c++20','-O3','-fsanitize=signed-integer-overflow','-fsanitize-undefined-trap-on-error',A3/'lower_safe.cpp','-o','lower.exe'],check=True)
sp.run([root/'lower.exe'],check=True)
sp.run([sys.executable,'-B',A3/'mixed.py'],check=True)
# Avoid the old adjacent-pair tree import in dual.py, retain its row generator.
def src(f):return (A3/f).read_text(encoding='utf8')
d=src('dual.py').split('ws=json.loads(')[0]
p=src('pair.py').split('from dual import *')[1].replace("Path('pair_weights.json')","Path('../Audit3/pair_weights.json')")
assert 'Round3/' not in d+p and 'build' not in sys.argv
exec(compile(d+'\n'+p,'Audit3_pair_only','exec'),{'__name__':'audit5'})
sp.run([sys.executable,'-B','../Audit4/obstruction.py'],check=True)
print('PASS auxiliary checks')
# Every non-collinear set can be scaled by its largest three-point minimum height.
# Compute the squared scale-free ratio w^2 / max(height_min^2) without square roots.
def ratio(points):
    X=list(dict.fromkeys(points))
    a,b=0,1;u,v=10**40,1
    def dist(p,q):return (p[0]-q[0])**2+(p[1]-q[1])**2
    for i,j in combinations(range(len(X)),2):
        p,q=X[i],X[j];dx,dy=q[0]-p[0],q[1]-p[1]
        zs=[dx*(r[1]-p[1])-dy*(r[0]-p[0])for r in X]
        e=dist(p,q);z=(max(zs)-min(zs))**2
        if z*v<u*e:u,v=z,e
        for k in range(j+1,len(X)):
            l=max(e,dist(p,X[k]),dist(q,X[k]))
            if zs[k]**2*b>a*l:a,b=zs[k]**2,l
    assert a>0
    n,m=u*b,v*a
    assert n*2<3*m or (2*n-3*m)**2<5*m*m,(points,n,m)
    return F(n,m)
rng=random.Random(4752184)
P=[(-850650808,0),(0,-618033989),(850650808,0),(525731112,1000000000),(-525731112,1000000000)]
# Obstruction direction rounded to integers. Try both signs and extra points on the two difficult arcs.
V=[(-380422607,0),(200811416,0),(380422607,0),(1286576328,-1000000000),(1141267820,0)]
for mode in range(3):
    best=0
    for it in range(3000):
        scale=10**rng.randrange(1,8)
        def noise():return rng.randint(-scale,scale)
        if mode==0:
            pts=[(x+noise(),y+noise())for x,y in P]
            for i in rng.sample(range(5),rng.randint(2,5)):
                x,y=pts[i];pts.append((x+noise(),y+noise()))
        elif mode==1:
            t=rng.choice([-1,1])*scale
            pts=[(x+t*h//10**9,y+t*k//10**9)for (x,y),(h,k) in zip(P,V)]
            for i in (1,3):
                x,y=pts[i];h,k=pts[i+1];f=rng.choice([0,1,2,5,9,10,11,19,20])
                pts.append((x+f*(h-x)//20+noise(),y+f*(k-y)//20+noise()))
        else:
            pts=[(rng.randrange(-10**9,10**9),rng.randrange(-10**9,10**9))for i in range(rng.randrange(5,13))]
        val=ratio(pts)
        if val>best:best,who=val,pts
    print('strictly below phi',mode,'trials',it+1,'max squared',best,'approx',float(best)**.5,'sample',who)
