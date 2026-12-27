"""Independent interval reconstruction of the local certificate; dual hints from Audit4. Standard library only."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
if not __debug__:raise RuntimeError("Run without -O")
class I:
    def __init__(self,a,b=None):
        self.a,self.b=F(a),F(a if b is None else b)
        assert self.a<=self.b
    def __add__(self,b):
        b=iv(b);return I(self.a+b.a,self.b+b.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        b=iv(b);t=[self.a*b.a,self.a*b.b,self.b*b.a,self.b*b.b]
        return I(min(t),max(t))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=iv(b);assert b.a>0
        return self*I(1/b.b,1/b.a)
def iv(a):return a if isinstance(a,I) else I(a)
def pt(s):return I(F(s)-F(1,10**28),F(s)+F(1,10**28))
k=pt(".6180339887498948482045868344")
d=pt(".8506508083520399321815404971")
assert k.a**2+k.a<1<k.b**2+k.b
assert d.a**2*(2-k.a)<1<d.b**2*(2-k.b)
q=d*k
l=2*d; b=q+d; side=2*q;c=(1+k)/2
P=[(-d,0),(0,-k),(d,0),(q,1),(-q,1)]

# Inner grid and direction checks. The trigonometric values are
# sin(36 degrees) = side/2 * sqrt(5)/2, sin(72 degrees) = l/2 * sqrt(5)/2.
scale=1<<28
sin36=side*(1+2*k)/4
sin72=l*(1+2*k)/4
for value,grid in [(d,228344838),(q,141124871),(k,165902236),
   (sin36,157782402),(c,217168846),(sin72,255297290),(k/2,82951118)]:
    error=value*scale-grid
    assert -1<error.a<=error.b<1
assert 434337691<scale*(1+k.a)
assert F(1618033,10**6)<1+k.a
def absmax(a):
    t=iv(a)
    return max(abs(t.a),abs(t.b))
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def col(h):
    z=[int(j==h) for j in range(7)]
    V=[(-z[0],0),(z[1],z[2]),(z[0],0),(z[3],z[4]),(z[5],z[6])]
    def dist(i,j,h,length):
        e=sub(P[j],P[i]);v=sub(P[h],P[i])
        de=sub(V[j],V[i]);dv=sub(V[h],V[i])
        return det(de,v)+det(e,dv)-det(e,v)*dot(e,de)/(length*length)
    H=[];G=[]
    for i in range(5):
        j=(i+1)%5;a=(i+3)%5
        H.append(-dist(i,j,a,side)/side)
        G.append([dist(j,a,i,l),dist(a,i,j,l)])
    def excess(i,t):
        j=(i+1)%5;L=(i+2)%5;R=(i+4)%5
        u,v=(L,t) if t==i else (t,R)
        e=sub(P[L],P[R]);w=sub(P[u],P[v])
        de=sub(V[L],V[R]);dw=sub(V[u],V[v])
        # d[(e.w)/(|e| sqrt(|e|^2-1))] at value one
        return (dot(e,dw)+dot(de,w))/(l*b)-dot(e,de)/(l*l)-dot(e,de)/(b*b)

    geometry=[]
    def arc(i,p):
        r=(i+1)%5 if p==i else i
        L=(i+2)%5;R=(i+4)%5;C=(i+3)%5
        U=dist(L,R,p,l)/l;W=dist(L,R,r,l)/l
        T=-(9*U+11*W)/20
        left=[-U,F(51,100)*(excess(i,p)-U)]
        right=[-W,F(51,100)*(excess(i,r)-W)]
        J=[2*H[i]-z for z in right]+[11*H[i]-10*T]
        e=sub(P[R],P[L]);de=sub(V[R],V[L])
        w=[P[C][j]-(iv(P[p][j])+P[r][j])/2 for j in (0,1)]
        dw=[V[C][j]-F(V[p][j]+V[r][j],2) for j in (0,1)]
        offset=(dot(e,dw)+dot(de,w))/l   # ideal projection zero
        bottom=dist(L,R,C,l)/l
        geometry.extend([H[i],*left,*right,left[1]-left[0],right[1]-right[0],T,offset,bottom])
        assert absmax(H[i]-(bottom-(U+W)/2))<F(1,10**21)
        return U,left,right,J,F(9,10)*H[i]-T
    groups=G.copy()
    for i in range(5):
        p=(i+2)%5
        U,L,R,J,Z=arc(i,(i+1)%5)
        u,_,_,j,z=arc(p,p)
        A=c*(c-F(11,20)*k)
        groups.append([2*H[i]-x-y for x,y in product(L,R)])
        groups.append(J+j+[U+x+c*c*y for x,y in product(J,j)]
            +[u+y+c*c*x for x,y in product(J,j)]
            +[Z+A*y for y in j]+[z+A*x for x in J])
    return groups,geometry
cols=[col(j) for j in range(7)]
limits=[2390,2521,2521,2521,2521,1721,1721,2382,4388,2390]
assert len(cols[0][1])==100
for n,r in enumerate(zip(*(a[1] for a in cols))):
    assert sum(map(absmax,r))<F(limits[n%10],1000)
print("PASS grid centers, radial normals, 100 derivative estimates")
T=10**18
def integer(x):
    x=iv(x)
    t=round((x.a+x.b)*T/2)
    assert t-2<=T*x.a<=T*x.b<=t+2
    return t
rows=[[[integer(t) for t in row] for row in zip(*grp)] for grp in zip(*(a[0] for a in cols))]
assert [len(r) for r in rows]==[2]*5+[4,30]*5
J=[200,200,1102]
def corner(i,j): return 20+i+75+(2*j+2)//3
cost=[[16,16] for _ in range(5)]
for _ in range(5):
    cost.append([236]*4)
    cost.append(J+J+[corner(x,y) for x,y in product(J,J)]+[corner(y,x) for x,y in product(J,J)]
        +[82+20+75+(2*y+4)//5 for y in J]*2)
nodes=leaves=0
margin=F(1)
with Path(__file__).with_name('pentagon.jsonl').open() as fp:
    for j,sig in product(range(7),[-1,1]):
        todo=[[(r,16)] for r in reversed(rows[0])]
        while todo:
            A=todo.pop()
            y=json.loads(next(fp));nodes+=1
            if type(y)==int:
                assert 0<=y<len(rows)
                todo.extend(A+[pair] for pair in reversed(list(zip(rows[y],cost[y],strict=True))))
                continue
            assert type(y)==list and len(y)==len(A) and all(type(q)==int and q>=0 for q in y) and sum(y)>0
            B=[sum(t*r[i] for t,(r,_) in zip(y,A)) for i in range(7)]
            L=sig*B[j]-sum(abs(x) for i,x in enumerate(B) if i!=j)-14*sum(y)
            U=T*sum(t*w for t,(_,w) in zip(y,A))
            assert L*10000>U
            margin=min(margin,F(L,U));leaves+=1
    assert not fp.read().strip()
assert (nodes,leaves)==(21286,15334)
print('PASS local proof tree',nodes,'records',leaves,'leaves','margin',margin)

