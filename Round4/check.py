"""Independent interval reconstruction of both linear certificates. Standard library only."""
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
def pt(s):return I(F(s)-F(1,10**14),F(s)+F(1,10**14))
k=pt(".61803398874989")
d=pt(".85065080835204")
assert k.a**2+k.a<1<k.b**2+k.b
assert d.a**2*(2-k.a)<1<d.b**2*(2-k.b)
q=d*k
l=2*d; b=q+d; side=2*q;c=(1+k)/2
P=[(-d,0),(0,-k),(d,0),(q,1),(-q,1),(0,-k)]
for scale,x,y,t in [
 (24,[14271552,8820304],10368889,2),
 (28,[228344838,141124871],165902236,2)]:
    for v,w in [(d,x[0]),(q,x[1]),(k,y)]:
        a=v*(2**scale)-w
        assert -t<a.a<=a.b<t
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def col(h,unrestricted=False):
    z=[int(j==h) for j in range(9)]
    V=[(-z[0],0),(z[1],z[2]),(z[0],0),(z[3],z[4]),(z[5],z[6]),(z[7],z[8])]
    def dist(i,j,h,length):
        e=sub(P[j],P[i]);v=sub(P[h],P[i])
        de=sub(V[j],V[i]);dv=sub(V[h],V[i])
        return det(de,v)+det(e,dv)-det(e,v)*dot(e,de)/(length*length)
    H=[];G=[];H7=[];G7=[]
    for i in range(5):
        j=(i+1)%5;a=(i+3)%5
        H.append(-dist(i,j,a,side)/side)
        G.append([dist(j,a,i,l),dist(a,i,j,l)])
        if i!=3:H7.append(-dist(5 if i==1 else i,j,a,side))
        for t in ([1,5] if 1 in (i,j,a) else [1]):
            p,r,s=[t if x==1 else x for x in [i,j,a]]
            G7.append([dist(r,s,p,l),dist(s,p,r,l)])
    def excess(i,t):
        j=(i+1)%5;L=(i+2)%5;R=(i+4)%5
        u,v=(L,t) if t==i else (t,R)
        e=sub(P[L],P[R]);w=sub(P[u],P[v])
        de=sub(V[L],V[R]);dw=sub(V[u],V[v])
        # d[(e.w)/(|e| sqrt(|e|^2-1))] at value one
        return (dot(e,dw)+dot(de,w))/(l*b)-dot(e,de)/(l*l)-dot(e,de)/(b*b)
    if unrestricted:
        def data(i,p):
            r=i if p!=i else (i+1)%5
            u=dist((i+2)%5,(i+4)%5,p,l)/l
            v=dist((i+2)%5,(i+4)%5,r,l)/l
            L=[-u,F(51,100)*(excess(i,p)-u)]
            R=[-v,F(51,100)*(excess(i,r)-v)]
            T=-(9*u+11*v)/20
            J=[2*H[i]-x for x in R]+[11*H[i]-10*T]
            return u,L,R,J,F(9,10)*H[i]-T
        clauses=list(G)
        for i in range(5):
            j=(i+2)%5
            u,L,R,J,g=data(i,(i+1)%5)
            v,_,_,K,h0=data(j,j)
            clauses.append([2*H[i]-x-y for x in L for y in R])
            z=c*(c-F(11,20)*k)
            clauses.append(J+K+[u+x+c*c*y for x in J for y in K]
                +[v+y+c*c*x for x in J for y in K]+[g+z*y for y in K]+[h0+z*x for x in J])
        return clauses
    def arc(i):
        p,r=(4,3) if i==3 else (0,1)
        U=dist((i+2)%5,(i+4)%5,p,l)/l
        W=dist((i+2)%5,(i+4)%5,r,l)/l
        g=excess(i,p);t=excess(i,r)
        L=[-U,g-U];R=[-W,t-W]
        T=-(9*U+11*W)/20
        J=[2*H[i]-z for z in R]+[11*H[i]-10*T]
        return L,R,T,J,U,W
    dy=z[8]-z[2]
    C=[z[2],z[2]-excess(3,3),z[2]-excess(3,4)]
    main7=[H7+[z[1]-z[7],-dy,x,z[6]+dy+x-z[2]] for x in C]
    main5=[]
    for i in [3,0]:
        j=3-i
        L,R,T,J,U,W=arc(i)
        l2,r2,t2,j2,u,w=arc(j)
        init=[H[1],H[2],H[4]]
        for p in [2*H[i]]+J:
            for a in l2:
                for b2 in r2:
                    main5.append(init+[p,2*H[j]-a-b2])
        for p in J:
            for y in j2:
                A=init+[-H[i],-H[j],-p,-y]
                for g in [y-a for a in l2]+[F(9,10)*H[j]-t2]:
                    for t in [F(0),F(11,20)]:
                        M=(U+p if t==0 else F(9,10)*H[i]-T)+c*(c-k*t)*y
                        main5.append(A+[g,M])
    return dict(zip([5,7],[(main5,G),(main7,G7)]))
columns=[col(i) for i in range(9)]
T=10**12
def rows(m):
    def scale(x):
        x=iv(x)*T
        y=round((x.a+x.b)/2)
        assert y-100<=x.a<=x.b<=y+100
        return y
    def trans(cols):return [[scale(x) for x in row] for row in zip(*cols)]
    blocks=[a[m] for a in columns[:7 if m==5 else 9]]
    choices=[trans(t) for t in zip(*(a[1] for a in blocks))]
    for t in zip(*(a[0] for a in blocks)):
        main=trans(t)
        for extra in product(*choices):yield main+list(extra)
for m in [5,7]:
    n=7 if m==5 else 9
    mx=err=0
    with Path(__file__).with_name(('weights.jsonl' if m==5 else 'cert7.jsonl')).open() as file:
        for count,M in enumerate(rows(m),1):
            assert len(M) in ([10,14] if m==5 else [16])
            if m==7: cost=[40]*16
            elif len(M)==10:cost=[20]*3+[3000,1300]+[16]*5
            else:cost=[20]*5+[8000,8000,1000 if ((count-1)//32 %70-16)%6>=4 else 8500,16000]+[16]*5
            cert=json.loads(next(file))
            assert len(cert)==n*2
            for i,y in enumerate(cert):
                assert len(y)==len(M) and all(type(v)==int and v>=0 for v in y)
                g=sum(y);mx=max(mx,sum(w*t for w,t in zip(cost,y)))
                residual=sum(abs(sum(a*v for a,v in zip(row,y))-
                    ((2*(i%2)-1)*T*10**10 if j==i//2 else 0)) for j,row in enumerate(zip(*M)))
                err=max(err,residual+100*n*g)
        assert not file.read().strip()
    assert count==(4480 if m==5 else 768)
    assert err*1000<T*10**10 and mx<10**10*(190000 if m==5 else 1600)
    print(f'PASS m={m} matrices={count} bounds={count*n*2} maxCost={mx}/10^10 maxError={err}/10^22')

# Proof tree for all five chains, with no assumptions on the five chord heights.
def allfive():
    def scale(x):
        x=iv(x)*T
        y=round((x.a+x.b)/2)
        assert y-100<=x.a<=x.b<=y+100
        return y
    C=[[[scale(v) for v in row] for row in zip(*cols)]
       for cols in zip(*(col(i,True) for i in range(7)))]
    assert list(map(len,C))==[2]*5+[4,30]*5
    cnt=leaves=0
    worst=F(100)
    with Path(__file__).with_name("all5.jsonl").open() as file:
        def node(A):
            nonlocal cnt,leaves,worst
            cnt+=1
            y=json.loads(next(file))
            if type(y)==int:
                assert 0<=y<len(C)
                for r in C[y]:node(A+[r])
                return
            assert type(y)==list and len(y)==len(A)
            assert all(type(v)==int and v>=0 for v in y) and sum(y)>0
            row=[sum(x*w for x,w in zip(u,y)) for u in zip(*A)]
            lb=s*row[j]-sum(abs(x) for g,x in enumerate(row) if g!=j)-700*sum(y)
            worst=min(worst,F(lb,T*sum(y)))
            assert 50000*lb>T*sum(y)
            leaves+=1
        for j in range(7):
            for s in (-1,1):
                for r in C[0]:node([r])
        assert not file.read().strip()
    print(f"PASS five chains unrestricted local nodes={cnt} leaves={leaves} minMargin={worst}")
allfive()

