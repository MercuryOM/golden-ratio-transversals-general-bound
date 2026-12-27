"""Exact independent rows. Scale x by d and compute with Q[k] only.
For each certificate use the indicated tree ordering; no LP or source imports."""
from pathlib import Path
import json
from fractions import Fraction as F
from itertools import product
if not __debug__:raise RuntimeError("keep assertions on")
ROOT=Path(__file__).resolve().parent
class Q:
    def __init__(self,a,b=0):self.a,self.b=F(a),F(b)
    def __add__(s,t):
        t=coerce(t);return Q(s.a+t.a,s.b+t.b)
    __radd__=__add__
    def __neg__(s):return Q(-s.a,-s.b)
    def __sub__(s,t):return s+-coerce(t)
    def __rsub__(s,t):return -s+t
    def __mul__(s,t):
        t=coerce(t)
        return Q(s.a*t.a+s.b*t.b,s.a*t.b+s.b*t.a-s.b*t.b)
    __rmul__=__mul__
    def enc(s,with_d=False):
        a,b=sorted((s.a+s.b*kl,s.a+s.b*ku))
        if with_d:a,b=min(a*dl,a*du),max(b*dl,b*du)
        v=(a+b)*scale//2
        assert v-2<=a*scale<=b*scale<=v+2
        return v
def coerce(t):return t if isinstance(t,Q) else Q(t)
scale=10**18
kl=F('0.6180339887498948482045868343656381177203');ku=kl+F(1,10**40)
dl=F('0.8506508083520399321815404970630110722404');du=dl+F(1,10**40)
assert kl**2+kl<1<ku**2+ku and 5*dl**2<3+kl<3+ku<5*du**2
k=Q(0,1);d2=(3+k)*F(1,5);c=(1+k)*F(1,2);beta=F(11,20)
P=[(-1,0),(0,-k),(1,0),(k,1),(-k,1)]
def sub(u,v):return (u[0]-v[0],u[1]-v[1])
def dot(u,v):return d2*u[0]*v[0]+u[1]*v[1]
def det(u,v):return u[0]*v[1]-u[1]*v[0]
def vec(X,i,j):return sub(X[j%5],X[i%5])
def one(col):
    z=[int(j==col)for j in range(7)]
    V=[(-z[0],0),(z[1],z[2]),(z[0],0),(z[3],z[4]),(z[5],z[6])]
    def ht(i,j,t):
        # signed height derivative as derivative of det/length
        e=vec(P,i,j);v=vec(P,i,t);de=vec(V,i,j);dv=vec(V,i,t)
        side=(j-i)%5 in (1,4)
        inv=(1+k if side else Q(1))*F(1,2) # d/length
        return inv*(det(de,v)+det(e,dv)-det(e,v)*dot(e,de)*(2-k)*inv*inv)
    rows=[[2*ht(i+1,i+3,i),2*ht(i+3,i,i+1)]for i in range(5)] # still multiply by d
    bounds=[[]for _ in range(6)]
    def chart(i,rev):
        l=i+2;b=i+4;o=i+3;s=i+1;t=i
        E,Y,C=[ht(l,b,j)for j in (s,t,o)]
        H=C-(E+Y)*F(1,2)
        assert (H+ht(i,i+1,o)).a==(H+ht(i,i+1,o)).b==0
        # Derivative (horizontal projection)/sqrt(length^2-1) where value is one.
        e=vec(P,l,b);de=vec(V,l,b)
        def proj(i,j):
            de2=dot(e,de)
            return (dot(de,vec(P,i,j))+dot(e,vec(V,i,j)))*k*(2-k)*F(1,2)-de2*(2-k)*(F(1,4)+k*k)
        f=proj(s,b);g=proj(l,t)
        # horizontal shift x_C-x_mid, expressed in units d (one more factor d)
        u=dot(e,vec(V,s,o))+dot(e,vec(V,t,o))+dot(de,vec(P,s,o))+dot(de,vec(P,t,o))
        xi=u*(2-k)*F(1,4)
        if rev:E,Y,f,g=Y,E,g,f
        L=[-E,(f-E)*F(51,100)];R=[-Y,(g-Y)*F(51,100)]
        B=-(1-beta)*E-beta*Y
        J=[2*H-r for r in R]+[11*H-10*B]
        for a,b in zip(bounds,[[H],L+R,[L[0]-L[1],R[0]-R[1]],[B],[xi],[C]]):a.extend(b)
        return E,H,L,R,J,F(9,10)*H-B
    for i in range(5):
        u,h,L,R,U,Z=chart(i,False)
        v,_,_,_,W,T=chart(i+2,True)
        rows.append([2*h-a-b for a,b in product(L,R)])
        rows.append(U+W+[u+a+c*c*b for a,b in product(U,W)]+[v+b+c*c*a for a,b in product(U,W)]+
                    [Z+c*(c-k*beta)*b for b in W]+[T+c*(c-k*beta)*a for a in U])
    # Convert input x columns from units d to actual units. 1/d=(2-k)d.
    def enc(v,mul_d):
        x=col in (0,1,3,5)
        if x and not mul_d:v=v*(2-k)
        return coerce(v).enc(x!=mul_d)
    return ([[enc(v,i<5) for v in r]for i,r in enumerate(rows)],[[enc(v,i==4)for v in r]for i,r in enumerate(bounds)])
M,U=zip(*(one(j)for j in range(7)))
groups=[list(zip(*m,strict=True))for m in zip(*M,strict=True)]
lengths=list(map(len,groups));assert lengths==[2]*5+[4,30]*5
sup=[max(sum(abs(v)+2 for v in row) for row in zip(*m,strict=True))for m in zip(*U,strict=True)]
assert all(1000*a<b*scale for a,b in zip(sup,[2390,2521,1721,2382,4388,2390]))
print('derivative bounds x 10^18',sup)
J=[200,200,1102]
def costs():
    mixed=J+J+[95+a+(2*b+2)//3 for a,b in product(J,J)]+[95+b+(2*a+2)//3 for a,b in product(J,J)]
    mixed+=[177+(2*j+4)//5 for j in J]*2
    return [[16,16]for _ in range(5)]+[[236]*4,mixed]*5
def tree(name,flat,expect):
    lines=iter((ROOT/name).read_text(encoding='utf8').splitlines())
    C=([[1]*n for n in lengths] if flat else costs())
    sol=F(1);count=leaves=0
    def visit(path):
        nonlocal count,leaves,sol
        t=json.loads(next(lines));count+=1
        if type(t)==int:
            assert 0<=t<len(groups)
            for r,price in zip(groups[t],C[t],strict=True):visit(path+[(r,price)])
            return
        assert type(t)==list and all(type(y)==int and y>=0 for y in t) and sum(t)>0
        total=[0]*7;price=0
        for y,(r,q) in zip(t,path,strict=True):
            for j in range(7):total[j]+=y*r[j]
            price+=y*q
        bound=sg*total[axis]-sum(abs(v)for j,v in enumerate(total)if j!=axis)-14*sum(t)
        assert bound*(50000 if flat else 10000)>scale*price
        sol=min(sol,F(bound,scale*price));leaves+=1
    for axis,sg in product(range(7),(-1,1)):
        for r,p in zip(groups[0],C[0],strict=True):visit([(r,p)])
    assert list(lines)==[] and (count,leaves)==expect
    print('PASS',name,'records',count,'leaves',leaves,'min certified ratio',sol,float(sol))
tree('pentagon.jsonl',False,(21286,15334))
if __name__=='__main__' and '--old' in __import__('sys').argv:tree('../Independent1/all5.jsonl',True,(11708,7785))
