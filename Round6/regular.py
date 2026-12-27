"""Positive control for the regular example. Inject read-only dumps into
inner.cpp for the one closed parameter cube containing that example.
Check the dumps with rational enclosures, not rounded input points."""
from pathlib import Path
from fractions import Fraction as F
import sys,subprocess
from itertools import product
if not __debug__:raise RuntimeError('no -O')
root=Path(__file__).parent.resolve()
work=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else (root/'recomputed')
work.mkdir(exist_ok=True)
def qcode(expr,source):
    assert source.count(expr)==1
    return source.index(expr)
def instrument():
    s=(root/'inner.cpp').read_text(encoding='utf-8-sig')
    s=s[:qcode('#include<omp.h>',s)]
    start=qcode('bool dfs(Poly p,Sites a,int dep,int changed){',s)
    s=s[:start]+r'''
void dumpP(const Poly& p){
 cout<<' '<<p.size();
 for(auto v:p)cout<<' '<<v.x<<' '<<v.y;
}
void snapshot(int dep,const Poly&p,const Sites&a){
 cout<<"frame "<<dep;
 dumpP(p);cout<<' '<<a.size();
 for(auto&r:a){
    cout<<' '<<r.n.x<<' '<<r.n.y<<' '<<r.b.l<<' '<<r.b.r<<' '<<r.b.b<<' '<<r.b.t;
    dumpP(r.w);
 }
 cout<<'\n';
}
'''+s[start:]
    for old,new in [
        (' if(changed>=2',' cout<<"start "<<dep<<"\\n";snapshot(dep,p,a);\n if(changed>=2'),
        (' if(abs(a[1].b.r-228344838)<13000&&enterLocal(p,a))return true;',
         ' snapshot(dep,p,a); if(abs(a[1].b.r-228344838)<13000&&enterLocal(p,a)){cout<<"accepted "<<dep<<"\\n";return true;}')]:
        assert s.count(old)==1
        s=s.replace(old,new)
    s+=r'''
int main(){
 int g=S>>18;
 eps=max(g/8,6);budget=360;depth=0;
 bool ok=solve(222993*g,-137818*g,262143*g,g);
 cout<<"done "<<ok<<" "<<nodes<<" "<<localhits<<endl;
 return ok?0:1;
}
'''
    (work/'positive.cpp').write_text(s,encoding='utf-8')
    subprocess.run(['g++','-std=c++20','-O3','-march=native','-DVALIDATE',
        '-fsanitize=signed-integer-overflow','-fsanitize-undefined-trap-on-error',
        'positive.cpp','-o','positive.exe'],cwd=work,check=True)
    return subprocess.check_output([str(work/'positive.exe')],cwd=work,text=True).splitlines()

# Each exact scalar is represented as A + B*d + C*q + D*k. Exact zero
# for a zero coefficient vector; otherwise certify the sign by enclosure.
s=1<<28
u=10**28;d=8506508083520399321815404971;k=6180339887498948482045868344
assert (k-1)**2+(k-1)*u<u*u<(k+1)**2+(k+1)*u
assert (d-1)**2*(2*u-k+1)<u**3<(d+1)**2*(2*u-k-1)
V=[((0,-s,0,0),(0,0,0,0)),((0,0,0,0),(0,0,0,-s)),((0,s,0,0),(0,0,0,0)),
   ((0,0,s,0),(s,0,0,0)),((0,0,-s,0),(s,0,0,0))]
def ge(i,a,b,c,j=None):
    # a*x_i + b*y_i + c >= a*x_j + b*y_j  (right side zero if omitted)
    r=[a*x+b*y for x,y in zip(*V[i])]
    r[0]+=c
    if j is not None:r=[t-a*x-b*y for t,x,y in zip(r,*V[j])]
    if not any(r):return True
    lo,hi=zip((u*u,u*u),((d-1)*u,(d+1)*u),((d-1)*(k-1),(d+1)*(k+1)),((k-1)*u,(k+1)*u))
    L=sum(min(x*p,x*q) for x,p,q in zip(r,lo,hi))
    H=sum(max(x*p,x*q) for x,p,q in zip(r,lo,hi))
    if L>=0:return True
    if H<0:return False
    raise ArithmeticError(('unresolved sign',r))
def inside(i,p):
    if not p:return False
    X,Y=zip(*p)
    if not (ge(i,1,0,-min(X)) and ge(i,-1,0,max(X)) and ge(i,0,1,-min(Y)) and ge(i,0,-1,max(Y))):return False
    return all(ge(i,y-t,r-x,x*t-y*r) for (x,y),(r,t) in zip(p,p[1:]+p[:1]))
def check(data):
    it=iter(data)
    def poly():return [(next(it),next(it)) for _ in range(next(it))]
    p=poly()
    allinside=all(inside(i,p) for i in range(5))
    sites=[]
    for k0 in range(next(it)):
        a,b,x,r,y,t=[next(it) for _ in range(6)]
        w=poly()
        options=set()
        for i in range(5):
            if k0<3 and i!=[0,2,4][k0]:continue
            if (all(ge(i,a,b,0,j) for j in range(5)) and ge(i,1,0,-x) and ge(i,-1,0,r)
                and ge(i,0,1,-y) and ge(i,0,-1,t) and inside(i,w)):
                options.add(i)
        sites.append(options)
    assert not list(it)
    return allinside,sites
# Verify the coordinates of the cube without using a floating point square root.
g=s>>18
assert ge(2,1,0,-222993*g) and ge(2,-1,0,222994*g)
assert ge(4,1,0,137818*g) and ge(4,-1,0,-137817*g)
assert ge(4,0,1,-262143*g) and ge(4,0,-1,262144*g)
stack=[];good=0
for line in instrument():
    typ,*a=line.split();a=list(map(int,a))
    if typ=='start':
        dep=a[0]
        stack=stack[:dep]
        assert dep==len(stack)
        stack.append([])
    elif typ=='frame':
        dep=a[0]
        assert dep+1==len(stack)
        stack[dep].append(check(a[1:]))
    elif typ=='accepted':
        dep=a[0];path=stack[:dep+1]
        # Every call on this path has both its start and post-update frame.
        ok=all(len(t)==2 for t in path)
        options=[set(range(5)) for _ in path[-1][-1][1]]
        for pair in path:
            for insideall,sites in pair:
                ok&=insideall
                for q,vals in enumerate(sites):options[q]&=vals
        if ok and all(options):
            good+=1
            print("PASS regular branch",dep,"splits; common records",[sorted(o) for o in options])
    else:
        assert typ=='done' and a==[1,47,2]
assert good>0

