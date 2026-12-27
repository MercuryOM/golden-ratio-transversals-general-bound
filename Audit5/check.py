"""Check constants, both local trees, and instrument the final cover on a true input."""
import sys,subprocess as sp,os,hashlib
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product
if not __debug__:raise RuntimeError("assertions required")
root=Path(__file__).resolve().parent
os.chdir(root)
S=2**29;T=868675383
assert (2*T-S)**2<5*S*S<(2*T+2-S)**2
assert (4*25-32)**2<5*32**2<(4*42-3*32)**2
kl=F(6180339887498948,10**16);ku=kl+F(2,10**16)
dl=F(8506508083520398,10**16);du=dl+F(3,10**16)
assert kl**2+kl<1<ku**2+ku and 5*dl**2<3+kl<3+ku<5*du**2
for n,l,h in [(456689675,dl,du),(282249741,dl*kl,du*ku),(331804471,kl,ku)]:
    assert n<l*S<h*S<n+1
assert 533*10**6<S
# Local geometry constants. Lower bounds for mixed heights by squared rational comparisons.
k=ku;c=(1+kl)/2
for t,u in product([0,F(11,20)],repeat=2):
    area=1-k*k*t*u
    den=(1+k*u)**2+(1+k*t)**2-2*c*(1+kl*u)*(1+kl*t)
    assert area**2>F('1.06')**2*den
    assert (2*dl)**2*((1+kl*u)**2+(1+kl*t)**2-(1+ku)*(1+k*u)*(1+k*t))>1
    assert (2*dl)**2*(1-u+kl*kl*u*u)>1
    if u:assert area**2>F('1.17')**2*(1-u+k*k*u*u)
assert F('8.52')*F('8.76')/F('1.05')+8<82
assert F('4.40')+(F('.59')+F('1.39')*F('.811'))*F('2.53')<F('8.76')
assert F('1.71')*3/F('1.37')**3<F('2.1')
assert 9/F('1.37')**3+3*(F('1.71')*3)**2/F('1.37')**5<21
assert (F('7.62')**2*(1+1/(4*dl)))/(2*dl)+2*F('4.78')*F('1.8')<75
assert (1+ku)*F('1.8')**2/2+F('2.829')*F('1.8')<8
assert F('0.772')/(F('0.772')+F('0.748'))<F('0.51')
print('PASS geometry cutoffs and mixed heights')
M=10**12;d,q,h,k=850650808269,525731112066,999999999900,618033988688
X=[(-d,0),(d,0),(-q,h),(q,h),(0,-k)]
def d2(a,b):return sum((x-y)**2 for x,y in zip(a,b))
def det(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
assert max(d2(a,b)for a,b in combinations(X,2))==4*d*d
assert max(abs(x)+2*abs(y)for x,y in X)==q+2*h
for a,b,c in combinations(X,3):
    assert det(a,b,c)**2<M*M*max(d2(a,b),d2(a,c),d2(b,c))
width=[]
for a,b in combinations(X,2):
    z=[det(a,b,c)for c in X]
    width.append(F((max(z)-min(z))**2,M*M*d2(a,b)))
assert F(T,S)**2<min(width)<(1+kl)**2
print('PASS strict control width squared',min(width),flush=True)
if '--proof' in sys.argv:
    sp.run([sys.executable,'-B','local.py'],check=True)
    sys.exit()
sp.run([sys.executable,'-B','local.py','--old'],check=True)
def read(s):return Path(s).read_text(encoding='utf-8-sig')
s=read('cover.cpp')
pre,rest=s.split('bool fast(');fn,post=rest.split('bool entry(')
pre+='''}
namespace test{bool matching(const audit::Marks&);void check(const Poly&);extern int tracked,kept;}
namespace audit {
'''
fn=fn.replace(' if(++countn',' bool follow=test::matching(a);if(follow){test::tracked++;test::check(p);}\n if(++countn')
# Instrument direct impossibility exits, while leaving install's success returns alone.
fn,tail=fn.split(' if(last<0)')
tail=tail.replace('return true;', 'return reject();').replace('local++;return reject();','local++;if(follow)test::kept++;return true;')
tail=tail.replace(' if(local5(a))',' if(follow){test::check(p);if(!test::matching(a))abort();}\n if(local5(a))')
tail=tail.replace(' auto b=a[idx].box;',' if(follow&&!test::matching(a))abort();\n auto b=a[idx].box;')
s=pre+'bool fast('+fn+' auto reject=[&](){if(follow)abort();return true;};\n if(last<0)'+tail+'bool entry('+post
stress=read('stress.cpp').replace('#include "cover.cpp"',s).replace('#include "../Independent1/core.cpp"', '''namespace independent {
#define main unused_main
#include "../Independent1/core.cpp"
#undef main
}''')
Path('instrumented.inc').write_text(stress,encoding='utf-8')
os.environ.update(TMP=str(root),TEMP=str(root))
sp.run(['g++','-O2','-std=c++20','-fsanitize=signed-integer-overflow','-fsanitize-undefined-trap-on-error','-x','c++','instrumented.inc','-o','guard.exe'],check=True)
sp.run([root/'guard.exe'],check=True)
print('PASS stress suite')

