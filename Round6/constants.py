"""Exact auxiliary comparisons for the proof. Importing local replays its tree."""
from local import I,F,iv,sub,dot,det,absmax,P,k,c,q,d,b,l,side,scale,T
from itertools import product
def greater(x,y):
    assert iv(x).a>iv(y).b, (iv(x).a,iv(y).b)
def less(x,y):greater(y,x)

# Diameter cutoff and grids
phi=1+k
less(4,phi*F('1.573')**2)
less(k+k*k*F('1.573')**2,F('1.251')**2)
greater(phi*phi*F('1.33')**2,(F('1.33')+F('.573'))**2+1)
greater(phi*phi*F('1.33')**2,F('.573')**2+4)
less(F('2.581'),phi*phi)
less(25,phi*16);less(phi*phi*16,42)
assert 18496==32*sum(i+1 for i in range(25,42))

# Passage from the two auxiliary directions to actual chord normals
r=F('.0000288')
less(F(7702,scale),r)
greater(F(1,8192)-F(5,scale),F('.00011')*(1+F(5,scale)))
less(iv(2*r)/(l-2*r),F('.000039'))
less(2*r+F('1.14')*iv(2*r)/(l-2*r),F('0.0001'))
less(q*q+1,F('1.14')**2)
assert 33000*7700<320000000

# Bounds in the five moving charts, including the interpolation errors
eps=F('0.0001');e=7*eps
less(F('2.829')**2,9);greater(F('2.829')**2,8)
greater(l-3*eps,F('1.70'));less(l+3*eps,F('1.71'))
greater((l-3*eps)*(l-3*eps)-1,F('1.37')**2)
less((l+3*eps)*(l+3*eps)-1,F('1.378')**2)
greater(side-e,F('1.05'))
less((side+e)*(1+e)/(b-e)+e,F('.77'))
greater((side-e)/F('1.378')-e,F('.75'))
less((d-q+e)/F('1.37'),F('.3'))
less(F('3')/F('1.70'),F('1.8'))
less(3*F('1.8')*3/F('1.70'),11)
less(F('1.71')*3/F('1.37')**3,F('2.1'))
less(9/F('1.37')**3+3*(F('1.71')*3)**2/F('1.37')**5,21)
less(F('1.8')*F('1.71')+3,F('6.1'))
less(11*F('1.71')+2*F('1.8')*3,30)
less(30/F('1.37')+2*F('6.1')*F('2.1')+F('1.71')*21,100)
less(3*F('1.8')+phi*11/2,15)
less((d+e)/(k-e),F('1.39'))
less(F('.58779')+F('3.6')*eps,F('.59'))
less(c+F('3.6')*eps,F('.811'))
less(F('4.40')+(F('.59')+F('1.39')*F('.811'))*F('2.53'),F('8.76'))
less(phi*F('1.8')**2/2+F('2.829')*F('1.8'),8)
less(8+F('8.52')*F('8.76')/F('1.05'),82)
less((F('7.62')**2+F('7.62')**2/F('3.4'))/F('1.7')+2*F('4.78')*F('1.8'),75)

# Mixed ideal triangles, computed directly in the reference chart.
beta=F(11,20)
def lerp(a,b,t): return tuple(x+(y-x)*t for x,y in zip(a,b))
def high(a,b,z,target):
    e=sub(b,a);u=sub(z,a);A=det(e,u)
    greater(A*A,dot(e,e)*F(target)**2)
for t,u in product([F(0),beta],repeat=2):
    a=P[2]
    p=lerp(P[4],P[3],t)
    v=lerp(P[0],P[1],u)
    for x,y in [(a,p),(a,v),(p,v)]:
        l2=dot(sub(x,y),sub(x,y));greater(l2,1);less(l2,4)
    greater(det(sub(p,a),sub(v,a)),0)
    high(p,v,a,'1.06')
    if u: high(v,a,p,'1.17')
    if t: high(a,p,v,'1.17')
less(c*c,F(2,3));less(c*(c-k*beta),F(2,5))
print('PASS diameter, grid, angular, error and corner comparisons')

