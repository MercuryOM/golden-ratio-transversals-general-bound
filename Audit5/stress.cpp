// Auxiliary tests, not needed to accept the certificate. Compiled by check.py.
#define TEST_API
#include "cover.cpp"
#include "../Independent1/core.cpp" // replaced by check.py with isolated namespace
namespace test {
using audit::Marks;
using audit::wedge;
constexpr ll M=1000000000000LL, dx=850650808269LL,q=525731112066LL,h=999999999900LL,k0=618033988688LL;
struct F{ll x,y;};
const F good[]={{-dx,0},{dx,0},{-q,h},{q,h},{0,-k0}};
W score(P u,F v){return W(u.x)*v.x+W(u.y)*v.y;}
bool covers(R b,F p){return W(b.l)*M<=W(p.x)*S&&W(p.x)*S<=W(b.r)*M&&W(b.b)*M<=W(p.y)*S&&W(p.y)*S<=W(b.t)*M;}
int choose(P n){
 int j=0;
 for(int i=1;i<5;i++)if(score(n,good[i])>score(n,good[j]))j=i;
 return j;
}
bool matching(const Marks&a){
 for(int i=0;i<int(a.size());i++)if(!covers(a[i].box,good[i<3?i:choose(a[i].n)]))return false;
 return true;
}
bool inside(const Poly&v,W x,W y,ll den){
 if(v.empty())return false;
 R b=bbox(v);
 if(x<W(b.l)*den||x>W(b.r)*den||y<W(b.b)*den||y>W(b.t)*den)return false;
 for(int i=0;i<int(v.size());i++){
    P u=v[i],e=v[(i+1)%v.size()]-u;
    if(W(e.x)*(y-W(u.y)*den)<W(e.y)*(x-W(u.x)*den))return false;
 }
 return true;
}
void check(const Poly&p){
 for(auto q:good)if(!inside(p,W(q.x)*S,W(q.y)*S,M))abort();
}
int tracked=0,kept=0;
void run(){
 for(int l=5;l<=27;l++){
   int g=S>>l;
   auto base=[&](ll x){W t=W(x)*S,den=W(g)*M;return int(t/den-(t%den<0))*g;};
   audit::limit=l<7?18:(l<9?48:(l<20?110:200));audit::eps=max(3,g/4);
   audit::countn=audit::local=kept=0;
   bool result=audit::entry(base(dx),base(-q),base(h),g);
   if(result&&!kept)abort();
   if(result){cout<<"PASS rational trajectory through level "<<l<<", consistent calls "<<tracked<<", local "<<kept<<endl;return;}
 }
 abort();
}
void adversary(){
 mt19937 rng(573952);
 int n=0,reduced=0;
 for(int t=0;t<12000;t++){
    int d=S/64;
    P a{-S*3/4,0},b{S*3/4,0};
    auto poly=[&](P p){Poly v{p};for(int i=0;i<t%5;i++)v.push_back({p.x+int(rng()%(d*2))-d,p.y+int(rng()%(2*d))-d});return hull(move(v));};
    auto u=poly(a),v=poly(b);
    // Include points, segments, tangency and vertices in opposite forbidden sets.
    Poly p;
    for(int i=0;i<=t%10;i++)p.push_back({int(rng()%(2*S))-S,int(rng()%(2*S))-S});
    if(t%4==0)p={{0,-S-d},{0,S+d}};
    else if(t%4==1)p.insert(p.end(),{{0,S},{0,-S},{S/2,S+d},{-S/2,S+d}});
    p=hull(move(p));auto r=p;wedge(r,u,v);
    independent::V z,aa,bb;
    for(P x:p)z.push_back({x.x/1024,x.y/1024});
    for(P x:u)aa.push_back({x.x/1024,x.y/1024});
    for(P x:v)bb.push_back({x.x/1024,x.y/1024});
    independent::hull(z);independent::hull(aa);independent::hull(bb);
    auto zz=z;independent::wedge(zz,aa,bb);
    Poly old;for(auto x:zz)old.push_back({x.x,x.y});
    auto trial=[&](P x,P y,Poly region,P A,P B,ll unit){
       for(int i=0;i<=12;i++){
          ll xx=ll(i)*x.x+ll(12-i)*y.x,yy=ll(i)*x.y+ll(12-i)*y.y;
          ll h=xx-12LL*A.x,k=yy-12LL*A.y,m=xx-12LL*B.x,l=yy-12LL*B.y;
          W area=W(B.x-A.x)*k-W(B.y-A.y)*h;
          // Normalize before squaring to avoid overflow on the larger grid.
          if(area<0)area=-area;
          W w=max({W(h)*h+W(k)*k,W(m)*m+W(l)*l,W(144)*norm(B-A)});
          W a=area/unit,b=area%unit;
          W f=2*a*b*unit+b*b;
          if(a*a+f/sq(unit)<w||(a*a+f/sq(unit)==w&&f%sq(unit)==0)){
             if(!inside(region,xx,yy,12))abort();
             n++;
          }
       }
    };
    for(int i=0;i<int(p.size());i++)trial(p[i],p[(i+1)%p.size()],r,a,b,S);
    for(int i=0;i<int(z.size());i++){auto x=z[i],y=z[(i+1)%z.size()];trial({x.x,x.y},{y.x,y.y},old,{a.x/1024,0},{b.x/1024,0},S/1024);}
    if(r.size()!=p.size()||zz.size()!=z.size())reduced++;
 }
 // A negative nonintegral boundary intersection at x=-3/2.
 Poly g{{-4,0},{0,0}};clip(g,Line{-2,0,-3});
 if(!inside(g,-3,0,2))abort();
 cout<<"PASS 12000 degenerate and random trials; retained "<<n<<" feasible sample occurrences; size changes "<<reduced<<endl;
}
}
int main(){test::adversary();test::run();}

