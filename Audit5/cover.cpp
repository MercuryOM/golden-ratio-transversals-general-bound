// Audit5. GCC C++20. Compile with signed-overflow traps and no fast-math.
// Geometry is continuous in an integer grid. All closed polygons are outer bounds.
#define VALIDATE
#include<bits/stdc++.h>
using namespace std;
using ll=long long;
using W=__int128;
constexpr int S=1<<29;
struct P{int x,y;P operator-(P b)const{return{x-b.x,y-b.y};}};
ll sq(ll x){return x*x;}
ll dot(P a,P b){return ll(a.x)*b.x+ll(a.y)*b.y;}
ll det(P a,P b){return ll(a.x)*b.y-ll(a.y)*b.x;}
ll norm(P a){return dot(a,a);}
struct R{
 int l,r,b,t;
 P pt(int i) const{return {i&1?r:l,i&2?t:b};}
 int w()const{return max(r-l,t-b);}
 bool bad()const{return r<l||t<b;}
 ll hi(P n)const{return dot(n,{n.x>=0?r:l,n.y>=0?t:b});}
 void add(R a){l=min(l,a.l);r=max(r,a.r);b=min(b,a.b);t=max(t,a.t);}
 void clip(R a){l=max(l,a.l);r=min(r,a.r);b=max(b,a.b);t=min(t,a.t);}
};
const R nil{3*S,-3*S,3*S,-3*S};
using V=vector<R>;
ll mind(R a,R b){return sq(max({0,a.l-b.r,b.l-a.r}))+sq(max({0,a.b-b.t,b.b-a.t}));}
ll maxd(R a,R b){return max(sq(a.l-b.r),sq(a.r-b.l))+max(sq(a.b-b.t),sq(a.t-b.b));}
int sign(P a,P b,P c){
 P u=a-c,v=b-c;
 ll z=det(u,v);
 if(abs(z)<=S*1LL*S)return 0;
 return W(z)*z>W(S)*S*max({norm(u),norm(v),norm(a-b)})?(z>0?1:-1):0;
}
bool forbid(R a,R b,R c){
 if(maxd(a,b)<=sq(S)||maxd(b,c)<=sq(S)||maxd(a,c)<=sq(S))return false;
 int t=sign(a.pt(0),b.pt(0),c.pt(0));if(!t)return false;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int h=0;h<4;h++)
 if(sign(a.pt(i),b.pt(j),c.pt(h))!=t)return false;
 return true;
}
bool ok(const V& A,R x,int k){
 ll D=sq(2*A[1].r);
 for(int i=0;i<k;i++){
 if(mind(A[i],x)>D)return false;
 if(maxd(A[i],x)<=sq(S))continue;
 for(int j=0;j<i;j++)if(forbid(A[i],A[j],x))return false;
 }
 return true;
}

pair<R,R> cut(R x,int d){
 R a=x,b=x;
 if(!d)a.r=b.l=(x.l+x.r)/2;else a.t=b.b=(x.b+x.t)/2;
 return {a,b};
}


constexpr int target=868675383; // floor(phi*S)
thread_local int D;
ll rt(ll x){
 if(x<=0)return 0;
 ll d=sqrt(double(x));while(d*d>x)d--;while(sq(d+1)<=x)d++;
 if(d<0||sq(d)>x||sq(d+1)<=x)abort();
 return d;
}
ll need(P n){ // conservative lower bound
 ll d=(ll)(sqrt(double(norm(n)))*target);
 while(W(d)*d>W(target)*target*norm(n))--d;
 if(d<0||W(d)*d>W(target)*target*norm(n))abort();
 return d;
}
P neg(P a){return {-a.x,-a.y};}
P rot(P a){return {-a.y,a.x};}
P mid(R a){return {(a.l+a.r)/2,(a.b+a.t)/2};}
using Poly=vector<P>;

R bbox(const Poly& p){
 R b=nil;for(auto a:p)b.add({a.x,a.x,a.y,a.y});return b;
}
// Optional certificate check on every computed hull.
#ifdef VALIDATE
void enclose(const Poly& p,const Poly& q){
 if(q.size()<2)abort();
 if(q.size()==2){
    for(P v:p)if(det(q[1]-q[0],v-q[0])||dot(v-q[0],v-q[1])>0)abort();
    return;
 }
 for(size_t i=0;i<q.size();++i){
    P x=q[i],y=q[(i+1)%q.size()];
    if(det(y-x,q[(i+2)%q.size()]-x)<=0)abort();
    for(P v:p)if(det(y-x,v-x)<0)abort();
 }
}
#endif
Poly hull(Poly p){
 for(auto z:p)if(10LL*abs(z.x)>14LL*S||10LL*abs(z.y)>11LL*S)abort();
 sort(p.begin(),p.end(),[](P a,P b){return a.x==b.x?a.y<b.y:a.x<b.x;});
 p.erase(unique(p.begin(),p.end(),[](P a,P b){return a.x==b.x&&a.y==b.y;}),p.end());
 if(p.size()<=2)return p;
 Poly q;q.reserve(p.size()+2);
 for(int i=0;i<2;i++){
   size_t w=q.size();
   for(P v:p){
      while(q.size()>w+1&&det(q.back()-q[q.size()-2],v-q.back())<=0)q.pop_back();
      q.push_back(v);
   }
   q.pop_back();
   reverse(p.begin(),p.end());
 }
#ifdef VALIDATE
 enclose(p,q);
#endif
 return q;
}

struct Line{
 ll x,y; W c;
 W eval(P p)const{return W(x)*p.x+W(y)*p.y+c;}
};
Line cutplane(P n,ll cap){return {n.x,n.y,-cap};}
void crosspt(Poly &a,P u,P v,W d,W e){
 // d>0 e<0
 auto val=[&](int x,int y){W t=W(y)*d-W(x)*e;W z=d-e;return int(t/z-(t%z<0));};
 int x=val(u.x,v.x),y=val(u.y,v.y);
#ifdef VALIDATE
 // Verify directly that the exact intersection is in this closed cell.
 if(d<=0||e>=0)abort();
 auto check=[&](int m,int a,int b){
    if(W(a-m)*(-e)+W(b-m)*d<0 || W(a-m-1)*(-e)+W(b-m-1)*d>0)abort();
 };
 check(x,u.x,v.x);check(y,u.y,v.y);
#endif
 for(int i:{x,x+1})for(int j:{y,y+1}){
    if(W(100)*norm({i,j})>W(289)*sq(S))abort();
    a.push_back({i,j});
 }
}
// cut at <=0 with outward rounding. 
void clip(Poly& a,Line l){
 W high=-(W(1)<<120),low=-high;
 for(auto x:a){W z=l.eval(x);high=max(high,z);low=min(low,z);}
 if(high<=0)return;
 if(low>0){a.clear();return;}
 Poly b;P u=a.back();W f=l.eval(u);
 for(P v:a){
    W g=l.eval(v);
    if(f>0&&g<0)crosspt(b,u,v,f,g);
    if(g>0&&f<0)crosspt(b,v,u,g,f);
    if(g<=0)b.push_back(v);
    f=g;u=v;
 }
 a=hull(move(b));
}
ll hi(const Poly&q,P n){if(q.empty())abort();ll z=LLONG_MIN;for(P a:q)z=max(z,dot(a,n));return z;}

// Original bounding-box primitives and hull adapted from Round5/refine.cpp.
// Wedge removes only initial boundary pieces proved forbidden for ALL pairs.

#include <omp.h>
namespace audit {
using Cell=array<int,3>;
struct Mark{R box;P n;};
using Marks=vector<Mark>;
thread_local int limit,stopped,maxlevel;
thread_local ll countn,local,fail;
thread_local int eps;
Poly rect(R a){return hull({a.pt(0),a.pt(1),a.pt(2),a.pt(3)});}
vector<Line> planes(const Poly&a,const Poly&b,int f){
 vector<Line> out;out.reserve(3*a.size()*b.size());
 for(P l:a)for(P r:b){
   P v=r-l;
   ll d=rt(norm(v))+1,u=rt(norm(v)-sq(S));
   if(!u)return {};
   P n=f>0?rot(v):neg(rot(v));
   out.push_back({n.x,n.y,-dot(n,l)-d*S});
   for(int s:{1,-1}){
      ll x=u*n.x-ll(s)*S*v.x,y=u*n.y-ll(s)*S*v.y;
      P p=s>0?l:r;
      out.push_back({x,y,-W(x)*p.x-W(y)*p.y});
   }
 }
 return out;
}
// Direct, exact comparison, independent of the cone inequalities.
// Test p=((Q-t)u+t*v)/Q against ALL vertex pairs.  Divide d^2 by S^2
// with remainder so the squared 90-bit determinant need never be stored.
void certify(const Poly& a,const Poly& b,int f,P u,P v,ll t,ll Q){
 if(Q<1||Q>S||t<0||t>Q)abort();
 ll x=ll(u.x)*(Q-t)+ll(v.x)*t,y=ll(u.y)*(Q-t)+ll(v.y)*t;
 for(P i:a)for(P j:b){
    ll h=x-Q*i.x,k=y-Q*i.y,r=x-Q*j.x,s=y-Q*j.y;
    P e=j-i;
    W d=f*(W(e.x)*k-W(e.y)*h);
    if(d<=0)abort();
    W m=d/S,n=d%S;
    if(m>LLONG_MAX)abort();
    W low=2*m*n*S+n*n;
    W base=max({W(norm(e))*Q*Q,W(h)*h+W(k)*k,W(r)*r+W(s)*s});
    W top=m*m+low/sq(S);
    if(top<base||(top==base&&low%sq(S)==0))abort();
 }
}
void wedge(Poly& p,const Poly&a,const Poly&b){
 if(a.empty()||b.empty())abort();
 if(p.empty()||norm(a[0]-b[0])<=sq(S))return;
 P x=a[0],y=b[0];
 for(int f:{1,-1}){
    if(!any_of(p.begin(),p.end(),[&](P q){return sign(x,y,q)==f;}))continue;
    auto lines=planes(a,b,f);if(lines.empty())return;
    vector<char> bad;int cnt=0;
    for(P q:p){
       bool z=sign(x,y,q)==f;
       if(z) for(auto l:lines) if(l.eval(q)<=0){z=false;break;}
       if(z)certify(a,b,f,q,q,0,1);
       bad.push_back(z);cnt+=z;
    }
    if(!cnt)continue;
    Poly r;
    for(int j=0,i=int(p.size())-1;j<int(p.size());i=j++){
       if(!bad[j])r.push_back(p[j]);
       if(bad[j]==bad[i])continue;
       P u=p[bad[i]?i:j],v=p[bad[i]?j:i];
       // Delete only the initial segment certified inside every open halfplane.
       constexpr ll Q=1LL<<29;
       ll t=Q;
       for(auto l:lines){
          W h=l.eval(v);
          if(h>0)continue;
          W g=l.eval(u);
          if(g*Q>t*(g-h))continue;
          t=(g*Q-1)/(g-h);
       }
#ifdef VALIDATE
       if(t<0||t>Q)abort();
       for(auto l:lines)if(l.eval(u)*(Q-t)+l.eval(v)*t<=0)abort();
#endif
       certify(a,b,f,u,v,t,Q);
       if(t<=0||t>=Q)r.push_back(u);
       else crosspt(r,u,v,t,t-Q);
    }
    p=hull(move(r));
 }
}
constexpr R all{-3*S,3*S,-3*S,3*S};
constexpr int rad=532;
constexpr P ctr[]={{-456689675,0},{456689675,0},{-282249741,S},{282249741,S},{0,-331804471}};
bool local5(const Marks&a){
 if(a.size()<5)return false;
 for(int i=0;i<5;i++){
    R t{ctr[i].x,ctr[i].x,ctr[i].y,ctr[i].y};
    if(maxd(a[i].box,t)>sq(rad))return false;
 }
 return true;
}
// true: impossible OR near five ideal vertices. false: subdivide the parameters.
bool fast(Poly p,Marks a,int last,int lev){
 if(++countn>limit||lev>150||a.size()>16){++stopped;return false;}
 maxlevel=max(maxlevel,lev);
 int k=a.size();
 for(const Mark&t:a)if(t.box.bad()||!norm(t.n))abort();
 vector<Poly> w;w.reserve(k);for(auto &t:a)w.push_back(rect(t.box));
 auto low=[&](P n){ll m=need(n)-hi(p,neg(n));for(auto [b,u]:a)m=max(m,-b.hi(neg(n)));return m;};
 // z=-1 means a new support. Existing z can also retain a polygon w[z].
 auto restrict_box=[&](R b,P n,ll m,int z){
    Poly q=p;
    clip(q,cutplane(neg(n),-m));
    if(b.l!=-3*S){
       for(Line l:{Line{-1,0,b.l},Line{1,0,-b.r},Line{0,-1,b.b},Line{0,1,-b.t}})clip(q,l);
    }
    for(int i=0;i<k&&!q.empty();i++)if(i!=z){
       R r=a[i].box;
       for(int j=0;j<i;j++)if(j!=z && (i+j!=1))wedge(q,w[i],w[j]);
       for(int j=0;j<2;j++){
          P v{};ll best=sq(D+4);
          for(P t:q){
             P u=t-P{clamp(t.x,r.l,r.r),clamp(t.y,r.b,r.t)};
             if(norm(u)>best)best=norm(u),v=u;
          }
          if(!norm(v))break;
          clip(q,cutplane(v,hi(w[i],v)+D*(rt(best)+1)));
       }
    }
    R r=bbox(q);r.clip(b);
    if(z>=0&&!r.bad())w[z]=q.size()>20?rect(r):move(q);
    return r;
 };
 // Apply witness i to the global polygon. All q and p cuts are outer bounds.
 auto install=[&](int i){
    auto [b,n]=a[i];
    if(i==2){ll v=hi(w[i],n);for(int x:{-1,1})for(int y:{-2,2})clip(p,cutplane({x,y},v));}
    else if(i>=2)clip(p,cutplane(n,hi(w[i],n)));
    if(p.size()<3)return false;
    for(int j=0;j<k;j++)if(i!=j){
       if(mind(b,a[j].box)>sq(D))return false;
       if(i+j!=1)wedge(p,w[i],w[j]);
       if(p.size()<3)return false;
    }
    for(int t=0;t<5;++t){
      P z{};ll best=sq(D+4);
      for(P v:p){
        P u=v-P{clamp(v.x,b.l,b.r),clamp(v.y,b.b,b.t)};
        if(norm(u)>best)best=norm(u),z=u;
      }
      if(!norm(z))break;
      clip(p,cutplane(z,hi(w[i],z)+D*(rt(best)+1)));
      if(p.size()<3)return false;
    }
    return true;
 };
 if(last<0){
    if(!install(0)||!install(1)||!install(2))return true;
 }else if(!install(last))return true;
 for(int iter=0;iter<2;iter++){
   bool moved=false;
   for(int i=2;i<k;i++){
      auto [b,n]=a[i];ll m=low(n);
      if(m>b.hi(n))return true;
      R r=restrict_box(b,n,m,i);
      if(r.bad())return true;
      a[i].box=r;
      if(r.w()+max(2,b.w()/6)<b.w()||hi(w[i],n)+8*rt(norm(n))<b.hi(n)){
          if(!install(i))return true;
          moved=true;
      }
   }
   for(int i=2;i<k;i++)for(int j=0;j<i;j++){
       wedge(p,w[i],w[j]);if(p.size()<3)return true;
   }
   if(!moved&&k<5)break;
 }
 if(local5(a)){local++;return true;}
 P pick{};double best=1e40;
 for(int i=0;i<int(p.size());i++){
   P m=rot(p[(i+1)%p.size()]-p[i]);
   ll want=need(m),x=hi(p,m),y=hi(p,neg(m));
   if(x+y<=want)return true;
   for(P n:{m,neg(m)}){
     ll h=want-hi(p,neg(n));
     if(any_of(a.begin(),a.end(),[&](Mark t){return t.box.hi(n)>h;}))continue;
     double d=double(x+y-want)/sqrt(double(norm(m)));
     if(d<best)best=d,pick=n;
   }
 }
 // Also test the edge normals of the hull of the witness regions.
 if(k>=5){
   Poly t;
   for(auto &u:w)t.insert(t.end(),u.begin(),u.end());
   t=hull(move(t));
   for(int i=0;i<int(t.size());i++){
       P n=neg(rot(t[(i+1)%t.size()]-t[i]));
       ll want=need(n),y=hi(p,neg(n));
       ll gap=want-y-hi(t,n);
       if(gap<=0)continue;
       if(hi(p,n)+y<=want)return true;
       double d=-double(gap)/sqrt(double(norm(n)));
       if(d<best)best=d,pick=n;
   }
 }
 if(k==3)pick=neg(rot(mid(a[2].box)-mid(a[1].box)));
 if(k==4)pick={0,-1};
 if(k<=4&&!norm(pick))abort();
 // With no proposed direction split an old witness instead.
 int idx=-1,big=0;
 for(int i=3;i<k;i++)if(a[i].box.w()>big)idx=i,big=a[i].box.w();
 if(norm(pick)){
   R r=restrict_box(all,pick,low(pick),-1);if(r.bad())return true;
   idx=k;a.push_back({r,pick});
 }
 if(idx<0||(idx<k&&big<eps)){fail++;return false;}
 auto b=a[idx].box;
 auto [u,v]=cut(b,b.t-b.b>b.r-b.l);
 a[idx].box=u;
 if(!fast(p,a,idx,lev+1))return false;
 a[idx].box=v;
 return fast(move(p),move(a),idx,lev+1);
}
bool entry(int d,int x,int y,int g){
 int r=d+g;D=2*r;
 R l{-r,-d,0,0},b{d,r,0,0},c{x,x+g,y,y+g};
 if(!ok(V{l,b},c,2))return true;
 ll score=-ll(x)+2LL*(y+g);
 if(W(4)*score*score<=W(5)*sq(target))return true;
 return fast({{-r,-S},{r,-S},{r,S},{-r,S}},{{l,{-1,0}},{b,{1,0}},{c,{-1,2}}},-1,0);
}
}
#ifndef TEST_API
int main(){
 using namespace audit;
 vector<Cell> a;
 for(int l=25;l<=41;l++)for(int i=-1-l;i<0;i++)for(int j=0;j<32;j++)a.push_back({l,i,j});
 if(a.size()!=18496)abort();
 ll allnodes=0,allnear=0,allboxes=0;
 for(int lvl=5;lvl<=28;++lvl){
   int g=S>>lvl;
   vector<Cell> left;
   ll visits=0,nloc=0,nstop=0,nfail=0;int mx=0;
   int cp=lvl<7?18:(lvl<9?48:(lvl<20?110:200));
   #pragma omp parallel for schedule(dynamic,1) reduction(+:visits,nloc,nstop,nfail) reduction(max:mx)
   for(int i=0;i<int(a.size());i++){
     auto [l,x,y]=a[i];
     limit=cp;eps=max(3,g/4);countn=local=stopped=fail=maxlevel=0;
     bool ok=entry(l*g,x*g,y*g,g);
     // The exact regular pentagon belongs to this closed cell.
     if(l==456689675/g&&x==-(282249741/g)-1&&y==S/g-1&&ok&&!local)abort();
     visits+=countn;nloc+=local;nstop+=stopped;nfail+=fail;mx=max(mx,maxlevel);
     if(!ok){
       #pragma omp critical
       left.push_back(a[i]);
     }
   }
   sort(left.begin(),left.end());
   if(nstop+nfail!=ll(left.size())||adjacent_find(left.begin(),left.end())!=left.end())abort();
   allnodes+=visits;allnear+=nloc;allboxes+=a.size();
   cout<<"level "<<lvl<<" input "<<a.size()<<" nodes "<<visits<<" near "<<nloc<<" stop "<<nstop<<" thin "<<nfail<<" left "<<left.size()<<" maxdepth "<<mx<<endl;
   if(left.empty()){
      if(!allnear)abort();
      cout<<"PASS S "<<S<<" target "<<target<<" radius "<<rad<<" boxes "<<allboxes<<" nodes "<<allnodes<<" local calls "<<allnear<<endl;
      return 0;
   }
   if(left.size()>6000)break;
   a.clear();
   for(auto[i,j,k]:left)for(int b=0;b<8;b++)a.push_back({2*i+(b&1),2*j+((b>>1)&1),2*k+(b>>2)});
 }
 cout<<"UNRESOLVED"<<endl;
 return 1;
}
#endif
