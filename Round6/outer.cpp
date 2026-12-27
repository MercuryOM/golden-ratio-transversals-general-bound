#include<bits/stdc++.h>
using namespace std;
using ll=long long;
using W=__int128;
constexpr int S=1<<19;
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


constexpr int target=1618033; // width in millionths of the original disk diameter
int D;
ll rt(ll x){
 if(x<=0)return 0;
 ll d=sqrt(double(x));while(d*d>x)d--;while(sq(d+1)<=x)d++;
 if(d<0||sq(d)>x||sq(d+1)<=x)abort();
 return d;
}
ll need(P n){ // conservative lower bound
 ll v=1LL*target*S;
 ll d=(ll)(sqrt(double(norm(n)))*double(v)/1000000);
 while(W(d)*d*1000000000000LL>W(v)*v*norm(n))--d;
 if(d<0||W(d)*d*1000000000000LL>W(v)*v*norm(n))abort();
 return d;
}
P neg(P a){return {-a.x,-a.y};}
P rot(P a){return {-a.y,a.x};}
P mid(R a){return {(a.l+a.r)/2,(a.b+a.t)/2};}
using Poly=vector<P>;
using Pool=vector<Poly>;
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
Poly outer(const Pool& v){Poly p;for(auto &a:v)for(auto b:a)p.push_back(b);return hull(move(p));}
struct Line{
 ll x,y,c;
 ll eval(P p)const{return x*p.x+y*p.y+c;}
 Line minus()const{return {-x,-y,-c};}
};
Line cutplane(P n,ll cap){return {n.x,n.y,-cap};}
void crosspt(Poly &a,P u,P v,ll d,ll e){
 // d>0 e<0
 auto val=[&](int x,int y){W t=W(y)*d-W(x)*e;ll z=d-e;return int(t/z-(t%z<0));};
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
    if(100*norm({i,j})>289*sq(S))abort();
    a.push_back({i,j});
 }
}
// cut at <=0 with outward rounding. 
void clip(Poly& a,Line l){
 ll high=LLONG_MIN,low=LLONG_MAX;
 for(auto x:a){ll z=l.eval(x);high=max(high,z);low=min(low,z);}
 if(high<=0)return;
 if(low>0){a.clear();return;}
 Poly b;P u=a.back();ll f=l.eval(u);
 for(P v:a){
    ll g=l.eval(v);
    if(f>0&&g<0)crosspt(b,u,v,f,g);
    if(g>0&&f<0)crosspt(b,v,u,g,f);
    if(g<=0)b.push_back(v);
    f=g;u=v;
 }
 a=hull(move(b));
}
void trim(Pool& q,Line l){
 for(auto&p:q)clip(p,l);
 erase_if(q,[](auto&p){return p.empty();});
}
void radius(Pool&q,R a){
 for(auto&p:q){
    for(int t=0;t<12;t++){
       ll worst=sq(D+6);P z{};
       for(P x:p){
          P v=x-P{clamp(x.x,a.l,a.r),clamp(x.y,a.b,a.t)};
          if(norm(v)>worst)z=v,worst=norm(v);
       }
       if(!norm(z))break;
       clip(p,cutplane(z,a.hi(z)+D*(rt(norm(z))+1)));
    }
 }
 erase_if(q,[](auto&p){return p.empty();});
}
// Sufficient forbidden half-planes for every corner choice of the anchors.
vector<Line> cone(R a,R b,int f){
 vector<Line> out;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++){
   P l=a.pt(i),r=b.pt(j),v=r-l;
   if(100*norm(v)>1156*sq(S))abort();
   ll d=rt(norm(v))+1,u=rt(norm(v)-sq(S));
   if(!u)return {};
#ifdef VALIDATE
   if(sq(d)<norm(v)||sq(u)+sq(S)>norm(v))abort();
#endif
   P n=f>0?rot(v):neg(rot(v));
   out.push_back({n.x,n.y,-dot(n,l)-d*S});
   for(int s:{1,-1}){
      ll x=u*n.x-ll(s)*S*v.x,y=u*n.y-ll(s)*S*v.y;
      P p=s>0?l:r;
      out.push_back({x,y,-x*p.x-y*p.y});
   }
 }
 return out;
}
void exclude(Pool &pool,R a,R b){
 if(mind(a,b)<=sq(S)||pool.empty())return;
 for(int f:{1,-1}){
    auto lines=cone(a,b,f);if(lines.empty())continue;
    Pool left;
    for(auto&p:pool){
       R h=bbox(p);
       if(maxd(h,a)<=sq(S)||maxd(h,b)<=sq(S)){left.push_back(move(p));continue;}
       P v=mid(b)-mid(a);P n=f>0?rot(v):neg(rot(v));
       if(h.hi(n)-a.hi(n)<=0){left.push_back(move(p));continue;}
       vector<int> active;
       bool passthrough=false;
       for(int k=0;k<int(lines.size());k++){
          Line l=lines[k];ll lo=LLONG_MAX,hi=LLONG_MIN;
          for(P v:p)lo=min(lo,l.eval(v)),hi=max(hi,l.eval(v));
          if(hi<=0){passthrough=true;break;}
          if(lo<=0)active.push_back(k);
       }
       if(passthrough){left.push_back(move(p));continue;}
       while(!active.empty()&&!p.empty()){
          int j=-1;
          double r=-1;
          for(int k:active){
              Line l=lines[k];ll lo=LLONG_MAX,hi=LLONG_MIN;
              for(P v:p)lo=min(lo,l.eval(v)),hi=max(hi,l.eval(v));
              if(hi<=0){j=k;break;}
              if(lo>0)continue;
              double d=-double(lo)/(hi-lo);
              if(d>r)j=k,r=d;
          }
          if(j<0)break;
          Line l=lines[j];Poly u=p;
          clip(u,l);if(!u.empty())left.push_back(move(u));
          clip(p,l.minus());erase(active,j);
       }
       
    }
    // Merge only by convex hull. No untested part is discarded.
    if(left.size()>18){
       vector<Poly> bins(64);
       Pool big;
       for(auto &p:left){
           R b=bbox(p);int id=clamp(4+(4*mid(b).x)/S,0,7)+8*clamp(4+(4*mid(b).y)/S,0,7);
           if(b.w()>S/10&&left.size()<35)big.push_back(move(p));
           else for(P x:p)bins[id].push_back(x);
       }
       for(auto& u:bins)if(!u.empty())big.push_back(hull(move(u)));
       swap(left,big);
    }
    swap(left,pool);
 }
}
V A;
vector<P> axes;
int eps=S/400;

int depth=0,budget=500;
ll total=0,domains=0,nodes=0;
ll hi(const Poly&q,P n){ll z=LLONG_MIN;for(P a:q)z=max(z,dot(a,n));return z;}
ll upper(P n){ll z=LLONG_MIN;for(R a:A)z=max(z,a.hi(n));return z;}
ll lower(P n){ll z=LLONG_MIN;for(R a:A)z=max(z,-a.hi(neg(n)));return z;}
bool install(Pool& v,R b,P n){
 if(!ok(A,b,A.size()))return false;
 if(norm(n))trim(v,cutplane(n,b.hi(n)));
 radius(v,b);
 for(R a:A){exclude(v,a,b);if(v.empty())return false;}
 return true;
}

// Restrict an already chosen supporting point using all current pieces.
bool tighten(Pool& v,int k){
 R box=A[k],b=nil;P n=axes[k];
 ll h=LLONG_MIN;
 for(auto&p:v)h=max(h,hi(p,neg(n)));
 ll low=max(need(n)-h,lower(n));
 for(auto&p:v){
    R r=bbox(p);r.clip(box);if(r.bad())continue;
    if(hi(p,n)<low)continue;
    Poly u=p;
    for(auto l:{Line{1,0,-box.r},Line{-1,0,box.l},Line{0,1,-box.t},Line{0,-1,box.b},cutplane(neg(n),-low)})clip(u,l);
    if(u.empty())continue;
    R a=bbox(u);a.clip(box);if(!a.bad())b.add(a);
 }
 if(b.bad())return false;
 if(b.w()+max(3,box.w()/5)>=box.w()&&b.hi(n)+32*rt(norm(n))>=box.hi(n))return true;
 A[k]=b;
 trim(v,cutplane(n,b.hi(n)));
 radius(v,b);
 for(int i=0;i<(int)A.size();i++)if(i!=k){
    exclude(v,b,A[i]);if(v.empty())return false;
 }
 return true;
}
bool propagate(Pool v,int dep);
bool dfs(const Pool& pool,int dep){
 ++total;++nodes;
 depth=max(depth,dep);
 if(nodes>budget||dep>35||pool.size()>200)return false;
 if(pool.empty())return true;
 Poly p=outer(pool);
 if(p.size()<3)return true;
 double best=1e60;
 P dir{};ll low=0;
 auto check=[&](P n){
   if(!norm(n))return true;
   ll h=hi(p,n),a=hi(p,neg(n)),need0=need(n);
   if(h+a<=need0)return false;
   ll ub=upper(n);
   if(ub+a<=need0){
      double val=double(h+a-need0)/sqrt(double(norm(n)));
      if(val<best){
        best=val;dir=n;low=max(need0-a,lower(n));
      }
   }
   return true;
 };
 for(size_t i=0;i<p.size();i++){
    P n=rot(p[(i+1)%p.size()]-p[i]);
    if(!check(n)||!check(neg(n)))return true;
 }
 int k=-1;
 // If the test found no new mandatory support point, bisect an old one.
 if(!norm(dir)){
    for(int i=3;i<(int)A.size();i++)if(A[i].w()>max(eps,k<0?0:A[k].w()))k=i;
    if(k<0)return false;
 }
 V cand;R box=nil;
 R old{};
 if(k<0){
    for(auto &v:pool){
       if(hi(v,dir)<low)continue;
       Poly u=v;clip(u,cutplane(neg(dir),-low));
       if(u.empty())continue;
       R a=bbox(u);box.add(a);cand.push_back(a);
    }
    if(box.bad())return true;
 }else{
    dir=axes[k];old=box=A[k];cand.push_back(box);
    swap(A[k],A.back());A.pop_back();
    swap(axes[k],axes.back());axes.pop_back();
 }
 auto [f,g]=cut(box,box.t-box.b>box.r-box.l);
 bool closed=true;
 for(auto h:{f,g}){
   R a=nil;for(auto b:cand){b.clip(h);if(!b.bad())a.add(b);}
   if(a.bad())continue;
   ll hi0=a.hi(dir);
   if(hi0+hi(p,neg(dir))<=need(dir)||hi0<lower(dir))continue;
   Pool v=pool;
   if(!install(v,a,dir))continue;
   A.push_back(a);axes.push_back(dir);
   bool z=propagate(move(v),dep+1);A.pop_back();axes.pop_back();
   if(!z){closed=false;break;}
 }
 if(k>=0){
    A.push_back(old);swap(A[k],A.back());axes.push_back(dir);swap(axes[k],axes.back());
 }
 return closed;
}
bool solve(int l,int x,int y,int g){
 if(x<-42*(S/32)||x+g>0||l+g>42*(S/32)||y<0||y+g>S)abort();
 int r=l+g;D=2*r;nodes=0;++domains;
 R a{-r,-l,0,0},b{l,r,0,0},c{x,x+g,y,y+g};
 A={a,b};axes={{-1,0},{1,0}};
 if(!ok(A,c,2))return true;
 int score=-x+2*(y+g);
 if(W(4)*score*score*1000000000000LL<=W(5)*sq(target)*S*S)return true;
 int h=min(S,score/2+1);
 Pool v{{{-r,-h},{r,-h},{r,h},{-r,h}}};
 for(int x:{1,-1})for(int y:{2,-2})trim(v,cutplane({x,y},score));
 radius(v,a);radius(v,b);
 if(!install(v,c,{-1,2}))return true;
 A.push_back(c);axes.push_back({-1,2});
 return dfs(v,0);
}

bool propagate(Pool v,int dep){
 V old=A;
 bool ans=true;
 for(int j=0;j<2&&ans;j++)for(int k=int(A.size())-1;k>=3;k--)if(A[k].w()>eps&&!tighten(v,k)){ans=false;break;}
 bool pass=!ans||dfs(v,dep);
 A=move(old);
 return pass;
}

/* Full real parameter cover. Every unresolved central level 9 cube
   is passed, at unchanged scale in geometric units, to inner.cpp. */
ll countsByLevel[16],transfers=0,splitnodes=0;
ofstream manifest;
bool test(int d,int x,int y,int g,int lvl){
 if(lvl>15||g!=(S>>lvl))abort();
 countsByLevel[lvl]++;
 bool central=(d>=107*(S/128)&&d+g<=111*(S/128)&&x>=-74*(S/128)&&x+g<=-61*(S/128)&&y>=121*(S/128));
 if(central){
    eps=max(g/4,S/120000);budget=lvl==7?40:(lvl==8?52:80);
 }else{
    eps=max(g/4,S/30000);budget=lvl==5?12:(lvl<8?55:(lvl<11?160:650));
 }
 bool ans=solve(d,x,y,g);
 bool hand=central&&lvl==9&&!ans;
 manifest<<lvl<<" "<<d/g<<" "<<x/g<<" "<<y/g<<" "<<(ans?"closed":hand?"pass":"split")<<" "<<nodes<<"\n";
 if(ans)return true;
 if(hand){++transfers;return true;}
 if(lvl>=15)return false;
 ++splitnodes;
 int h=g/2;
 for(int u:{d,d+h})for(int v:{x,x+h})for(int w:{y,y+h})if(!test(u,v,w,h,lvl+1))return false;
 return true;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 manifest.exceptions(ios::badbit|ios::failbit);manifest.open(argv[1]);
 if(sq(2LL*target-1000000)>=5000000000000LL)abort();
 int g=S/32;
 for(int i=25;i<=41;i++){
    for(int j=-i-1;j<0;j++)for(int t=0;t<32;t++)if(!test(i*g,j*g,t*g,g,5))return 1;
    cout<<"outer bin "<<i<<" boxes "<<domains<<" nodes "<<total<<" pass "<<transfers<<endl;
 }
 manifest.close();
 if(countsByLevel[5]!=18496||domains!=18496+8*splitnodes)abort();
 cout<<"OUTER PASS boxes "<<domains<<" nodes "<<total<<" maxDepth "<<depth<<" transfers "<<transfers<<endl;
 return 0;
}

