#include<bits/stdc++.h>
using namespace std;
using ll=long long;
using W=__int128;
constexpr int S=1<<28;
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


thread_local int D;
ll rt(ll x){
 if(x<=0)return 0;
 ll d=sqrt(double(x));if(d*d>x)d--;if(sq(d+1)<=x)d++;
 if(d<0||sq(d)>x||sq(d+1)<=x)abort();
 return d;
}
constexpr ll target=434337691; // strictly less than S*phi
ll need(P n){
 ll m=norm(n);ll t=ll(sqrt(double(m))*target);
 while(W(t)*t>W(target)*target*m)t--;
 if(t<0||W(t)*t>W(target)*target*m)abort();
 return t;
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
 for(int i:{x,min(x+1,max(u.x,v.x))})for(int j:{y,min(y+1,max(u.y,v.y))}){
    if(W(100)*norm({i,j})>W(289)*sq(S))abort();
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
    for(int t=0;t<5;t++){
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

// Outward-rounded boundary cut for the forbidden region of two boxes.
void safeCross(Poly&poly,P u,P v,int f,const Poly& a,const Poly& b){
 // Remove only the prefix [u,(1-t)u+tv) in the open forbidden region.
 // The fraction t is rounded down to a dyadic number verified by integer tests.
 constexpr ll M=1LL<<29;
 ll step=M;
 auto limit=[&](W at,W end){
     if(at<=0){step=0;return;}
     if(end>=0)return;
     W sum=at-end;
     if(sum*step<=at*M)return;
     step=max(0LL,(ll)(double(at)/double(sum)*M));
     if(step*sum>at*M)--step;
     if(step<0||step*sum>at*M)abort();
 };
 for(P l:a)for(P r:b){
    if(!step)break;
    P e=r-l;
    ll m=norm(e),q=rt(m-sq(S)),th=S*(rt(m)+1);
    ll zu=f*det(e,u-l),zv=f*det(e,v-l);
    limit(zu-th,zv-th);
    limit(W(q)*zu-W(S)*dot(e,u-l),W(q)*zv-W(S)*dot(e,v-l));
    limit(W(q)*zu-W(S)*dot(e,r-u),W(q)*zv-W(S)*dot(e,r-v));
 }
 if(step<0||step>M)abort();
#ifdef VALIDATE
 // Independent end-of-prefix test using homogeneous integer coordinates.
 if(step)for(P l:a)for(P r:b){
    P e=r-l;ll len2=norm(e),q=rt(len2-sq(S));
    if(len2<=sq(S))abort();
    ll xx=(M-step)*(u.x-l.x)+step*(v.x-l.x);
    ll yy=(M-step)*(u.y-l.y)+step*(v.y-l.y);
    W area=f*(W(e.x)*yy-W(e.y)*xx),along=W(e.x)*xx+W(e.y)*yy;
    if(area<W(S)*M*(rt(len2)+1)||q*area<W(S)*along||q*area<W(S)*(W(M)*len2-along))abort();
 }
#endif
 if(!step){poly.push_back(u);return;}
 if(step==M){poly.push_back(v);return;}
 crosspt(poly,u,v,step,step-M);
}
bool wedge(Poly&p,const Poly& a,const Poly& b){
 if(p.empty()||norm(a[0]-b[0])<=sq(S))return false;
 P a0=a[0],b0=b[0];
 auto bad=[&](P x){
    int t=sign(a0,b0,x);if(!t)return 0;
    for(auto u:a)for(auto v:b)if(sign(u,v,x)!=t)return 0;
    return t;
 };
 size_t n=p.size();
 if(none_of(p.begin(),p.end(),[&](P x){return sign(a0,b0,x);}))return false;
 vector<int> sg(n);
 bool hit=false;
 for(size_t i=0;i<n;i++){sg[i]=bad(p[i]);hit|=(sg[i]!=0);}
 if(!hit)return false;
 Poly q;
 for(size_t i=0,j=n-1;i<n;j=i++){
    if(!sg[i])q.push_back(p[i]);
    if(sg[i]==sg[j])continue;
    if(sg[i])safeCross(q,p[i],p[j],sg[i],a,b);
    if(sg[j])safeCross(q,p[j],p[i],sg[j],a,b);
 }
 p=hull(move(q));return true;
}

ll hi(const Poly&q,P n){ll z=LLONG_MIN;for(P a:q)z=max(z,dot(a,n));return z;}
P scale(P n){if(!norm(n))abort();while(abs(n.x)<S/4&&abs(n.y)<S/4){n.x*=2;n.y*=2;}return n;}
Poly rect(R b){return {b.pt(0),b.pt(1),b.pt(3),b.pt(2)};}
void within(Poly&p,R b){
 for(auto l:{Line{1,0,-b.r},Line{-1,0,b.l},Line{0,1,-b.t},Line{0,-1,b.b}})clip(p,l);
}
struct Site{P n;Poly w;R b;};
using Sites=vector<Site>;
thread_local int depth,nodes,budget,eps;
bool shrink(Poly&p,Site &a,const Sites& row,int k,int mode){
 auto &w=a.w;
 P n=a.n;
 ll low=need(n)-hi(p,neg(n));
 if(k==2)low=max(low,need(n)/2);
 Poly q=p;
 within(q,a.b);
 clip(q,cutplane(neg(n),-low));
 if(q.empty())return false;
 for(int i=1;i<int(row.size());i++)if(i!=k)
 for(int j=0;j<i;j++)if(j!=k){
    if(maxd(row[i].b,row[j].b)<=sq(S)||maxd(a.b,row[j].b)<=sq(S)||maxd(a.b,row[i].b)<=sq(S))continue;
    wedge(q,row[i].w,row[j].w);if(q.empty())return false;
 }
 R b=bbox(q);
 b.clip(a.b);if(b.bad())return false;
 if(mode==1&&b.w()*1LL*100>95LL*a.b.w()&&hi(q,n)>=hi(w,n)){w=move(q);return true;}
 a.b=b;
 w=move(q);if(w.size()>16)w=rect(b);
 ll h=hi(w,n);
 clip(p,cutplane(n,h));
 if(k==2)for(P d:Poly{{n.x,-n.y},{-n.x,n.y},neg(n)})clip(p,cutplane(d,h));
 if(p.empty())return false;
 for(int j=0;j<(int)row.size();j++)if(j!=k){
    P m=mid(b)-mid(row[j].b);
    if(-hi(w,neg(m))-hi(row[j].w,m)>D*(rt(norm(m))+1))return false;
    if(maxd(b,row[j].b)>sq(S))wedge(p,w,row[j].w);
    if(p.empty())return false;
 }
 for(int t=0;t<3;t++){
    ll worst=sq(D+8);P z{};
    for(auto x:p){
       P v=x-P{clamp(x.x,b.l,b.r),clamp(x.y,b.b,b.t)};
       if(norm(v)>worst)z=v,worst=norm(v);
    }
    if(!norm(z))break;
    clip(p,cutplane(z,hi(w,z)+D*(rt(worst)+1)));
    if(p.empty())return false;
 }
 return true;
}

// Every nearby vertex-normal maximizer has to be in its prescribed ball.
thread_local int localhits;
bool enterLocal(const Poly&p,const Sites& a){
 constexpr P u[]={{0,-165902236},{141124871,S},{-141124871,S},{228344838,0},{-228344838,0}};
 constexpr P axis[]={{0,-S},{157782402,217168846},{-157782402,217168846},{255297290,-82951118},{-255297290,-82951118}};
 for(int i=0;i<5;i++){
    P n=axis[i];
    ll low=need(n)-hi(p,neg(n));
    for(auto &v:a)low=max(low,-hi(v.w,neg(n)));
    for(int f:{-1,1}){
       P t={-f*(n.y/8192),f*(n.x/8192)};
       P m={n.x+t.x,n.y+t.y};
       ll h=low+dot(t,u[i])-320000000LL;
       Poly q=p;
       clip(q,cutplane(neg(m),-h));
       for(P z:q)if(norm(z-u[i])>sq(7700))return false;
    }
 }
 ++localhits;return true;
}
bool dfs(Poly p,Sites a,int dep,int changed){
 if(++nodes>budget||dep>50)return false;
 depth=max(depth,dep);
 if(changed>=2&&!shrink(p,a[changed],a,changed,0))return true;
 for(int k=int(a.size())-1;k>=2;k--)if(k!=changed&&!shrink(p,a[k],a,k,1))return true;
 for(int t=0;t<(dep==0?5:2);t++){
    bool cut=false;
    for(int i=2;i<(int)a.size();i++)for(int j=0;j<i;j++)if(maxd(a[i].b,a[j].b)>sq(S)){
        cut|=wedge(p,a[i].w,a[j].w);
        if(p.empty())return true;
    }
    if(!cut)break;
 }
 if(p.size()<3)return true;
 double best=1e50;
 P dir{};R candidate=nil;
 auto check=[&](P n){
    n=scale(n);
    ll h=hi(p,n),z=need(n)-hi(p,neg(n));
    if(h<=z)return false;
    for(auto &r:a)if(hi(r.w,n)>z)return true;
    Poly w=p;clip(w,cutplane(neg(n),-z));
    if(w.empty())return false;
    R box=bbox(w);
    if(box.w()<best){best=box.w();dir=n;candidate=box;}
    return true;
 };
 for(P n:Poly{{0,-S},{-157782402,217168845},{157782402,217168845},{-255297290,-82951118},{255297290,-82951118}})
    if(!check(n)||!check(neg(n)))return true;
 for(size_t i=0;i<p.size();i++){
    P n=rot(p[(i+1)%p.size()]-p[i]);
    if(!check(n)||!check(neg(n)))return true;
 }
 if(abs(a[1].b.r-228344838)<13000&&enterLocal(p,a))return true;
 int k=-1;int maxw=0;
 for(int i=3;i<int(a.size());i++){
    int w=a[i].b.w();
    if(w>maxw){maxw=w;k=i;}
 }
 if(norm(dir)&&(best<2.0*maxw||maxw<12*eps||k<0)){
    k=a.size();a.push_back({dir,rect(candidate),candidate});
 }else if(k<0||maxw<eps)return false;
 R b=a[k].b;
 auto [u,v]=cut(b,b.t-b.b>b.r-b.l);
 for(auto r:{u,v}){
    a[k].b=r;a[k].w=rect(r);
    if(!dfs(p,a,dep+1,k))return false;
 }
 return true;
}
bool solve(int l,int x,int y,int g){
 if(g<=0||l<107*(S/128)||l+g>111*(S/128)||x< -74*(S/128)||x+g> -61*(S/128)||y<121*(S/128)||y+g>S)abort();
 int r=l+g;D=2*r;nodes=0;localhits=0;
 R a{-r,-l,0,0},b{l,r,0,0},c{x,x+g,y,y+g};
 if(!ok(V{a,b},c,2))return true;
 int score=-x+2*(y+g);
 Pool v{{{-r,-S},{r,-S},{r,S},{-r,S}}};
 for(int x:{1,-1})for(int y:{2,-2})trim(v,cutplane({x,y},score));
 radius(v,a);radius(v,b);
 if(v.empty())return true;
 return dfs(move(v[0]),Sites{{{-S,0},rect(a),a},{{S,0},rect(b),b},{{-S,2*S},rect(c),c}},0,2);
}

#include<omp.h>
struct Box3{
 int d,x,y;
 auto operator<=>(const Box3&) const =default;
};
int main(int argc,char**argv){
 if(argc!=4)return 2;
 int threads=atoi(argv[3]);if(threads<1||threads>64)return 2;
 if(sq(2*target-S)>=5*sq(S))abort();
 vector<Box3> boxes;
 ifstream in(argv[1]);if(!in)return 2;
 string line;
 while(getline(in,line)){
    istringstream r(line);int level;Box3 b;string key;int visits;
    if(!(r>>level>>b.d>>b.x>>b.y>>key>>visits))return 2;
    if(key=="pass"){
       if(level!=9||b.d<428||b.d>=444||b.x< -296||b.x>= -244||b.y<484||b.y>=512)return 2;
       boxes.push_back(b);
    }
 }
 if(!in.eof()||boxes.empty())return 2;
 sort(boxes.begin(),boxes.end());if(adjacent_find(boxes.begin(),boxes.end())!=boxes.end())return 2;
 ofstream out;out.exceptions(ios::badbit|ios::failbit);out.open(argv[2]);
 ll visits=0,entries=0,leaves=0;
 cout<<"inner grid "<<S<<" threshold "<<target<<" incoming "<<boxes.size()<<endl;
 for(int lvl=9;lvl<=26;lvl++){
    int g=S>>lvl;
    int lim= lvl<=14?220:(lvl<=19?360:(lvl<=23?390:2000));
    int n=boxes.size(); if(n>2000000)return 1;
    struct Report{bool closed;int cost,dep,local;};
    vector<Report> reports(n);
    #pragma omp parallel for num_threads(threads) schedule(dynamic,1)
    for(int i=0;i<n;i++){
       Box3 b=boxes[i];
       eps=max(g/8,6);budget=lim;depth=0;
       bool ans=solve(g*b.d,g*b.x,g*b.y,g);
       reports[i]={ans,nodes,depth,localhits};
    }
    vector<Box3> next;
    ll cost=0,local=0;int maxdep=0;
    for(int i=0;i<n;i++){
       auto [b1,b2,b3]=boxes[i];
       auto [closed,cost0,dep,l]=reports[i];
       out<<lvl<<" "<<b1<<" "<<b2<<" "<<b3<<" "<<(closed?"closed":"split")<<" "<<cost0<<" "<<dep<<" "<<l<<"\n";
       cost+=cost0;maxdep=max(maxdep,dep);
       if(closed){local+=l;continue;}
       for(int u:{2*b1,2*b1+1})for(int v:{2*b2,2*b2+1})for(int w:{2*b3,2*b3+1})
          next.push_back({u,v,w});
    }
    out.flush();visits+=cost;entries+=n;leaves+=local;
    cout<<"level "<<lvl<<" boxes "<<n<<" nodes "<<cost<<" depth "<<maxdep<<" split "<<next.size()/8<<" local "<<local<<endl;
    if(next.empty()){
       out.close();if(!leaves)abort();
       cout<<"INNER PASS boxes "<<entries<<" nodes "<<visits<<" local "<<leaves<<" unresolved 0"<<endl;return 0;
    }
    boxes.swap(next);
 }
 cerr<<"UNRESOLVED "<<boxes.size()<<endl;return 1;
}

