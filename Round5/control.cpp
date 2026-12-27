// Regression only: preserve five exact rational points at the lower cutoff.
#define main shell_entry
#include "shell.cpp"
#undef main
constexpr ll M=1000000000;
constexpr int d0=850650640,q0=525731006,h0=999999800,k0=618033864;
const array<P,5> X={P{-d0,0},P{0,-k0},P{d0,0},P{q0,h0},P{-q0,h0}};
bool inside(const Poly& p,P a){
 if(p.empty())return false;
 if(p.size()==1)return ll(p[0].x)*M==ll(a.x)*S&&ll(p[0].y)*M==ll(a.y)*S;
 for(size_t i=0;i<p.size();i++){
    P x=p[i],v=p[(i+1)%p.size()]-x;
    if(W(S)*det(v,a)<W(M)*det(v,x))return false;
 }
 if(p.size()>2)return true;
 auto b=bbox(p);
 return ll(a.x)*S>=M*b.l&&ll(a.x)*S<=M*b.r&&ll(a.y)*S>=M*b.b&&ll(a.y)*S<=M*b.t;
}
void preserve(const Pool& u,const vector<int>& idx){
 if(idx.size()!=A.size()||A.size()!=axes.size())abort();
 for(size_t i=0;i<idx.size();i++){
   R b=A[i];P a=X[idx[i]];
   if(ll(a.x)*S<M*b.l||ll(a.x)*S>M*b.r||ll(a.y)*S<M*b.b||ll(a.y)*S>M*b.t)abort();
   for(P v:X)if(dot(v,axes[i])>dot(a,axes[i]))abort();
 }
 for(auto x:X){
    bool hit=false;
    for(auto&p:u)if(inside(p,x)){hit=true;break;}
    if(!hit)abort();
 }
 Poly h=outer(u);
 for(size_t i=0;i<h.size();i++){
    P n=rot(h[(i+1)%h.size()]-h[i]);
    if(norm(n)&&hi(h,n)+hi(h,neg(n))<=need(n))abort();
 }
}
int main(){
 if(target!=1618033)abort();
 int steps=0;
 for(int lvl=0;lvl<=10;lvl++){
    int g=S/(32<<lvl);
    auto floorScaled=[&](int x){ll t=ll(x)*S;return int((t/(g*M)-(t%(g*M)<0))*g);};
    int l=floorScaled(d0),x=floorScaled(-q0),y=floorScaled(h0),r=l+g;
    int score=-x+2*(y+g),m=min(S,score/2+1);D=2*r;
    R a{-r,-l,0,0},b{l,r,0,0},c{x,x+g,y,y+g};
    A={a,b};axes={{-1,0},{1,0}};
    Pool v{{{-r,-m},{r,-m},{r,m},{-r,m}}};
    for(int u:{1,-1})for(int z:{2,-2})trim(v,cutplane({u,z},score));
    radius(v,a);radius(v,b);
    if(!install(v,c,{-1,2}))abort();
    A.push_back(c);axes.push_back({-1,2});
    vector<int> idx{0,2,4};
    preserve(v,idx);
    for(P n:vector<P>{{1,2},{0,-1},{-1,-1},{1,-1},{2,1},{-2,1},{0,1}}){
       int k=0;
       for(int j=1;j<5;j++)if(dot(X[j],n)>dot(X[k],n))k=j;
       R box=nil;
       ll low=max(lower(n),need(n)-hi(outer(v),neg(n)));
       for(auto u:v){
          clip(u,cutplane(neg(n),-low));
          if(!u.empty())box.add(bbox(u));
       }
       for(int s=0;s<6;s++){
          auto [p,t]=cut(box,box.t-box.b>box.r-box.l);
          P a=X[k];
          box=(ll(a.x)*S<=M*p.r&&ll(a.y)*S<=M*p.t)?p:t;
       }
       if(!install(v,box,n))abort();
       A.push_back(box);axes.push_back(n);idx.push_back(k);
       preserve(v,idx);
       for(int j=int(A.size())-1;j>=3;--j){
          if(!tighten(v,j))abort();
          preserve(v,idx);steps++;
       }
    }
 }
 cout<<"PASS control levels 11 additions 77 tighten "<<steps<<endl;
 return 0;
}

