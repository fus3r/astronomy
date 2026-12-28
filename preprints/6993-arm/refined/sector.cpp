// Enclosure of weighted transfers on two sides of an ellipse. Standard C++17.
// x,y,p,q,v,s use v = 1/(U+4-x). Three envelopes reduce the range of vertical slopes.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <vector>
#include <string>
#include <stdexcept>
using namespace std;
struct I {
    double l,h;
    I():l(0),h(0){}
    I(double a):l(a),h(a){}
    I(double a,double b):l(a),h(b){}
    double mid()const{return .5*(l+h);}
    double span()const{return h-l;}
    double mag()const{return max(abs(l),abs(h));}
    void join(double d){l=min(l,d);h=max(h,d);}
};
inline I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
inline I operator-(I a,I b){return {a.l-b.h,a.h-b.l};}
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator*(I a,I b){
    double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {min(min(p,q),min(r,s)),max(max(p,q),max(r,s))};
}
inline I inv(I a){return {1./a.h,1./a.l};}
inline I sqr(I a){return a*a;}
using Box=array<I,6>;
constexpr double step=.2;
constexpr int N=43;
struct Curve {
    array<double,N> v;
    int index(double x)const{return max(0,min(N-2,int(floor((x-1.)/step))));}
    double slope(int i)const{return (v[i+1]-v[i])/step;}
    double operator()(double x)const{
        int i=index(x);
        return (x<=1.||x>=1.+step*(N-1))?0.:v[i]+slope(i)*(x-1.-step*i);
    }
    void range(I x,I&val,I&d)const{
        val=I((*this)(x.l));val.join((*this)(x.h));
        int a=index(x.l-1.e-10),b=index(x.h+1.e-10);
        d=I(slope(a));
        for(int i=a+1;i<=b;++i){val.join(v[i]);d.join(slope(i));}
        if(x.l<1.||x.h>1.+step*(N-1)){d.join(0);val.join(0);}
        val.l=max(0.,val.l-1.e-10);val.h+=1.e-10;
    }
};
struct Cost {
    double mid=0.,lower=0.;
    Box grad{};
};
struct Region {
    double pl,ph,ql,qh,vl,vh,lo,hi,dl,dh;
};
constexpr Region region[]={
    {-.0004,.0001,.999,1.003,0.,.122,.100,.300,-.015-.100*4.263,1.260-.300*3.737},
    {-.0004,.0001,.999,1.003,.122,.269,.100,.500,-.015-.100*4.263,.360-.500*3.737},
    {-.020,.001,.995,1.615,0.,.310,.030,.130,-.045-.030*4.263,.055-.130*3.737}
};
struct Pair {
    int regionID;
    Curve f,g,h;
    double k,m,y0,y1;
};
inline Cost part(const Box&z,const Curve&c,double a,const Region&r) {
    auto [x,y,p,q,v,s]=z;
    I u=x-4.,dx=inv(1.+u*v),H=v*dx;
    I d=a-2.*y;
    I b=.5*a-.25+.50*s;
    I mu=r.lo+(r.hi-r.lo)*s;
    I gamma=r.dl+(r.dh-r.dl)*s+q*b;
    I t=(mu+v*gamma)*dx;
    I E=d*t;
    I sq=1.-2.*H*E;
    Cost out;
    // At square roots <=.03 the entire transfer has x' below the first knot.
    if(sq.h<.0009-1.e-10)return out;
    I root(sqrt(max(.0009,sq.l-1.e-10)),sqrt(max(.0009,sq.h+1.e-10)));
    I A=inv(root),V=2.*E*inv(1.+root),xx=x-p*d-V;
    I g,M;
    c.range(xx,g,M);
    bool edge=sq.l<.0009+1.e-10;
    if(edge){M.join(0.);g.join(0.);}
    out.lower=g.l*A.l;
    double tx=x.mid(),ty=y.mid(),tp=p.mid(),tq=q.mid(),tv=v.mid(),ts=s.mid();
    double den=1.+(tx-4.)*tv;
    double th=tv/den,td=a-2*ty;
    double te=td*(r.lo+(r.hi-r.lo)*ts+tv*(r.dl+(r.dh-r.dl)*ts+tq*(.5*a-.25+.50*ts)))/den;
    double sr=sqrt(max(0.,1.-2*th*te));
    if(sr>.03)out.mid=c(tx-tp*td-2*te/(1+sr))/sr;
    I mx=M*A;
    I ge=sqr(A)*(-M+g*H*A);
    I gh=sqr(A)*(-.5*M*V*V+g*E*A);
    out.grad={mx-gh*sqr(H)-ge*H*E,2.*(p*mx-ge*t),-d*mx,ge*d*H*b,
              sqr(dx)*(gh+ge*d*(gamma-u*mu)),ge*d*dx*((r.hi-r.lo)+v*((r.dh-r.dl)+.5*q))};
    return out;
}
struct Record {
    long long n=0;
    int maxdepth=0;
    int which=0;
    double actual=0.,cap=0.;
    array<double,6> arg{};
};
double eps=.003;
int depthcap=44;
long long limit=500000;
void verify(Box z,int i,const Pair&pair,Record&best,int depth=0){
    ++best.n;
    best.maxdepth=max(depth,best.maxdepth);
    const Region&r0=region[pair.regionID];
    Cost g=part(z,pair.g,pair.k,r0),h=part(z,pair.h,-pair.m,r0);
    I x=z[0];
    double f=pair.f(x.mid());
    double mid=f-g.mid-h.mid;
    if(mid>best.actual){
        best.actual=mid;
        best.which=pair.regionID;
        for(int j=0;j<6;j++)best.arg[j]=z[j].mid();
    }
    double u0=f+.5*x.span()*abs(pair.f.slope(i))-g.lower-h.lower;
    double cut=best.actual+eps;
    if(u0<cut){best.cap=max(best.cap,u0);return;}
    double u1=mid;
    int axis=0;
    double worst=0.;
    bool reduced=false;
    for(int j=0;j<6;++j) {
        I grad=I(j==0?pair.f.slope(i):0.)-g.grad[j]-h.grad[j];
        if(z[j].span()<=0.)continue;
        double w=grad.mag()*z[j].span();
        u1+=.5*w;
        if(grad.l>1.e-8||grad.h< -1.e-8) {
            z[j]=I(grad.l>0.?z[j].h:z[j].l);
            reduced=true;
        }
        if(w>worst){worst=w;axis=j;}
    }
    double high=min(u0,u1);
    if(high<cut||depth>=depthcap||best.n>=limit) {
        best.cap=max(best.cap,high);return;
    }
    if(reduced){verify(z,i,pair,best,depth+1);return;}
    Box r=z;
    z[axis].h=r[axis].l=z[axis].mid();
    verify(z,i,pair,best,depth+1);
    verify(r,i,pair,best,depth+1);
}
int main(int argc,char**argv){
    if(argc<2)return 2;
    if(argc>2)eps=atof(argv[2]);
    if(argc>3)limit=atoll(argv[3]);
    if(argc>4)depthcap=atoi(argv[4]);
    ifstream in(argv[1]);
    Pair a;
    int row;
    cout<<setprecision(16);
    cout<<"row,index,x,f,n,depth,sample,bound,atx,y,p,q,v,s,zone\n";
    int count=0;
    while(in>>row>>a.k>>a.m>>a.y0>>a.y1){
        for(Curve*c:{&a.f,&a.g,&a.h}){
            for(double&u:c->v){
                if(!(in>>u)||u<0)throw runtime_error("weights");
            }
            if(c->v[0]!=0.||c->v.back()!=0.)throw runtime_error("endpoints");
        }
        for(int i=0;i<N-1;++i){
            if(max(a.f.v[i],a.f.v[i+1])<=0)continue;
            double x=1.+i*step;
            if(x<2.39||x+step>8.61)throw runtime_error("x range");
            Record best;
            for(int j=0;j<3;j++){
                a.regionID=j;
                const Region&r=region[j];
                Box z{I(x,x+step),I(a.y0,a.y1),I(r.pl,r.ph),I(r.ql,r.qh),I(r.vl,r.vh),I(0.,1.)};
                verify(z,i,a,best);
            }
            cout<<row<<','<<i<<','<<x<<','<<a.f.v[i]<<','<<best.n<<','<<best.maxdepth<<','
                <<best.actual<<','<<max(best.cap,best.actual)+1.e-7;
            for(double d:best.arg)cout<<','<<d;
            cout<<','<<best.which<<'\n';
        }
        ++count;
        cout.flush();
    }
    return count?0:1;
}
