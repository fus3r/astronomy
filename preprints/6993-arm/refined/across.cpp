// Enclose all releases. Coordinates (T in days, beta, w in m/s).
#include "universal.hpp"
#include <iostream>
#include <iomanip>
#include <map>
#include <string>
#include <fstream>
#include <vector>
#include <cstdint>
#include <cstdlib>
#include <tuple>
using std::cout;
struct Piece {
    double left,right,knot;
    Vec a[4];
    Flight eval(const P&t,Vec&v)const{
        P d=knot-t;
        Vec x=((a[0]*d+a[1])*d+a[2])*d+a[3];
        v=(a[0]*3.*d+a[1]*2.)*d+a[2];
        return {x,v*t,norm(x),t,GM*t*t,{}};
    }
};
using V3=std::array<double,3>;
struct Box {
    V3 l,h;
    P par(int i)const{return P::box(l[i],h[i],i);}
    std::pair<Box,Box> split(int i)const{
        Box a=*this,b=*this;
        a.h[i]=b.l[i]=(l[i]+h[i])*.5;
        return {a,b};
    }
};
std::ostream& operator<<(std::ostream&out,const Box&w){
    for(int i=0;i<3;i++)out<<','<<w.l[i]<<','<<w.h[i];
    return out;
}
constexpr double speed=50;
struct Tests {
    static constexpr int count=17;
    const char* names[count]={"radial","speed","range","perspective","patch","center",
        "singular-x","singular-y","d","b","p-low","p-high","q-low","bend","q-high","sector","longitudinal"};
    double a[count]={};
    void set(int i,double value){
        require(value>1e-10,names[i]);
        a[i]=value;
    }
};
struct Result {
    long calls=0,passed=0,skips=0,fails=0;
    double volume=0,excluded=0;
    int deepest=0;
    std::map<std::string,long> reasons;
    std::map<std::string,std::pair<double,Box>> margins;
    void record(const Tests&scores,const Box&box,bool skip){
        double vol=1;
        for(int i=0;i<3;i++)vol*=(box.h[i]-box.l[i]);
        volume+=vol;
        if(skip){skips++;excluded+=vol;}else passed++;
        for(int i=0;i<(skip?2:Tests::count);i++){
            auto&x=margins[scores.names[i]];
            if(x.first==0||x.first>scores.a[i])x={scores.a[i],box};
        }
    }
};
void flow(const Flight&f,const Vec&v,double u,Tests&a){
    P va=norm(v),vr=dot(f.x,v)/f.r,vt=norm(cross(f.x,v))/f.r;
    require(f.r.lo()>RMIN&&vt.lo()>u,"orbit");
    P energy=2*GM*(inv(RMIN)-inv(f.r));
    P lead=(f.r-RMIN-VMAX*1.001*f.t)/RMIN;
    P bound=sqr(vr.mag()+u)+energy+(1.-sqr(f.r/RMIN))*sqr(vt-u);
    a.set(0,std::max(lead.lo(),-bound.hi()/(VMAX*VMAX)));
    a.set(1,VMAX-root(sqr(va+u)+energy).hi());
}
struct Calc {
    Vec a,n,reference;Sky sky0,val;P d,b,p,q;
};
bool assess(const Piece&piece,const Box&box,Tests&z,Calc&out,bool force=false) {
    P t=box.par(0),b=box.par(1),w=box.par(2);
    Vec v;
    Flight f=piece.eval(t,v);
    flow(f,v,MPS*speed*up,z);
    f.base=parent(f);
    Sky p0=sky(f,b,Vec{});
    out.sky0=p0;
    // Difference from this sky position at zero velocity, in Cartesian au.
    double r=up*t.mag()*(1.6*speed*MPS+.002*VMAX);
    P dx=p0.pos.x-MX*p0.pos.z/ARC,dy=p0.pos.y-MY*p0.pos.z/ARC;
    P rhs=r*(1+6./ARC)+DISK*(p0.pos.z.mag()+r)/ARC;
    if(!force && (dx*dx+dy*dy-rhs*rhs).lo()>1e-17)return true;
    Vec n=normal(cross(p0.jx,p0.jy));
    Vec shift=n*(w*t*MPS);
    Vec a=correction(p0,n).guess();
    for(int i=0;i<2;i++){
        Sky trial=sky(f,b,(a+shift).guess());
        a=(a+correction(trial,n)).guess();
    }
    out.reference=a; a=tangent(a,n);
    Vec launch=a+shift;
    double span=std::max(speed*MPS,launch.bound()/t.lo())*up;
    flow(f,v,span,z);
    r=up*t.mag()*(1.6*span+.002*VMAX);
    double range=p0.pos.z.lo()-r;
    z.set(2,range-1.83);
    z.set(3,.05-(std::hypot(p0.pos.x.mag(),p0.pos.y.mag())+r)/range);
    z.set(4,.060-(speed*MPS*t.mag()+a.bound()));
    Sky s=sky(f,b,launch);
    z.set(5,.10-std::hypot((s.x-MX).mag(),(s.y-MY).mag()));
    Vec jx=tangent(s.jx,n),jy=tangent(s.jy,n);
    P xx=dot(jx,jx),xy=dot(jx,jy),yy=dot(jy,jy);
    z.set(6,xx.lo()-xy.mag()-SINGULAR*SINGULAR);
    z.set(7,yy.lo()-xy.mag()-SINGULAR*SINGULAR);
    P p=-xy/yy;
    P q=xx/yy-sqr(p);
    P by=dot(jy,a)*(ARC/D)-s.y;
    P d=dot(jx,a)*(ARC/D)-s.x+p*by;
    out.a=a;out.n=n;out.val=s;out.d=d;out.b=by;out.p=p;out.q=q;
    z.set(8,d.lo()+.5);
    z.set(9,by.lo()+.05);
    z.set(10,p.lo()+.020);
    z.set(11,.001-p.hi());
    z.set(12,q.lo()-.995);
    z.set(14,1.615-q.hi());
    z.set(13,(1.30+.410*d-q*(by+.665)).lo());
    // Retain a shape if either set of inequalities is satisfied.
    // The classification is geometric, so the two populations may overlap.
    P qb=q*by;
    double near=std::min({(d+.010).lo(),(p+.0004).lo(),(.0001-p).lo(),
                         (q-.999).lo(),(1.003-q).lo(),(qb-.10*d+.015).lo(),
                         (.30*d+1.26-qb).lo(),(.50*d+.36-qb).lo()});
    double far=std::min((qb-.030*d+.045).lo(),(.130*d+.055-qb).lo());
    z.set(15,std::max(near,far));
    z.set(16,.543-tangent(s.jz,n).bound());
    return false;
}
int limit=24;
long budget=5000000;
std::ofstream trace;
void solve(const Piece&p,const Box&box,Result&r,int depth){
    if(++r.calls>budget)throw std::runtime_error("budget");
    r.deepest=std::max(depth,r.deepest);
    Tests t; Calc value;
    try{
        bool skip=assess(p,box,t,value);
        r.record(t,box,skip);
        if(trace.is_open())trace<<(skip?"skipped":"inside")<<box<<'\n';
        return;
    } catch(const Split&reason){
        r.reasons[reason.reason]++;
        if(depth>=limit){
            if(r.fails<4)cout<<"failed,"<<reason.reason<<box<<std::endl;
            if(trace.is_open())trace<<reason.reason<<box<<'\n';
            ++r.fails;return;
        }
    }
    double tmid=box.h[0];
    V3 scores{.004*(box.h[0]-box.l[0]),(box.h[1]-box.l[1])*tmid*tmid*.000021,
        (box.h[2]-box.l[2])*MPS*tmid};
    int j=std::max_element(scores.begin(),scores.end())-scores.begin();
    auto [one,two]=box.split(j);
    solve(p,one,r,depth+1);
    solve(p,two,r,depth+1);
}
std::vector<Piece> read(const char*file){
    std::ifstream in(file);
    std::vector<Piece> v;
    Piece p;
    while(in>>p.left>>p.right>>p.knot){
        for(auto&q:p.a) {
            double x,y,z;
            if(!(in>>x>>y>>z))throw std::runtime_error("invalid piece");
            q=Vec{x,y,z};
        }
        v.push_back(p);
    }
    if(v.empty())throw std::runtime_error("empty input");
    return v;
}
#ifndef RECORD_SAMPLES
int main(int argc,char**argv){
    if(argc<2)return 2;
    auto pieces=read(argv[1]);
    cout<<std::setprecision(17);
    Result r;
    int every=argc>2?atoi(argv[2]):1;
    int offset=argc>3?atoi(argv[3]):0;
    if(argc>4)limit=atoi(argv[4]);
    if(argc>5)trace.open(argv[5]);
    trace<<std::setprecision(17);
    double length=0;
    for(int i=offset;i<(int)pieces.size();i+=every){
        const auto&p=pieces[i];
        length+=p.right-p.left;
        Box box{{p.left,0,-speed},{p.right,.35,speed}};
        solve(p,box,r,0);
        if(every>1||i%10==0)
            cout<<"progress,"<<i<<box<<','<<r.calls<<','<<r.passed<<','<<r.skips<<','<<r.fails<<','<<r.deepest<<std::endl;
    }
    for(auto&[s,n]:r.reasons)cout<<"split,"<<s<<','<<n<<'\n';
    for(auto&[s,m]:r.margins)cout<<"margin,"<<s<<','<<m.first<<m.second<<'\n';
    cout<<"total,"<<length<<','<<r.volume<<','<<r.excluded<<','<<r.calls<<','<<r.passed<<','<<r.skips<<','<<r.fails<<','<<r.deepest<<'\n';
    return r.fails>0;
}

#endif
