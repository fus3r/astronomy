// Two-body propagation in scaled time with differential light travel time.
// All positions in the rotated sky (x,y,line-of-sight) Cartesian basis, in au.
#pragma once
#include "patch.hpp"
inline constexpr double D=1.86882609272634, C=173.1446327, GM=.0002959122082855911;
inline constexpr double VMAX=.013, RMIN=2.7;
inline constexpr double ARC=206264.80624709636, MPS=86400./149597870700.;
#ifdef PAIRED
inline constexpr double MX=5.03, MY=0., DISK=4.5, SINGULAR=.798;
#else
inline constexpr double MX=5.85, MY=.40, DISK=3.2, SINGULAR=.68;
#endif

constexpr double fac(int j){ return j<2?1.:j*fac(j-1); }
template<int k,bool deriv=false> inline P stump(const P&z){
    constexpr int n=12;
    static constexpr auto coefficients=[](){
        std::array<double,n+1> a{};
        for(int i=0;i<=n;++i)
            a[i]=(i%2?-1.:1.)*(deriv?i:1.)/fac(2*i+k);
        return a;
    }();
    P r;
    for(int i=n;i>=(deriv?1:0);--i){
        P a(coefficients[i]);
        a.e=std::abs(a.c)*pad;
        r=r*z+a;
    }
    // |z| <= 4.  First omitted term <= 4^13 / 27!, also for k=1.
    r.e=r.e*up+1.e-18;
    return r;
}
struct Stump {
    P f1,f2,f3;
    Stump(const P&s,const P&z){
        require(z.mag()<=4,"series");
        f1=s*stump<1>(z); f2=s*s*stump<2>(z); f3=s*s*s*stump<3>(z);
    }
};
struct Orbit {
    Vec x,v; // initial position, initial velocity times T
    P r,ir,m,k,h,b;
    Orbit(const Vec&x,const Vec&v,const P&r,const P&m)
        :x(x),v(v),r(r),ir(inv(r)),m(m),k(m*ir*2-dot(v,v)),h(dot(x,v)),b(m-r*k){}
    P time(const P&s,const Stump&f)const{return r*s+h*f.f2+b*f.f3;}
    P radius(const Stump&f)const{return r+h*f.f1+b*f.f2;}
    Vec shift(const P&t,const Stump&f)const{return v*(t-m*f.f3)-x*(m*ir*f.f2);}
};
struct Flight {Vec x,v;P r,t,m;Vec base;}; // base is parent displacement, not absolute
struct Sky {P x,y;Vec jx,jy;P tau,s;Vec pos,jz;};
inline P extra(const Vec&y){
    // Solve the difference of norms without subtracting nearly equal numbers.
    P a=2*D*y.z+dot(y,y);
    return a/(root(D*D+a)+D);
}
inline Vec parent(const Flight&f){
    Orbit q(f.x,f.v,f.r,f.m);
    P s=q.ir.guess();
    for(int i=0;i<5;++i){
        Stump z(s,q.k*s*s);
        s=(s+(1.-q.time(s,z))/q.radius(z)).guess();
    }
    P e=q.time(s,Stump(s,q.k*s*s))-1.;
    require(e.mag()<.000999,"parent anomaly");
    s.e=up*e.mag()/RMIN+tiny;
    return q.shift(1.,Stump(s,q.k*s*s));
}
inline Sky sky(const Flight&f,const P&beta,const Vec&u){
    Orbit q(f.x,f.v+u,f.r,f.m*(1.-beta));
    P s=q.ir.guess(),t(1.);
    P ic=inv(f.t*C).guess();
    for(int i=0;i<6;++i){
        Stump z(s,q.k*s*s);
        t=(1.-extra(q.shift(t,z)-f.base)*ic).guess();
        s=(s+(t-q.time(s,z))/q.radius(z)).guess();
    }
    {
        Stump z(s,q.k*s*s);
        P estimate=q.time(s,z);
        require((estimate-1.).mag()<.000999&&(t-1.).mag()<.000999,"emission");
        double k=(estimate-t).mag();
        double h=((t-1.)*C*f.t+extra(q.shift(t,z)-f.base)).mag()/(C*f.t.lo());
        t.e=(h+2*VMAX*k/C)*up/(1-VMAX/C)+tiny;
        s.e=(t.e+k)*up/RMIN+tiny;
    }
    P zz=q.k*s*s;
    Stump z(s,zz);
    P f2k=s*s*s*s*stump<2,true>(zz),f3k=s*s*s*s*s*stump<3,true>(zz);
    P ri=inv(q.radius(z));
    Vec dk=q.v*(-2.);
    Vec ds=(q.x*z.f2+dk*(q.h*f2k-q.r*z.f3+q.b*f3k))*(-ri);
    Vec hf=(ds*z.f1+dk*f2k)*(-q.m*q.ir);
    Vec hg=(ds*z.f2+dk*f3k)*(-q.m);
    Vec pos=q.shift(t,z)-f.base+Vec{0.,0.,D};
    P g=t-q.m*z.f3;
    Vec vel=q.v-(q.x*(z.f1*q.ir)+q.v*z.f2)*(q.m*ri);
    P iz=inv(pos.z);
    P rx=pos.x*iz, ry=pos.y*iz;
    P taui=inv(f.t*C*norm(pos)+dot(pos,vel));
    auto row=[&](int i,const P&a) {
        Vec line=unit(i)-unit(2)*a;
        line=line-pos*(dot(line,vel)*taui);
        return (line*g+hf*dot(line,q.x)+hg*dot(line,q.v))*(D*iz);
    };
    return Sky{rx*ARC,ry*ARC,row(0,rx),row(1,ry),t,s,pos,row(2,0.)*(pos.z*(1./D))};
}
inline Vec correction(const Sky&a,const Vec&n){
    Vec u=tangent(a.jx,n),v=tangent(a.jy,n);
    P m=dot(u,u),b=dot(u,v),d=dot(v,v);
    P x=MX-a.x,y=MY-a.y;
    return (u*(d*x-b*y)+v*(m*y-b*x))*(inv(m*d-b*b)*(D/ARC));
}
