// Quadratic Taylor enclosures for a three-dimensional box, in a monomial basis.
// Absolute arithmetic slack is proportional to the coefficient 1-norm. Compile
// without fast math. No dependency on the process-wide hardware rounding mode.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <cstdio>

inline constexpr double pad = 4e-14;
inline constexpr double up = 1+pad;
inline constexpr double tiny = 1e-270;
struct Split {const char* reason;};
inline void require(bool ok,const char* why){ if(!ok) throw Split{why}; }

struct P {
    // basis: constant, 3 first-order, 3 squares, and xy, xz, yz
    double c=0, x=0, y=0, z=0, xx=0, yy=0, zz=0, xy=0, xz=0, yz=0;
    double e=0;
    P() = default;
    P(double a):c(a){}
    static P box(double l,double h,int i) {
        P a((l+h)*.5);
        double r=(h-l)*.5;
        if(i==0)a.x=r;
        if(i==1)a.y=r;
        if(i==2)a.z=r;
        a.e=pad*(std::abs(l)+std::abs(h))+tiny;
        return a;
    }
    double lin()const{return std::abs(x)+std::abs(y)+std::abs(z);}
    double cross()const{return std::abs(xy)+std::abs(xz)+std::abs(yz);}
    double quad()const{return std::abs(xx)+std::abs(yy)+std::abs(zz)+cross();}
    double range()const{return std::abs(c)+lin()+quad()+e;}
    double mag()const{return range()*up+tiny;}
    double lo()const{
        return c-lin()-cross()-e+std::min(xx,0.)+std::min(yy,0.)+std::min(zz,0.)-pad*range()-tiny;
    }
    double hi()const{
        return c+lin()+cross()+e+std::max(xx,0.)+std::max(yy,0.)+std::max(zz,0.)+pad*range()+tiny;
    }
    P guess()const{ P a=*this;a.e=0;return a; }
    P operator-()const{
        P a;
        a.c=-c;a.x=-x;a.y=-y;a.z=-z;a.xx=-xx;a.yy=-yy;a.zz=-zz;a.xy=-xy;a.xz=-xz;a.yz=-yz;a.e=e;return a;
    }
};
inline P operator+(const P&a,const P&b){
    P r;
    r.c=a.c+b.c;r.x=a.x+b.x;r.y=a.y+b.y;r.z=a.z+b.z;
    r.xx=a.xx+b.xx;r.yy=a.yy+b.yy;r.zz=a.zz+b.zz;
    r.xy=a.xy+b.xy;r.xz=a.xz+b.xz;r.yz=a.yz+b.yz;
    r.e=(a.e+b.e+pad*(a.range()+b.range()))*up+tiny;
    return r;
}
inline P operator-(const P&a,const P&b){return a+(-b);}
inline P operator*(const P&a,double b){
    P r;
    r.c=a.c*b;r.x=a.x*b;r.y=a.y*b;r.z=a.z*b;
    r.xx=a.xx*b;r.yy=a.yy*b;r.zz=a.zz*b;r.xy=a.xy*b;r.xz=a.xz*b;r.yz=a.yz*b;
    r.e=(a.e+pad*a.range())*std::abs(b)*up+tiny;
    return r;
}
inline P operator*(double b,const P&a){return a*b;}
inline P operator*(const P&a,const P&b){
    P r;
    r.c=a.c*b.c;
    r.x=a.x*b.c+a.c*b.x;r.y=a.y*b.c+a.c*b.y;r.z=a.z*b.c+a.c*b.z;
    r.xx=a.xx*b.c+a.c*b.xx+a.x*b.x;
    r.yy=a.yy*b.c+a.c*b.yy+a.y*b.y;
    r.zz=a.zz*b.c+a.c*b.zz+a.z*b.z;
    r.xy=a.xy*b.c+a.c*b.xy+a.x*b.y+a.y*b.x;
    r.xz=a.xz*b.c+a.c*b.xz+a.x*b.z+a.z*b.x;
    r.yz=a.yz*b.c+a.c*b.yz+a.y*b.z+a.z*b.y;
    double al=a.lin(),bl=b.lin(),aq=a.quad(),bq=b.quad();
    double na=std::abs(a.c)+al+aq,nb=std::abs(b.c)+bl+bq;
    r.e=((al+aq)*bq+aq*bl+a.e*(nb+b.e)+b.e*na+pad*na*nb)*up+tiny;
    return r;
}
inline P sqr(const P&a){return a*a;}
inline P inv(const P&a){
    // Use a rational approximation and enclose it with a posteriori residuals.
    double lo=a.lo();
    require(lo>0,"denominator");
    P t=(a-P(a.c))*(1./a.c);
    P q=((1.-t+t*t)*(1./a.c)).guess();
    q.e=(1.-a*q).mag()/lo*up+tiny;
    return q;
}
inline P operator/(const P&a,const P&b){return a*inv(b);}
inline P root(const P&a){
    require(a.lo()>0,"root");
    P t=(a-P(a.c))*(1./a.c);
    P q=((1.+t*.5-t*t*.125)*std::sqrt(a.c)).guess();
    require(q.lo()>0,"root guess");
    q.e=(a-q*q).mag()/q.lo()*up+tiny;
    return q;
}
struct Vec {
    P x,y,z;
    Vec guess()const{return {x.guess(),y.guess(),z.guess()};}
    double bound()const{
        const double a=x.mag(),b=y.mag(),c=z.mag();
        return std::sqrt(a*a+b*b+c*c)*up+tiny;
    }
};
inline Vec operator+(const Vec&a,const Vec&b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline Vec operator-(const Vec&a,const Vec&b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline Vec operator*(const Vec&a,const P&b){return {a.x*b,a.y*b,a.z*b};}
inline Vec operator*(const Vec&a,double b){return {a.x*b,a.y*b,a.z*b};}
inline P dot(const Vec&a,const Vec&b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline Vec cross(const Vec&a,const Vec&b){
    return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};
}
inline Vec normal(const Vec&v){return v*inv(root(dot(v,v)));}
inline Vec tangent(const Vec&v,const Vec&n){return v-n*dot(n,v);}
inline P norm(const Vec&v){return root(dot(v,v));}
inline Vec unit(int a){return {a==0?1.:0.,a==1?1.:0.,a==2?1.:0.};}
