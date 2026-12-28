// Relative motion in the aligned quadrupole potential.
// Inputs: mean azimuthal cycles per 650 days, log half-sum of apsidal
// distances in km, cos i, node, mean longitude and e cos(w), e sin(w).
// Axisymmetric shapes, spins along the orbit normal. No torques or drag.
#include <cmath>
#include <algorithm>
#include <array>
using std::cos;
using std::sin;
constexpr double pi=3.14159265358979323846, tau=2*pi;
constexpr int N=14;
struct Quadrature{
    std::array<double,N> x,w;
    Quadrature(){
        for(int i=0;i<N;i++){
            double z=cos(pi*(i+.75)/(N+.5)),p=0;
            for(int j=0;j<20;j++){
                double a=1,b=0;
                for(int l=1;l<=N;l++){double h=b;b=a;a=((2*l-1)*z*b-(l-1)*h)/l;}
                p=N*(z*a-b)/(z*z-1.);
                z-=a/p;
                if(std::abs(a/p)<1.e-16)break;
            }
            x[i]=(1.+z)*.5; w[i]=1./((1.-z*z)*p*p);
        }
    }
} static const gl;
struct Apsis{
    double a,e,g,b,h,c,it,k,ar,az,mu;
    Apsis(double a,double e,double Q,double f):a(a),e(e){
        g=std::sqrt(1-e*e);
        b=2.*Q/(2.*a*a*g*g-Q);
        h=b/(g*g);
        c=std::sqrt(1.+2.*h);
        it=clock(pi,pi)/pi;
        k=angle(pi)/pi;
        ar=f/k; az=f;
        mu=a*a*a*(1.+.5*b)*std::pow(it*tau*ar/(650.*86400.),2);
    }
    double turn(double E)const{
        return E+2.*std::atan2(e*sin(E),1.+g-e*cos(E));
    }
    double clock(double E,double v)const{
        // Integral of (1-e cos E)/sqrt(1-b/(1-e cos E)). Evaluate
        // the two leading terms exactly and integrate the remainder in v.
        double z=0.;
        for(int i=0;i<N;i++){
            double s=std::sqrt(1.-h*(1.+e*cos(gl.x[i]*v)));
            z+=gl.w[i]*(s+2.)/(2.*s*(1.+s)*(1.+s));
        }
        return E*(1.+.5*b)-e*sin(E)+b*b/g*v*z;
    }
    double angle(double v)const{
        double z=0.;
        for(int i=0;i<N;i++){
            double s=std::sqrt(1.-h*(1.+e*cos(gl.x[i]*v)));
            z+=gl.w[i]/s;
        }
        return c*v*z;
    }
    void position(double M,double &r,double &v,double &u)const{
        double m=std::remainder(M,tau),E=m+std::copysign(.85*e,m);
        for(int i=0;i<20;i++){
            double t=1.-e*cos(E);
            double diff=(clock(E,turn(E))-it*m)*std::sqrt(1.-b/t)/t;
            E-=diff;
            if(std::abs(diff)<2.e-14)break;
        }
        r=a*(1.-e*cos(E));
        v=turn(E);
        // Keep only the excess angle here to avoid subtracting large numbers.
        u=(angle(v)-v)+(k-1.)*(M-m);
    }
};
extern "C" int model(int n,const double* t,const double* x,double Q,double *p,double *out){
    double f=x[0],a=std::exp(x[1]),ic=x[2],node=x[3],w=std::atan2(x[6],x[5]);
    double mean=x[4]-w,e=std::hypot(x[5],x[6]);
    if(e>=.985||std::abs(ic)>=1.||a*(1.-e)<100.||Q>=.1*a*a*(1.-e)*(1.-e*e)||Q<0.)return 1;
    Apsis z(a,e,Q,f);
    out[0]=z.mu/6.67430e-2;
    out[1]=tau*(z.k-1.);
    out[2]=650./z.ar;
    out[3]=z.b*a;
    double r,v,u,u0;
    z.position(mean,r,v,u0);
    double c=cos(node),s=sin(node),is=std::sqrt(1.-ic*ic);
    for(int i=0;i<n;i++){
        z.position(mean+tau*z.ar*t[i],r,v,u);
        double h=w+v+(u-u0);
        double X=r*cos(h),Y=r*sin(h);
        *p++=X*c-Y*ic*s;
        *p++=X*s+Y*ic*c;
        *p++=Y*is;
    }
    return 0;
}
