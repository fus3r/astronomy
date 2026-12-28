// Independent verification of the final rounded comparison, in knot units.
// Requires binary64 round-to-nearest, gradual underflow and correctly rounded
// +, -, *, /, sqrt. Compile without contraction or fast-math optimizations.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cfenv>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace std;

static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
#ifdef __FAST_MATH__
#error Disable fast math
#endif
inline void demand(bool ok,const char* why){if(!ok)throw runtime_error(why);}
inline double down(double x){return nextafter(x,-numeric_limits<double>::infinity());}
inline double up(double x){return nextafter(x,numeric_limits<double>::infinity());}

struct I {
    double l,h;
    I():l(0),h(0){}
    I(double a):l(a),h(a){}
    I(double a,double b):l(a),h(b){}
    double mid()const{return l+(h-l)*.5;}
    double mag()const{return max(abs(l),abs(h));}
    void join(I t){l=min(l,t.l);h=max(h,t.h);}
};
inline I frac(int a,int b){
    double t=double(a)/b;
    return {down(t),up(t)};
}
inline I range(int a,int b,int den){return {frac(a,den).l,frac(b,den).h};}
inline I operator+(I a,I b){return {down(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b){return {down(a.l-b.h),up(a.h-b.l)};}
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator*(I a,I b){
    double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
    return {down(min(min(x,y),min(z,w))),up(max(max(x,y),max(z,w)))};
}
inline I inv(I a){
    demand(a.l>0,"positive denominator");
    return {down(1./a.h),up(1./a.l)};
}
using Box=array<I,6>;
struct Function {
    // At knots 1 + i/5. Integers and their first differences times five
    // are exactly representable. Interpolate between adjacent integers.
    array<int,43> w;
    int slope(int i)const{return 5*(w[i+1]-w[i]);}
    I line(int i,I x)const{return I(w[i])+I(w[i+1]-w[i])*(5.*(x-1.)-i);}
    void bounds(I x,I&val,I&grad)const{
        I r=5.*(x-1.);
        if(r.h<0||r.l>42){val=grad=0.;return;}
        int first=max(0,int(floor(r.l))-1),last=min(41,int(floor(r.h)));
        val={1.e100,-1.e100};grad=val;
        for(int i=first;i<=last;++i){
            I part(max(double(i),r.l),min(double(i+1),r.h));
            if(part.l>part.h)continue;
            val.join(I(w[i])+I(w[i+1]-w[i])*(part-i));
            grad.join(slope(i));
        }
        if(r.l<=0||r.h>=42){val.join(0);grad.join(0);}
        demand(val.l<=val.h && grad.l<=grad.h,"knot");
        val.l=max(0.,val.l);
    }
    void read(bool side){
        for(int&v:w){
            demand(bool(cin>>v),"missing knot");
            demand(v>=(side?0:-10000001)&&v<=10000001,"knot range");
        }
        demand(w[0]==0&&w[42]==0&&(!side||w[1]==0),"compact support");
    }
};
struct Band { I p,q,v,m,M,c,C; };
Band band(int k){
    const I v0=frac(122,1000);
    if(k==0)return {range(-4,1,10000),range(999,1003,1000),I(0.,v0.h),
                     frac(1,10),frac(3,10),frac(-15,1000),frac(126,100)};
    if(k==1)return {range(-4,1,10000),range(999,1003,1000),I(v0.l,frac(269,1000).h),
                     frac(1,10),frac(1,2),frac(-15,1000),frac(36,100)};
    return {range(-20,1,1000),range(995,1615,1000),I(0.,frac(31,100).h),
            frac(3,100),frac(13,100),frac(-45,1000),frac(55,1000)};
}
struct Term {I value;Box grad;};
struct Slice {
    const Function &f,&left,&right;
    int index;
    Band r;
    I lo,hi,pivot=frac(113,100),negative=frac(-112,100);
    Slice(const Function& a,const Function& b,const Function& c,int i,Band t)
       : f(a),left(b),right(c),index(i),r(t){
        lo=r.c-r.m*frac(4263,1000);
        hi=r.C-r.M*frac(3737,1000);
    }
    template<bool Deriv>
    Term part(const Box&z,const Function&side,I a)const{
        auto [x,y,p,q,v,s]=z;
        I u=x-4.,D=inv(1.+u*v),H=v*D,delta=a-2.*y;
        I b=.5*a-.25+.5*s;
        I m=r.m+(r.M-r.m)*s;
        I g=lo+(hi-lo)*s+q*b;
        I t=(m+v*g)*D,E=delta*t,R=1.-2.*H*E;
        // For 0 < rho <= 1/32, x' = x - p*delta - (1-rho)/H
        // is below 1.2 throughout the domain. Both side curves vanish
        // there. For R <= 0 the transfer is absent by definition.
        constexpr double cut=1./1024;
        if(R.h<=cut)return {};
        bool edge=R.l<=cut;
        I rho(down(sqrt(max(cut,R.l))),up(sqrt(R.h)));
        I A=inv(rho),V=2.*E*inv(1.+rho),zeta=x-p*delta-V;
        I w,h;
        side.bounds(zeta,w,h);
        if(edge){w.join(0.);h.join(0.);}
        Term out{};
        out.value=w*A;
        if constexpr(Deriv){
            I dx=h*A;
            I e=A*A*(-h+w*H*A);
            I k=A*A*(-.5*h*V*V+w*E*A);
            out.grad={dx-k*H*H-e*H*E,2.*(p*dx-e*t),-delta*dx,e*delta*H*b,
              D*D*(k+e*delta*(g-u*m)),e*delta*D*((r.M-r.m)+v*((hi-lo)+.5*q))};
        }
        return out;
    }
    struct Stats{
        long long calls=0;
        int depth=0;
        double worst=-1e100;
    };
    void verify(Box z,Stats&out,int depth=0)const{
        demand(depth<96 && out.calls<30000000,"unresolved box");
        ++out.calls;out.depth=max(depth,out.depth);
        Term g=part<true>(z,left,pivot),h=part<true>(z,right,negative);
        I natural=f.line(index,z[0])-g.value-h.value;
        if(natural.h<=0){out.worst=max(out.worst,natural.h);return;}
        Box point;
        int axis=-1;
        double biggest=-1,pay=0.;
        bool face=false;
        for(int j=0;j<6;++j){
            double t=z[j].mid();
            demand(t>=z[j].l&&t<=z[j].h,"midpoint");
            point[j]=t;
            if(z[j].h==z[j].l)continue;
            I grad=I(j==0?f.slope(index):0)-g.grad[j]-h.grad[j];
            double d=up(max(z[j].h-t,t-z[j].l));
            double amount=up(grad.mag()*d);
            pay=up(pay+amount);
            if(grad.l>0||grad.h<0){
                z[j]=I(grad.l>0?z[j].h:z[j].l);
                face=true;
            }
            if(amount>biggest&&z[j].l<t&&t<z[j].h){biggest=amount;axis=j;}
        }
        // Mean-value bound on the ORIGINAL box. The optional monotone
        // face reduction is used only if this bound fails.
        I test=f.line(index,point[0])-part<false>(point,left,pivot).value
                    -part<false>(point,right,negative).value+pay;
        if(test.h<=0){out.worst=max(out.worst,test.h);return;}
        if(face){verify(z,out,depth+1);return;}
        demand(axis>=0,"cannot subdivide");
        Box w=z;
        z[axis].h=w[axis].l=point[axis].l;
        verify(z,out,depth+1);
        verify(w,out,depth+1);
    }
};
int main(){
    demand(fegetround()==FE_TONEAREST && up(0.)>0. && down(0.)<0.,"floating point mode");
    Function f,g,h;
    cout<<"row,index,boxes,depth,upper_in_integer_units\n"<<setprecision(17);
    for(int row=0;row<24;++row) {
        f.read(false);g.read(true);h.read(true);
        for(int i=0;i<42;++i){
            if(max(f.w[i],f.w[i+1])<=0)continue;
            demand(i>=7 && i<=37,"central support");
            Slice::Stats out;
            for(int j=0;j<3;++j) {
                Slice s(f,g,h,i,band(j));
                Box z{range(5+i,6+i,5),range(-360+25*row,-335+25*row,1000),
                    s.r.p,s.r.q,s.r.v,I(0.,1.)};
                s.verify(z,out);
            }
            demand(out.worst<=0,"comparison");
            cout<<row<<','<<i<<','<<out.calls<<','<<out.depth<<','<<out.worst<<'\n';
        }
        cout.flush();
    }
    cin>>ws;demand(cin.eof(),"unexpected trailing data");
}
