// Kepler orbit search on relative astrometry. Units days, km and milliarcsec.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <cassert>
using namespace std;
const double TWOPI=6.283185307179586, BASE=650., G=6.67430e-20;
struct V{
    double x,y,z;
    V operator+(V v)const{return {x+v.x,y+v.y,z+v.z};}
    V operator-(V v)const{return {x-v.x,y-v.y,z-v.z};}
    V operator*(double s)const{return {s*x,s*y,s*z};}
    V cross(V v)const{return {y*v.z-z*v.y,z*v.x-x*v.z,x*v.y-y*v.x};}
    double dot(V v)const{return x*v.x+y*v.y+z*v.z;}
    double norm()const{return sqrt(dot(*this));}
};
ostream& operator<<(ostream& o,V v){return o<<v.x<<","<<v.y<<","<<v.z;}
struct Datum{double t,y[2];V pr[2];};
struct Fit{double f,e,m; V a,b;};
struct Sample{double chi;Fit s;};
bool cmp(Sample a,Sample b){return a.chi<b.chi;}
double sq(double x){return x*x;}
constexpr int N=7;
struct Ecc{
    double x,y,xm,ym,xe,ye;
    Ecc(double mean,double e){
        double m=remainder(mean,TWOPI),a=m+.85*e*copysign(1.,m);
        for (int k=0;k<15;k++){
            double d=(a-m-e*sin(a))/(1.-e*cos(a));
            a-=d;if(abs(d)<2e-13)break;
        }
        assert(abs(a-e*sin(a)-m)<5e-12);
        double s=sin(a),c=cos(a),g=sqrt(1.-e*e),h=1./(1.-e*c);
        x=c-e; y=g*s;
        xm=-s*h; ym=g*c*h;
        xe=-1.+xm*s; ye=-e*s/g+ym*s;
    }
};
struct Normal{
    double P[N][N+1]={};
    void add(double *d,double r){
        for(int i=0;i<N;i++){for(int j=0;j<N;j++)P[i][j]+=d[i]*d[j];P[i][N]+=d[i]*r;}
    }
    void solve(double lam,double delta[])const{
        auto b=*this;
        auto& m=b.P;
        for(int i=0;i<N;i++)m[i][i]+=lam*(m[i][i]+1.);
        for(int i=0;i<N;i++){
            for(int j=i+1;j<N;j++){
                double v=m[j][i]/m[i][i];
                for(int l=i+1;l<=N;l++)m[j][l]-=v*m[i][l];
            }
        }
        for(int i=N-1;i>=0;i--){
            double r=m[i][N];
            for(int j=i+1;j<N;j++)r-=m[i][j]*delta[j];
            delta[i]=r/m[i][i];
        }
    }
};
double loss(Fit s,const vector<Datum>& d,Normal* a=nullptr,bool circular=false){
    double chi=0;
    for(auto& u:d){
        Ecc k(TWOPI*s.f*u.t+s.m,s.e);V v=s.a*k.x+s.b*k.y;
        V dm=s.a*k.xm+s.b*k.ym,de=s.a*k.xe+s.b*k.ye;
        for(int j=0;j<2;j++){
            auto z=u.pr[j];
            double val=v.dot(z),r=u.y[j]-val;chi+=r*r;
            if(a){
                V g=v.cross(z);double du=dm.dot(z);
                double l[]={du*u.t*TWOPI,circular?0.:de.dot(z),circular?0.:du,val,g.x,g.y,g.z};
                a->add(l,r);
            }
        }
    }
    return chi;
}
Fit update(Fit s,double d[]){
    double l=max({1.,abs(d[0])/.4,abs(d[1])/.3,abs(d[2])/.8,abs(d[3])/.5,
                       hypot(d[4],d[5],d[6])/.8});
    for(int i=0;i<N;i++)d[i]/=l;
    s.f+=d[0];s.e=clamp(s.e+d[1],-.975,.975);s.m+=d[2];
    V w={d[4],d[5],d[6]};
    double t=w.norm(),c=cos(t),q=t>1e-8?sin(t)/t:1.,b=t>1e-8?(1.-c)/sq(t):.5;
    auto rot=[&](V v){return (v*c+w.cross(v)*q+w*(b*w.dot(v)))*exp(d[3]);};
    s.a=rot(s.a);s.b=rot(s.b);
    return s;
}
Sample refine(Fit s,const vector<Datum>& d,bool circular){
    double lam=.003;Normal a;
    double v=loss(s,d,&a,circular);
    for(int k=0;k<110;k++){
        double ds[N];a.solve(lam,ds);
        Fit u=update(s,ds);double w=loss(u,d);
        if(u.f>0.01 && w<v){
            s=u;double old=v;v=w;
            if(old-v<1e-10*(1.+v))break;
            lam=max(lam*.3,1e-13);a=Normal();loss(s,d,&a,circular);
        }else{lam*=6.;if(lam>1e11)break;}
    }
    if(s.e<0){s.e*=-1;s.m+=TWOPI*.5;s.a=s.a*(-1);s.b=s.b*(-1);}
    s.m=remainder(s.m,TWOPI);
    return {v,s};
}
double mass(Fit s){return sq(TWOPI*s.f/(BASE*86400.))*pow(s.a.norm(),3.)/G*1e-18;}
vector<Datum> load(const char* filename){
    ifstream is(filename);int n;is>>n;assert(n>=4);
    vector<Datum> d(n);
    for(auto& u:d){
        is>>u.t>>u.y[0]>>u.y[1];for(V& v:u.pr)is>>v.x>>v.y>>v.z;
    }
    assert(is);return d;
}
// For fixed period, anomaly and eccentricity, solve the two projected basis
// vectors. The largest singular value of the 2-by-2 matrix is the semimajor
// axis. There are two completions out of the sky plane. Re-evaluate the
// projection corrections twice for an initial estimate. The final fit uses
// the exact direction of every individual measurement in three dimensions.
void add_trial(vector<Sample>& heap,Sample s,int top){
    if(!isfinite(s.chi)||s.chi>5.e4)return;
    if(heap.size()>=top){
        if(s.chi>=heap.front().chi)return;
        pop_heap(heap.begin(),heap.end(),cmp);heap.pop_back();
    }
    heap.push_back(s);push_heap(heap.begin(),heap.end(),cmp);
}
void seed(const vector<Datum>& d,double f,double e,double mean,vector<Sample>& heap,int top){
    int n=d.size();double xx=0,yy=0,xy=0,coord[64][2];assert(n<=64);
    for(int i=0;i<n;i++){
        Ecc k(TWOPI*f*d[i].t+mean,e);
        double x=k.x,y=k.y;
        xx+=x*x;xy+=x*y;yy+=y*y;
        coord[i][0]=x;coord[i][1]=y;
    }
    double det=xx*yy-xy*xy;if(det<1e-8)return;
    V sum_x={0,0,0},sum_y={0,0,0};
    for(int i=0;i<n;i++){
        auto u=d[i];V r={u.y[0]/u.pr[0].x,u.y[1]/u.pr[1].y,0};
        sum_x=sum_x+r*coord[i][0];sum_y=sum_y+r*coord[i][1];
    }
    Fit s{f,e,mean,(sum_x*yy-sum_y*xy)*(1./det),(sum_y*xx-sum_x*xy)*(1./det)};
    // Continue by mirror. Use whichever missing coordinate has larger magnitude.
    for(int dir:{-1,1}){
        Fit z=s;
        for(int round=0;round<=2;round++){
            if(round>0){
                V a={0,0,0},b={0,0,0};
                for(int i=0;i<n;i++){
                    auto u=d[i];V v=z.a*coord[i][0]+z.b*coord[i][1];
                    V r={(u.y[0]-v.dot(u.pr[0]))/u.pr[0].x+v.x,(u.y[1]-v.dot(u.pr[1]))/u.pr[1].y+v.y,0};
                    a=a+r*coord[i][0];b=b+r*coord[i][1];
                }
                z.a=(a*yy-b*xy)*(1./det);z.b=(b*xx-a*xy)*(1./det);
            }
            double aa=z.a.dot(z.a),bb=z.b.dot(z.b),ab=z.a.dot(z.b);
            double scale=.5*(aa+bb+hypot(aa-bb,2*ab));
            if(aa<=bb){
                z.a.z=dir*sqrt(max(0.,scale-aa));z.b.z=z.a.z==0?0:-ab/z.a.z;
            }else{
                z.b.z=dir*sqrt(max(0.,scale-bb));z.a.z=z.b.z==0?0:-ab/z.b.z;
            }
        }
        double a=z.a.norm();
        if(a<=650||a>=1e5||mass(z)>400||mass(z)<.015)continue;
        double chi=0;
        for(int i=0;i<n;i++){
            V v=z.a*coord[i][0]+z.b*coord[i][1];
            for(int j=0;j<2;j++)chi+=sq(v.dot(d[i].pr[j])-d[i].y[j]);
        }
        add_trial(heap,{chi,z},top);
    }
}
#ifndef TWIN_LIBRARY
int main(int argc,char** argv){
    if(argc!=9){cerr<<"inputs output fmin fmax density labels cutoff mode(0 both,1 circ,2 ell)\n";return 1;}
    auto d=load(argv[1]);ofstream os(argv[2]);
    int lo=atoi(argv[3]),hi=atoi(argv[4]),k=atoi(argv[5]),ns=atoi(argv[6]);
    double cut=atof(argv[7]);int mode=atoi(argv[8]);
    os<<"swap,circ,seed,loss,freq,ecc,mean,ax,ay,az,bx,by,bz\n"<<setprecision(16);
    for(int mask=0;mask<ns;mask++){
        auto obs=d;
        for(int i=0;i<(int)obs.size()-1;i++)if(mask&(1<<i))for(double& y:obs[i].y)y*=-1;
        long trials=0,good=0;
        for(int h=lo;h<hi;h++){
            vector<Sample> candidates[5];
            for(int j=0;j<k;j++){
                double f=h+(j+.5)/k;
                if(mode!=2)seed(obs,f,0.,0.,candidates[0],14);
                if(mode==1)continue;
                for(int t=1;t<=9;t++){
                    int m=3*k;
                    for(int i=0;i<m;i++)seed(obs,f,.1*t,TWOPI*(i+.33)/m,candidates[1+(t-1)*4/9],max(3,k/2));
                }
            }
            for(int c=0;c<5;c++)for(auto& u:candidates[c]){
                trials++;
                auto a=refine(u.s,obs,c==0);
                if(a.chi>cut||!isfinite(a.chi))continue;
                auto& z=a.s;
                if(z.a.norm()*(1.-z.e)<60.||mass(z)>200.||mass(z)<.05)continue;
                os<<mask<<","<<(c==0)<<","<<u.chi<<","<<a.chi<<","<<z.f<<","<<z.e<<","<<z.m<<","<<z.a<<","<<z.b<<"\n";
                good++;
            }
        }
        os.flush();cout<<"label "<<mask<<"  starts "<<trials<<" within loss "<<cut<<"  "<<good<<endl;
    }
}
#endif
