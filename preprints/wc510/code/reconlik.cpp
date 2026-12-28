// Exposure-integrated, two-star/two-silhouette log likelihood relative to no occultation.
// Each stationary site has a sorted set of projected exposure centers and per-frame velocities.
// The union of intervals per star treats mutual occultation exactly for this linear model.
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include <array>
struct Point {
    double x,y,vx,vy,w,f;
};
struct Interval {
    double l,h;
    double add(double a,double b){
        double v=std::max(0.,std::min(b,h)-std::max(a,l));
        l=a;h=b;
        return b-a-v;
    }
};
struct Work {
    double depth;
    Interval star[2];
};
struct Site {
    int begin,end;
    double low,high,margin;
};
constexpr double slope=.18;
extern "C" void scores(int n,int m,const double *data,const double *models,double *result,int per){
    std::vector<Point> obs(n);
    std::vector<Site> sites;
    std::vector<Work> work(n,Work{});
    std::vector<int> touched;
    for(int i=0;i<n;++i){
        auto r=data+7*i;
        Point p=obs[i]={r[0],r[1],r[2],r[3],r[4],r[5]};
        if(i==0||r[6]!=r[-1])sites.push_back({i,i,1e15,-1e15,0});
        auto &s=sites.back();s.end=i+1;
        double c=p.y-slope*p.x,u=.5*std::abs(p.vy-slope*p.vx);
        s.low=std::min(s.low,c-u);s.high=std::max(s.high,c+u);
        s.margin=std::max(s.margin,.5*std::abs(p.vx));
    }
    for(int iter=0;iter<m;++iter){
        auto z=models+iter*28;
        double total=0.;
        int site=0;
        for(auto &s:sites){
            for(int j=0;j<4;++j){
                auto h=z+7*j;
                double x=h[0],y=h[1],r=h[2],f=h[3],a=h[4],b=h[5],c=h[6];
                if(r<=0||f<=0)continue;
                double pos=y-slope*x;
                // Ellipse precision matrix [[a,b],[b,c]] has determinant 1.
                double w=r*std::sqrt(a+2.*slope*b+slope*slope*c);
                if(pos+w<s.low||pos-w>s.high)continue;
                double span=r*std::sqrt(c)+s.margin;
                if(obs[s.begin].x>x+span||obs[s.end-1].x<x-span)continue;
                auto it=std::lower_bound(obs.begin()+s.begin,obs.begin()+s.end,x-span,[](const Point&p,double k){return p.x<k;});
                for(;it!=obs.begin()+s.end && it->x<=x+span;++it){
                    double rx=it->x-x,ry=it->y-y;
                    double vx=it->vx,vy=it->vy;
                    double dx=a*vx+b*vy,dy=b*vx+c*vy;
                    double den=dx*vx+dy*vy;
                    double cross=rx*vy-ry*vx;
                    double discriminant=r*r*den-cross*cross;
                    if(discriminant<=0.)continue;
                    double center=-(rx*dx+ry*dy)/den;
                    double width=std::sqrt(discriminant)/den;
                    double lo=std::max(-.5,center-width),hi=std::min(.5,center+width);
                    if(hi<=lo)continue;
                    int i=int(it-obs.begin());
                    if(work[i].depth==0.)touched.push_back(i);
                    work[i].depth+=f*work[i].star[j/2].add(lo,hi);
                }
            }
            double part=0.;
            for(int i:touched){
                double d=work[i].depth;
                part+=obs[i].w*d*(obs[i].f-.5*d);
                work[i]=Work{};
            }
            touched.clear();
            if(per)result[iter*sites.size()+site]=part;
            ++site;
            total+=part;
        }
        if(!per)result[iter]=total;
    }
}
