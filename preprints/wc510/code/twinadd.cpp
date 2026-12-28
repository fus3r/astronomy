// Refit previous four-visit seeds at an additional, potentially ambiguous epoch.
#define TWIN_LIBRARY
#include "twokepler.cpp"
int main(int argc,char** argv){
    if(argc!=4){cerr<<"observations seedfile output\n";return 1;}
    auto d=load(argv[1]);ifstream is(argv[2]);ofstream os(argv[3]);
    os<<"swap,circ,seed,loss,freq,ecc,mean,ax,ay,az,bx,by,bz\n"<<setprecision(16);
    int id,mask,circ;Fit u;
    long kept=0;
    while(is>>id>>mask>>circ>>u.f>>u.e>>u.m>>u.a.x>>u.a.y>>u.a.z>>u.b.x>>u.b.y>>u.b.z){
        for(int rev=0;rev<2;rev++){
            auto obs=d;
            for(int i=0;i<3;i++)if(mask&(1<<i))for(double& y:obs[i].y)y*=-1;
            if(rev)for(double& y:obs.back().y)y*=-1;
            auto fit=refine(u,obs,circ);
            auto& z=fit.s;
            if(!isfinite(fit.chi)||fit.chi>150.||z.a.norm()*(1.-z.e)<60.||mass(z)>200.||mass(z)<.05)continue;
            os<<mask+(rev?8:0)<<","<<circ<<","<<id<<","<<fit.chi<<","<<z.f<<","<<z.e<<","<<z.m<<","<<z.a<<","<<z.b<<"\n";
            kept++;
        }
    }
    cout<<"kept "<<kept<<endl;
}
