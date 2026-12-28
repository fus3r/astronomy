// Augment each five-epoch family by a fit at the occultation epoch.
#define TWIN_LIBRARY
#include <twokepler.cpp>
int main(int argc,char** argv){
    if(argc!=4){cerr<<"observations seedfile output\n";return 1;}
    auto d=load(argv[1]);assert(d.size()==6);ifstream is(argv[2]);ofstream os(argv[3]);
    os<<"swap,circ,seed,loss,freq,ecc,mean,ax,ay,az,bx,by,bz\n"<<setprecision(16);
    int id,mask,circ;Fit u;
    long kept=0;
    while(is>>id>>mask>>circ>>u.f>>u.e>>u.m>>u.a.x>>u.a.y>>u.a.z>>u.b.x>>u.b.y>>u.b.z){
        for(int rev=0;rev<2;rev++){
            auto obs=d;
            int bits[6]={1,2,4,0,8,16};
            int sign=mask+(rev?16:0);
            for(int i=0;i<6;i++)if(sign&bits[i])for(double& y:obs[i].y)y*=-1.;
            for(int j=-12;j<=12;j++){
                auto s=u;
                s.f+=j*.025;
                if(s.f<=0.01)continue;
                auto fit=refine(s,obs,circ);
                auto& z=fit.s;
                if(!isfinite(fit.chi)||fit.chi>70.||z.a.norm()*(1.-z.e)<60.||mass(z)>100.||mass(z)<.1)continue;
                os<<sign<<","<<circ<<","<<id<<","<<fit.chi<<","<<z.f<<","<<z.e<<","<<z.m<<","<<z.a<<","<<z.b<<"\n";
                kept++;
            }
        }
    }
    cout<<"kept "<<kept<<endl;
}
