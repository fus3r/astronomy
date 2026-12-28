// Local response to astrometric errors from already-found period basins.
// Draws describe sensitivity. They are not posterior samples.
#define TWIN_LIBRARY
#include "twokepler.cpp"
#include <random>
struct Trial{int id,circ; Fit start;};
int main(int argc,char** argv){
    if(argc!=5){cerr<<"inputs trial_seeds output repeats\n";return 1;}
    auto data=load(argv[1]);ifstream is(argv[2]);ofstream os(argv[3]);
    vector<Trial> init;
    Trial t;Fit& s=t.start;
    while(is>>t.id>>t.circ>>s.f>>s.e>>s.m>>s.a.x>>s.a.y>>s.a.z>>s.b.x>>s.b.y>>s.b.z)init.push_back(t);
    assert(init.size()>0);
    int trials=atoi(argv[4]);
    cout<<"seeds "<<init.size()<<" repetitions "<<trials<<endl;
    os<<"rep,sigma,branch,id,circ,loss,freq,ecc,mean,ax,ay,az,bx,by,bz\n"<<setprecision(16);
    mt19937_64 g(2026122718ULL);
    // Construct two independent normals via Box-Muller on a fixed random bit sequence.
    auto sample=[&](){return ((g()>>11)+.5)/9007199254740992.;};
    for(int rep=0;rep<trials;rep++){
        auto offsets=data;
        for(auto& d:offsets){
            double r=sqrt(-2*log(sample())),u=TWOPI*sample();
            d.y[0]=r*cos(u);d.y[1]=r*sin(u);
        }
        for(double sigma: {0.75,1.5,3.0}){
            auto d=data;
            for(int i=0;i<d.size();i++)for(int j=0;j<2;j++)d[i].y[j]+=sigma*offsets[i].y[j];
            double scores[]={1e20,1e20,1e20};
            Fit best[3]{};int ids[3]{},circs[3]{};
            for(auto& t:init){
                auto q=refine(t.start,d,t.circ);
                Fit z=q.s;
                // Exploratory scale filter, not an external density measurement.
                if(mass(z)<1.12||mass(z)>15.68||z.a.norm()*(1.-z.e)<170.||!isfinite(q.chi))continue;
                double per=BASE/z.f;
                for(int k=0;k<3;k++){
                    if(k>0 && (per<12.5 || per>13.0))continue;
                    if(k==2 && !t.circ)continue;
                    if(q.chi<scores[k]){
                        scores[k]=q.chi;
                        best[k]=q.s;ids[k]=t.id;circs[k]=t.circ;
                    }
                }
            }
            for(int k=0;k<3;k++)if(scores[k]<1e20){
                auto z=best[k];
                os<<rep<<","<<sigma<<","<<k<<","<<ids[k]<<","<<circs[k]<<","<<scores[k]<<","<<z.f<<","<<z.e<<","<<z.m<<","<<z.a<<","<<z.b<<"\n";
            }
        }
        if((rep+1)%500==0){os.flush();cout<<rep+1<<endl;}
    }
}
