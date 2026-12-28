"""Which of the 19 published letters are the same body? Every triple of a 2015, a 2017 and a 2018 source is fitted with one orbit
released from the primary at one time (four numbers). Letters are from Figure 2 of Jewitt et al. (2021), matched by eye to my source list."""
from gibpredict import *
import gibchain
S15={'D':(.157,-.02),'E':(0.,-.64),'F':(.552,-.33),'G':(.823,.29),'H':(1.018,.87),'I':(1.074,-.22),'J':(1.478,.32),'a':(-.313,-.73),'b':(-.170,-.70),'c':(1.694,1.00)}
S17={'O':(-.190,-.10),'K':(.043,.43),'L':(.255,-.12),'N':(.751,-.26),'M':(.807,-.20),'Q':(.934,-.44),'P':(1.089,.14),'d':(-.264,.50),'e':(1.461,-.22),'f':(1.630,-.70)}
S18={'R':(-.598,.75),'S':(.9995,.19),'g':(-.240,.64),'h':(.658,.08),'i':(.931,-.29),'j':(1.599,-.35)}
V15,V17,V18=['icxa01'],['idaq01','idaq02'],['idnt04','idnta2','idnta3']
def pick(q,V,f,p,tol=.13):
    o={}
    for v in V:
        a=q[(q.visit==v)&(q.sn>4.)];r=np.hypot((a.f-f)*a.L,a.p-p)
        if len(a) and r.min()<tol:b=a.loc[r.idxmin()];o[v]=(np.array([b.e,b.n]),b.sn)
    return o
if __name__=="__main__":
    q=table();vis=q.groupby('visit').jd.first().to_dict();g=Geometry();F=Fit(g,vis);T={}
    for nm,S,V in (('15',S15,V15),('17',S17,V17),('18',S18,V18)):
        for k,(f,p) in S.items():T[nm,k]=pick(q,V,f,p);print(nm,k,{v:round(x[1],1) for v,x in T[nm,k].items()})
    r=[]
    for a in S15:
        for b in S17:
            for c in S18:
                ob={v:x[0] for t in (T['15',a],T['17',b],T['18',c]) for v,x in t.items()};n=len(ob)
                if not (T['15',a] and T['17',b] and T['18',c]):continue
                z=gibchain.fit(F,ob,sig=.012 if not ({a,b}&{'E','K'}) else .02);r.append(dict(l15=a,l17=b,l18=c,n=2*n,dof=2*n-4,chi2=z['chi2'],release=iso(z['t']),speed=np.linalg.norm(z['v'])))
    r=pd.DataFrame(r);r['red']=r.chi2/r.dof;r=r.sort_values('red');r.to_csv(root/'letters.csv',index=False);print('triples',len(r));print(r.head(16).round(2).to_string(index=False))
    print('\nbest partner chain for each source');[print(k,'|',r[r[k]==s].head(2)[['l15','l17','l18','chi2','dof','release','speed']].round(1).to_string(index=False,header=False).replace('\n',' || ')) for k in ('l15','l17','l18') for s in sorted(r[k].unique())]
