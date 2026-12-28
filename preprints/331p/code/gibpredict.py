"""Fix the five linked fragments and predict them in visits that have not been searched. Writes gibbs/tracks.csv and gibbs/track-predictions.csv."""
from gibchain import *
SIG0=.012
NAMES={'F1':(.82,.81,.93),'F2':(1.07,1.09,1.00),'F3':(1.48,1.46,1.60),'F4':(.55,.75,.66),'F5':(-.31,-.26,-.60)}
def near(q,v,f,known=''):
    a=q[(q.visit==v)&(q.id==known)].copy();a['d']=abs(a.f-f);a=a.sort_values('d');return a.iloc[0]
def tracks():
    q=table();vis=q.groupby('visit').jd.first().to_dict();ref=pd.read_csv(root/'per-frame.csv');ref=ref[(ref.model=='direct')&(ref.which=='full')].groupby('visit').jd.mean()
    for v in ('icxa02','idnt06','idnt54','idnt55','if6w01','if6w02'):vis[v]=ref[v]
    g=Geometry();F=Fit(g,vis);a0,b0=groups(q,MID,2),groups(q,NEW,2);T={}
    for k,(x,y,z) in {**NAMES,'A':(1.,1.,1.),'B':(.2,.196,.229),'C':(.226,.237,.258)}.items():
        id_=k if k in 'ABC' else '';o={}
        r=near(q,'icxa01',x,id_);o['icxa01']=np.array([r.e,r.n])
        for G,f in ((a0,y),(b0,z)):
            c=[h for h in G if (set(h.id)-{''}==({id_}-{''}))];h=min(c,key=lambda h:abs(h.f.mean()-f)+(0 if k!='F2' else (h.p.mean()<.05)*9*(f==1.)))
            for r in h.itertuples():o[r.visit]=np.array([r.e,r.n])
        T[k]=o
    return F,vis,T
if __name__=="__main__":
    F,vis,T=tracks();rows=[];pr=[];tot={}
    for k,o in T.items():
        r=fit(F,o,SIG0);w=window(F,r,4.);w1=window(F,r,1.);tot[k]=r['curve'];print(k,'detections',len(o),'chi2',round(r['chi2'],1),'dof',2*len(o)-4,'release',iso(r['t']),'95%',iso(w[0]),iso(w[1]),'speed',round(np.linalg.norm(r['v']),1),'v',r['v'].round(1))
        rows.append(dict(fragment=k,n=len(o),chi2=r['chi2'],release=iso(r['t']),lo68=iso(w1[0]),hi68=iso(w1[1]),lo95=iso(w[0]),hi95=iso(w[1]),speed=np.linalg.norm(r['v']),vr=r['v'][0],vt=r['v'][1],vn=r['v'][2],visits=' '.join(o)))
        # spread of the prediction over all release times the data allow
        W=np.exp(-.5*(r['curve']-r['score']));W/=W.sum()
        for v in ('icxa02','id3f01','idnt04','idnta2','idnta3','idnt06','idnt54','idnt55','if6w01','if6w02'):
            i=F.V.index(v);P=np.einsum('tij,tj->ti',F.M[:,i],r['vs']);m=W@P;C=np.einsum('t,ti,tj->ij',W,P-m,P-m)
            H=np.einsum('tij,tik->tjk',*(2*[F.M[:,[F.V.index(x) for x in o]].reshape(len(F.T),-1,3)/SIG0]))+np.eye(3)/400;C=C+np.einsum('t,tij,tjk,tlk->il',W,F.M[:,i],np.linalg.inv(H),F.M[:,i]);pr.append(dict(fragment=k,visit=v,e=m[0],n=m[1],se_e=C[0,0]**.5,se_n=C[1,1]**.5,rho=C[0,1]/np.sqrt(C[0,0]*C[1,1])))
    pd.DataFrame(rows).to_csv(root/'tracks.csv',index=False);p=pd.DataFrame(pr);p.to_csv(root/'track-predictions.csv',index=False)
    print(p[p.visit.isin(['idnt54','idnt55','icxa02','idnt06','if6w01','if6w02'])].round(3).to_string(index=False))
    # one common date
    for S in (['A','F1','F2','F3','F5'],['F1','F2','F3','F5'],['A','F1','F2','F3','F4','F5'],['A','B','F1','F2','F3','F5']):
        c=sum(tot[k] for k in S);j=int(np.argmin(c));free=sum(tot[k].min() for k in S);ok=F.T[c<c.min()+4];print('common date',S,iso(F.T[j]),'95%',iso(ok.min()),iso(ok.max()),'cost of one date',round(c.min()-free,1),'for',len(S)-1,'fewer dates')
