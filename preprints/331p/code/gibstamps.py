"""Images of the ten new fragments, added over all eleven visits along their orbits. Writes gibbs/stamps.npz. usage: gibstamps.py"""
from gibfinal import *
if __name__=="__main__":
    F=gibpull.setup()['F'];M=maps11();N=pd.read_csv(root/'final-search.csv');N=N[(N.Z>6)&~((abs(N.f15+.19)<.02)&(abs(N.p15-.12)<.05))].reset_index(drop=True);mu=GK*RHO*1e9*VOL;h=30;out=[];ctl=[];rng=np.random.default_rng(4);yy,xx=np.mgrid[-h:h+1,-h:h+1]
    def add(v,ds,flip):
        S=fly(DATE,v,mu);num=np.zeros(yy.shape);den=np.zeros(yy.shape)
        for i,(k,m) in enumerate(zip(V11,M)):
            e,n=F.geo['plane'][F.V.index(k)].reshape(2,6)@S;s=e*m['u'][0]+n*m['u'][1]+ds[i];p=(-e*m['u'][1]+n*m['u'][0])*flip[i];x=(s-m['s0'])/SC+xx;y=(p+HALF)/SC+yy;ok=np.isfinite(m['z']);a=ndi.map_coordinates(np.where(ok,m['z'],0),[y,x],order=1,cval=0);b=ndi.map_coordinates(ok*1.,[y,x],order=1,cval=0);g=b>.5;num+=np.where(g,WT11[i]*a/np.maximum(b,.5),0);den+=np.where(g,WT11[i]**2,0)
        return num/np.sqrt(np.maximum(den,1e-9))
    for r in N.itertuples():
        v=np.array([r.vr,r.vt,r.vn]);out.append(add(v,np.zeros(11),np.ones(11)));ds=np.zeros(11)
        for g in GR11:ds[g]=rng.uniform(.8,3)*rng.choice([-1,1])
        ctl.append(add(v,ds,np.ones(11)))
    np.savez_compressed(root/'stamps.npz',stamps=np.array(out,dtype='f4'),moved=np.array(ctl,dtype='f4'),Z=N.Z,cell=SC);print(len(out),[round(float(a[h-3:h+4,h-3:h+4].max()),1) for a in out],[round(float(a[h-3:h+4,h-3:h+4].max()),1) for a in ctl])
