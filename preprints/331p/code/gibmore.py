"""Refine the faint members and the letters O, H = Q and L by maximising the summed signal, and predict July 2018. Reads no July image."""
from gibdeep import *
import gibdeep
from scipy.optimize import minimize
def smooth(M):
    for m in M:m['f']=np.nan_to_num(m['z'],nan=0.);m['ok']=np.isfinite(m['z']).astype(float)
    return M
def val(m,e,n):
    s=e*m['u'][0]+n*m['u'][1];p=-e*m['u'][1]+n*m['u'][0];c=[[(p+HALF)/SC],[(s-m['s0'])/SC]];ok=ndi.map_coordinates(m['ok'],c,order=1,cval=0.)[0];return (ndi.map_coordinates(m['f'],c,order=1,cval=0.)[0]/ok if ok>.5 else np.nan)
def total(F,M,v,t):
    P=np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(t));z=np.array([val(m,*(P[F.V.index(k)]@v)) for k,m in zip(V9,M)]);ok=np.isfinite(z);return (WT[ok]*z[ok]).sum()/np.sqrt((WT[ok]**2).sum()),z,P
def refine(F,M,v0,t,n=None):
    if n is None:
        f=lambda x:-total(F,M,x[:3]*[1,.1,.3],x[3])[0];r=minimize(f,[v0[0],v0[1]/.1,v0[2]/.3,t],method='Nelder-Mead',options=dict(initial_simplex=np.array([[v0[0],v0[1]/.1,v0[2]/.3,t]]+[[v0[0]+a,(v0[1]+b)/.1,(v0[2]+c)/.3,t+d] for a,b,c,d in ((.2,0,0,0),(0,.01,0,0),(0,0,.1,0),(.1,0,0,6))]),xatol=1e-3,fatol=1e-4,maxiter=800));v,t=r.x[:3]*[1,.1,.3],r.x[3]
    else:
        g=lambda x:np.array([x[0],x[1]*.1,(n[0]*x[0]+n[1]*x[1]*.1)/(-n[2])]);r=minimize(lambda x:-total(F,M,g(x),t)[0],[v0[0],v0[1]/.1],method='Nelder-Mead',options=dict(initial_simplex=np.array([[v0[0],v0[1]/.1],[v0[0]+.15,v0[1]/.1],[v0[0],v0[1]/.1+.1]]),xatol=1e-3,fatol=1e-4));v=g(r.x)
    return v,t
if __name__=="__main__":
    F,O=load_obs();M=smooth(mask(maps(),F,O));n=np.array([.2926,.0339,-1.]);t=day('2011-06-19');K=Stack(F,n,t,vr=(-24,14,.07),vt=(-9,13,.005));h=K.run(M,lim=5.8);L=[m['L'] for m in M];rows=[]
    def row(k,kind,v,t):
        Z,z,P=total(F,M,v,t);d=dict(name=k,kind=kind,Z=Z,release=iso(t),vr=v[0],vt=v[1],vn=v[2])
        for tag,i in (('15',0),('17',3),('18',5)):x=P[F.V.index(V9[i])]@v;u=M[i]['u'];d['f'+tag]=(x@u)/L[i];d['p'+tag]=-x[0]*u[1]+x[1]*u[0]
        for w in ('idnt54','idnt55'):x=P[F.V.index(w)]@v;d['e_'+w],d['n_'+w]=x
        d['each']=' '.join('%.1f'%a for a in z);return d
    for q in h:
        v,_=refine(F,M,q['v'],t,n);d=row('',"family",v,t)
        if d['Z']>6:rows.append(d)
    rows=sorted(rows,key=lambda d:-d['Z']);u=[]
    for d in rows:
        if all(max(abs(d['f15']-a['f15'])*21,abs(d['p15']-a['p15']))>.1 for a in u):d['name']=f'N{len(u)+1}';u.append(d)
    for k,v,d in (('O',(3.9,-1.4,1.1),'2011-05-15'),('H=Q',(12.6,5.0,3.9),'2011-08-01'),('L',(.4,1.5,.3),'2011-09-01'),('L2',(1.2,1.5,.2),'2011-05-15')):
        v,s=refine(F,M,np.array(v),day(d));u.append(row(k,'own date',v,s))
    r=pd.DataFrame(u);r.to_csv(root/'deep-members.csv',index=False);print(r.drop(columns=['e_idnt54','n_idnt54','e_idnt55','n_idnt55','kind']).round(2).to_string(index=False))
