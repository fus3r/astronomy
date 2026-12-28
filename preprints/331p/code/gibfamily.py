"""One launch date and one launch plane for several bodies, against a free orbit for each.
A, F2, F5 and F6 are the four fast bodies whose own fits give mid-June 2011. usage: gibfamily.py"""
from gibplane import *
from scipy.optimize import minimize
def load_obs():
    q,F0,T=setup(True);F,vis,TT=gibpredict.tracks();o={k:(TT[k],.012) for k in ('A','B','F1','F2','F3','F4','F5')};o['F6']=({v:x[0] for t in (T['15','E'],T['17','K'],T['18','g']) for v,x in t.items()},.012);return F,o
def mats(F,ob,t):
    k=[F.V.index(v) for v in ob];return np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(t))[k].reshape(-1,3),np.concatenate([ob[F.V[i]] for i in k])
def plane(n):
    n=n/np.linalg.norm(n);a=np.cross(n,[0,1.,0]);a/=np.linalg.norm(a);return np.stack([a,np.cross(n,a)],1)
def joint(F,O,S,t,n=None):
    """chi-square of bodies S released at time t, with velocities (radial, transverse, normal at the reference date) in a plane or free."""
    c=0;V={}
    for k in S:
        ob,sig=O[k];M,y=mats(F,ob,t);B=np.eye(3) if n is None else plane(n);A=M@B/sig;x,*_=np.linalg.lstsq(A,y/sig,rcond=None);c+=((y/sig-A@x)**2).sum();V[k]=B@x
    return c,V
def best(F,O,S,flat,t0=(day('2011-06-10'),day('2011-06-28'))):
    T=np.arange(*t0,.5);r=[]
    for t in T:
        if flat:m=minimize(lambda p:joint(F,O,S,t,np.array([p[0],p[1],-1.]))[0],[.29,.03],method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-3));r.append((m.fun,t,m.x))
        else:r.append((joint(F,O,S,t)[0],t,None))
    c=np.array([x[0] for x in r]);j=int(np.argmin(c));ok=T[c<c[j]+3.84];return r[j],(ok.min(),ok.max())
if __name__=="__main__":
    from scipy.stats import chi2 as X2
    F,O=load_obs();N=basis(F.g.body,np.array([day('2011-06-19')]))[0]
    for S in (['A','F2','F5','F6'],['F2','F5','F6'],['A','F1','F2','F3','F5','F6']):
        nd=sum(2*len(O[k][0]) for k in S);free=sum(best(F,O,[k],False,(day('2011-04-15'),day('2011-09-01')))[0][0] for k in S);d1,_=best(F,O,S,False);(c2,t2,p2),w=best(F,O,S,True);m=len(S)
        n=np.array([p2[0],p2[1],-1.]);n=-n/np.linalg.norm(n);e=n@N.T if False else N.T@n;lon,lat=np.rad2deg(np.arctan2(e[1],e[0]))%360,np.rad2deg(np.arcsin(e[2]))
        print('\n',S,'data',nd);print('  own date, own direction: chi2',round(free,1),'dof',nd-4*m);print('  one date:               chi2',round(d1[0],1),'dof',nd-3*m-1,iso(d1[1]));print('  one date and one plane: chi2',round(c2,1),'dof',nd-2*m-3,iso(t2),'95%',iso(w[0]),iso(w[1]),'tilt to orbit',round(np.rad2deg(np.arccos(abs(n[2]))),1),'pole ecliptic',round(lon,1),round(lat,1))
        print('  cost of the plane',round(c2-d1[0],1),'for',m-2,'conditions, p =',round(float(X2.sf(c2-d1[0],m-2)),3),'| cost of one date',round(d1[0]-free,1),'for',m-1,'p =',f'{X2.sf(d1[0]-free,m-1):.1e}')
        for k,v in joint(F,O,S,t2,np.array([p2[0],p2[1],-1.]))[1].items():print('    ',k,'velocity in plane',np.round(v,2),'speed',round(np.linalg.norm(v),2))
