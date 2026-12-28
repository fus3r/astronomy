"""No orbit model. If bodies left one point at one time in one plane, their offsets at two dates are related by one 2 x 2 matrix.
Four bodies give 8 numbers per date for 4 unknowns. Compare with wrong matchings and with the bodies released at other times."""
from gibsix import *
import gibpredict
if __name__=="__main__":
    q,F,T=setup(True);G,vis,TT=gibpredict.tracks();O={k:TT[k] for k in ('A','B','C','F1','F2','F3','F4','F5')};O['F6']={v:x[0] for t in (T['15','E'],T['17','K'],T['18','g']) for v,x in t.items()}
    def test(S,show=False):
        out=[]
        for v in ('idaq01','idaq02','idnt04','idnta2','idnta3'):
            s=[k for k in S if v in O[k]]
            if len(s)<3:continue
            X=np.array([O[k]['icxa01'] for k in s]);Y=np.array([O[k][v] for k in s]);K,*_=np.linalg.lstsq(X,Y,rcond=None);R=Y-X@K;dof=2*len(s)-4;H=X@np.linalg.pinv(X);lev=np.clip(1-np.diag(H),1e-9,None);out.append((v,len(s),dof,np.sqrt((R**2).sum()/dof)*1000,K))
            if show:print(' ',v,'bodies',s,'scatter per coordinate (mas)',round(out[-1][3],1),'matrix',K.T.round(4).tolist())
        return out
    print('A, F2, F5, F6');r=test(['A','F2','F5','F6'],True);print('with F1 and F3');test(['A','F1','F2','F3','F5','F6'],True);print('with all but C');test(['A','B','F1','F2','F3','F4','F5','F6'],True)
    # three known points and every other source in 2017 or 2018: how special are the four
    names=['A','F1','F2','F3','F4','F5','F6','B','C'];res=[]
    for S in itertools.combinations(names,4):
        a=test(S);w=sum(x[2] for x in a);res.append((np.sqrt(sum(x[2]*x[3]**2 for x in a)/w),S))
    res.sort();print('\nbest sets of four (rms mas):');[print('  ',round(a,1),s) for a,s in res[:12]];print('   median of all',round(np.median([a for a,s in res]),1),'of',len(res))
