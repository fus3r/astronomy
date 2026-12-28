"""Fine scan around the family with all known bodies hidden, and a search at other dates for the unlinked letters. usage: gibfine.py fine|other"""
from gibscan import *
import gibscan
def fine(a):
    t,x,y=a;K=Stack(gibscan._F,np.array([x,y,-1.]),t,vr=(-20,14,.1),vt=(-9,13,.007));h=K.run(gibscan._M,lim=5.);z=np.array([q['Z'] for q in h]);return dict(t=t,date=iso(t),x=x,y=y,n6=int((z>6).sum()),n7=int((z>7).sum()),power=float(np.clip(z-5,0,None).sum()))
def other(a):
    t,x,y=a;K=Stack(gibscan._F,np.array([x,y,-1.]),t,vr=(-20,14,.1),vt=(-9,13,.007));h=K.run(gibscan._M,lim=8.);L=[m['L'] for m in gibscan._M];o=[]
    for q in h:
        r=[]
        for v,w in zip((0,3,5),q['q']):u=gibscan._M[v]['u'];r+=[(w@u)/L[v],-w[0]*u[1]+w[1]*u[0]]
        o.append((iso(t),round(x,2),round(float(q['Z']),1),np.round(q['G'],1).tolist(),np.round(r,2).tolist(),np.round(q['v'],1).tolist(),' '.join('%.0f'%b for b in q['z'])))
    return o
if __name__=="__main__":
    T0=day('2011-06-19');X,Y=.2926,.0339
    with ProcessPoolExecutor(5,initializer=init) as ex:
        if sys.argv[1]=='fine':
            J=[(T0+d,X,Y) for d in np.arange(-24,25,2.)]+[(T0,x,Y) for x in np.arange(.20,.40,.01)]+[(T0,X,y) for y in np.arange(-.12,.19,.02)];r=pd.DataFrame(ex.map(fine,J,chunksize=2));r.to_csv(root/'scan-fine.csv',index=False)
            print(r.iloc[:25][['date','n6','n7','power']].round(1).to_string(index=False));print(r.iloc[25:45][['x','n6','n7','power']].round(2).to_string(index=False));print(r.iloc[45:][['y','n6','n7','power']].round(2).to_string(index=False))
        else:
            for o in ex.map(other,[(day(d),x,Y) for d in ('2011-03-20','2011-04-10','2011-05-01','2011-05-15','2011-06-01','2011-07-15','2011-08-01','2011-09-01','2011-10-15','2012-01-01','2012-03-30') for x in (.1,.2926,.5)]):
                for q in o:print(*q)
