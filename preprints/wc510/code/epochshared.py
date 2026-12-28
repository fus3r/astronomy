"""Two catalog sources can share every transit window (a resolved pair). Their pixels are the same, so count them once:
keep the source nearer the field center, the order the plan already uses. The frozen reader refuses such files. usage: epochshared.py FIELD..."""
from epochneighborhood import *
import epochread
from epochread import *
def tidy(k):
    with field(k):
        m=pd.read_csv(D/'matched.csv').set_index('source_id').sep_deg
        for name in epochread.controls():
            if (D/(name+'.npz')).exists():continue
            tags=[];pix=[]
            for source,tab in opened(name):
                for row,y in windows(source,tab):tags.append(row);pix.append(y)
            d=pd.DataFrame(tags,columns='source_id tid sec fov row ac ccd theta pitch start flags gate sky'.split());y=np.array(pix,dtype='float64');q=d[d.duplicated(['tid','ccd'],keep=False)]
            if not len(q):continue
            s=sorted(q.source_id.unique(),key=lambda a:m[a]);drop=set()
            for t,g in q.groupby(['tid','ccd']):
                a=sorted(g.source_id,key=lambda a:m[a]);drop|=set(a[1:])
            keep=~d.source_id.isin(drop).to_numpy();print(k,name,'share windows',s,'dropped',sorted(drop),'windows shared',len(q)//2,'of',int((d.source_id==s[0]).sum()),flush=True)
            d=d[keep].reset_index(drop=True);assert not d.duplicated(['tid','ccd']).any();d.to_csv(D/(name+'.csv'),index=False);np.savez_compressed(D/(name+'.npz'),y=y[keep])
if __name__=="__main__":
    for k in sys.argv[1:]:tidy(k)
