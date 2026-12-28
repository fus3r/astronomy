"""Evaluate the fixed angular and width comparison in disjoint control fields."""
from epochneighborhood import *
import epochfit,epochplant
def distance(q):
    a=17.**2/8
    return ((q.base-a)/10.)**2+((q.c-a*np.cos(np.deg2rad(14.)))/12.)**2+((q.s-a*np.sin(np.deg2rad(14.)))/5.)**2
def run(k):
    if k=='original':name='field'
    else:
        name='other'
        epochfit.main(name,False)
    epochplant.cases=[('short',17.,7.,.5),('long',38.,73.,.54),('cross',34.8,100.,.55)]
    epochplant.large('agreement',6)
def records(k):
    d=pd.read_csv(D/('field-fit.csv' if k=='original' else 'other-fit.csv'))
    z=pd.read_csv(D/'planted-agreement.csv')
    assert set(d.source_id)==set(z.source_id)
    return pd.concat([d.assign(case='field',method='original'),z]).assign(region=k)
def combine_fields(sel):
    orig=pd.read_csv(D/'target13-fit.csv')
    obj=orig[orig.source_id==TARGET].iloc[0]
    print('observed',obj.amp,distance(obj))
    data=[records('original')]
    use=[]
    for k in sel:
        with field(k):
            a=records(k);data.append(a)
            if a.source_id.nunique()>=120:use.append(k)
    t=pd.concat(data)
    t['dist2']=distance(t)
    t['broad']=t.amp>=obj.amp
    t['close']=t.dist2<=distance(obj)
    t.to_csv(D/'other-regions.csv',index=False)
    if use:t=pd.concat([t,t[t.region.isin(use)].assign(region='new')])
    s=t.groupby(['region','case','method']).agg(n=('source_id','size'),atleast=('broad','sum'),asclose=('close','sum'),
        base=('base','median'),c=('c','median'),s=('s','median'),amp=('amp','median'),medianD2=('dist2','median'),d01=('dist2',lambda a:np.quantile(a,.01)),
        ru=('rms','median'),nscans=('n','median'),cond=('cond','median')).reset_index()
    s['freq']=(1+s.asclose)/(1+s.n)
    s['amprank']=(1+s.atleast)/(1+s.n)
    s.to_csv(D/'other-summary.csv',index=False)
    print(s[s['case'].eq('field')|s.region.isin(['original','new'])].round(4).to_string(index=False))
if __name__=="__main__":
    sel=[k for k in sys.argv[1:] if k in fields]
    if 'original' in sys.argv:run('original')
    if 'analyze' in sys.argv:
        for k in sel:
            with field(k):run(k)
    if 'combine' in sys.argv:combine_fields(sel)
