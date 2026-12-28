"""Predict the error of the spectral gain from catalogue quantities only, to choose what to download."""
from rvstest import *
from fullscore import orbits
i=pd.read_csv(D/'survey-info.csv').set_index('source_id'); d=pd.read_csv(D/'rvs-dev.csv').set_index('key'); k=pd.read_csv(D/'keys.csv').set_index('key').source_id
d['Grvs']=[i.grvs_mag.get(k[x],np.nan) for x in d.index]; d['col']=[i.bp_rp.get(k[x],np.nan) for x in d.index]
u=d[d.Grvs.notna()]; A=np.column_stack([np.ones(len(u)),u.Grvs-10,(u.Grvs-10)**2,u.col-1]); c,*_=np.linalg.lstsq(A,np.log(u.ey),rcond=None); print('ln ey fit',c.round(3),'scatter',np.std(np.log(u.ey)-A@c).round(2))
u=u.assign(ratio=u.e_best/(u.ey/(u.xsd*np.sqrt(u.n)))); print('error / simple prediction',u.ratio.describe(percentiles=[.16,.5,.84]).round(2).to_dict())
t=orbits(); t=t[t.main].copy(); t['Grvs']=t.source_id.map(i.grvs_mag).fillna(t.source_id.map(i.external_apparent_grvs)); t['n']=t.source_id.map(i.rv_nb_transits)
rng=np.random.default_rng(3); tt=rng.uniform(-2.7,2.7,400); X=[]
for o in t.itertuples(index=False):
    if not np.isfinite([o.inclination,o.arg_periastron,o.t_periastron,o.eccentricity]).all(): X.append(np.nan); continue
    v=doppler(o,tt); X.append(np.std((v*v/4)/(1+(v/70)**2)))
t['xsd']=X; t['ey']=np.exp(c[0]+c[1]*(t.Grvs-10)+c[2]*(t.Grvs-10)**2+c[3]*(t.bp_rp-1)); t['e_pred']=u.ratio.median()*t.ey/(t.xsd*np.sqrt(t.n.clip(lower=1)*.9))
t['cool']=t.bp_rp>1.8
for lim in [.05,.1,.13,.2,.3]: print('e_pred <',lim,int((t.e_pred<lim).sum()),t[t.e_pred<lim].groupby('population').size().to_dict(),'cool',int((t.e_pred<lim)[t.cool].sum()))
for key in ['Gaia-ASOI-00027','Gaia-ASOI-00623','Gaia-ASOI-00839','Gaia-ASOI-00894']: r=t[t.key==key].iloc[0]; print(key,'Grvs',round(r.Grvs,2),'n',r.n,'xsd',round(r.xsd,1),'e_pred',round(r.e_pred,2))
t[['source_id','key','population','Grvs','n','xsd','ey','e_pred','cool','two','phot_g_mean_mag']].sort_values('e_pred').to_csv(D/'rvs-power.csv',index=False)
