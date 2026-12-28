"""Survey labels against the published pair catalogue of Marquart (2026). Same pixels, different method."""
from survtab import table,D
import pandas as pd,numpy as np
def cross(t):
    p=pd.read_csv(D/'gaia_pairs.csv.gz',low_memory=False,usecols=['source_id','cls','detected','rho','pa','f','dG','flag','warn','sample','nss_type'])
    j=t.merge(p.rename(columns={c:'m_'+c for c in p.columns if c!='source_id'}),on='source_id',how='left')
    j['m_state']=np.where(j.m_cls.isna()&~j.source_id.isin(p.source_id),'not in catalogue',j.m_cls.fillna('no pair found'))
    return j
if __name__=="__main__":
    pd.set_option('display.width',220);pd.set_option('display.max_rows',100)
    j=cross(table());print(pd.crosstab(j.verdict,j.m_state,margins=True).to_string())
    k=j[(j.m_state!='not in catalogue')];print(k[['key','population','verdict','gain','se','two','rel','m_state','m_rho','m_f','m_flag','m_warn']].sort_values(['verdict','m_state']).round(2).to_string(index=False))
    print('RUWE limit etc: magnitudes of twins not in catalogue',j[(j.verdict=='twin')&(j.m_state=='not in catalogue')].phot_g_mean_mag.describe().round(2).to_dict())
