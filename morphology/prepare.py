"""Create derived inputs from a local survey and QC report. No raw points are exported."""
from pathlib import Path
import json,sys
import pandas as pd
here=Path(__file__).resolve().parent
def prepare(source,report):
    s=pd.read_csv(source)
    assert s.id.is_unique and len(s)==2297
    s=s[s.code_norm=='tn'].copy()
    bad=json.loads(Path(report).read_text(encoding='utf-8-sig'))['ids_fautes_suspectes']
    assert len(s)==1045 and s.id.isin(bad).sum()==3
    s['east_m']=(s.E_utm29//10*10+5).astype(int)
    s['north_m']=(s.N_utm29//10*10+5).astype(int)
    for name,rows in [('screened',s[~s.id.isin(bad)]),('all',s)]:
        g=rows.groupby(['east_m','north_m']).Z_ngm.agg(['size','median']).reset_index()
        g.columns=['east_m','north_m','points','z_m']
        g.z_m=g.z_m.round(2)
        g.to_csv(here/f'terrain_{name}.csv',index=False,lineterminator='\n')
if __name__=='__main__':
    prepare(*sys.argv[1:])
