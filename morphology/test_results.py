"""Regression tests plus an independent rank decomposition and synthetic plane test."""
import sys
import numpy as np
import pandas as pd
from analysis import fit,here
def check(out):
    x,y=np.meshgrid(np.arange(-30,31,10),np.arange(-30,31,10))
    a=pd.DataFrame(dict(east_m=x.ravel(),north_m=y.ravel()))
    a['z_m']=3+.15*a.east_m-.2*a.north_m
    b=fit(a,30)
    assert np.isclose(b.slope_deg[24],np.degrees(np.arctan(.25)))
    assert np.isnan(b.slope_deg[0]) and b.rms_m[24]<1e-10
    t=pd.read_csv(out/'cell_metrics.csv')
    s=pd.read_csv(out/'terrain_summary.csv')
    assert t.points.sum()==1042 and len(t)==718 and t.slope_deg.count()==573
    assert np.isclose(t.loc[t.sector=='North','slope_deg'].median(),15.837586,atol=1e-5)
    assert np.isclose(t.loc[t.sector=='South','slope_deg'].median(),4.518583,atol=1e-5)
    assert t.pixels.sum()==427 and t.los.count()==177
    assert (t.loc[t.los.notna(),'distance_m']<=15).all()
    q=t.dropna(subset=['los','slope_deg'])
    assert len(q)==124 and len(s)==18
    a=pd.read_csv(out/'rank_components.csv').iloc[0]
    assert np.isclose(q.slope_deg.corr(q.los,method='spearman'),a['within']+a['between'])
    print('Plane, edge, counts, slopes and rank decomposition passed.')
if __name__=='__main__':
    from pathlib import Path
    check(Path(sys.argv[1]) if len(sys.argv)>1 else here/'results')
