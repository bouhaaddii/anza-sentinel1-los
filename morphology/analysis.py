"""Morphometry of occupied 10 m cells, Anza. All positions in EPSG:32629."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
import argparse
here=Path(__file__).resolve().parent
mid=3369205.48375534
def sector(n):
    return np.where(np.asarray(n)>=mid,'North','South')
def fit(g,r):
    xy=g[['east_m','north_m']].to_numpy()
    tree=cKDTree(xy)
    rows=[]
    for point,nn in zip(xy,tree.query_ball_point(xy,r,return_sorted=True)):
        if len(nn)<8: continue
        u=xy[nn]-point
        a=np.sort(np.arctan2(*u[np.any(u!=0,axis=1)].T[::-1]))
        if np.diff(np.r_[a,a[0]+2*np.pi]).max()>=np.pi-1e-9: continue
        eig=np.linalg.eigvalsh(np.cov(u.T))
        if eig[0]<.15*eig[1]:continue
        z=g.z_m.to_numpy()[nn]
        A=np.c_[np.ones(len(u)),u]
        b=np.linalg.lstsq(A,z,rcond=None)[0]
        slope=np.degrees(np.arctan(np.hypot(*b[1:])))
        relief=np.quantile(z,.9)-np.quantile(z,.1)
        rms=np.sqrt(np.mean((z-A@b)**2))
        rows.append([*point,len(z),*b,slope,relief,rms])
    return g.merge(pd.DataFrame(rows,columns=['east_m','north_m','n','zfit_m','dz_de','dz_dn','slope_deg','relief_m','rms_m']),how='left')
def match(g,p,r):
    # Assign each radar pixel once, to the nearest surveyed cell, even if slope is undefined.
    xy=g[['east_m','north_m']].to_numpy()
    dist,idx=cKDTree(xy).query(p[['E','N']].values)
    m=p.assign(cell=idx,distance_m=dist).loc[dist<=r]
    return g.join(m.groupby('cell').agg(pixels=('v','size'),los=('v','median'),distance_m=('distance_m','median'))).assign(pixels=lambda t:t.pixels.fillna(0).astype(int))
def groups(g):
    yield 'All',g
    for k,u in g.groupby('sector'):yield k,u
def summarize(g):
    u=g.dropna(subset=['slope_deg'])
    return [len(g),g.z_m.quantile(.1),g.z_m.median(),g.z_m.quantile(.9),len(u),u.slope_deg.quantile(.25),u.slope_deg.median(),u.slope_deg.quantile(.75),u.relief_m.median(),u.rms_m.median()]
def corr(g,v):
    return spearmanr(g[v],g.los).statistic if len(g)>3 else np.nan
def pair(g):
    u=g.dropna(subset=['los'])
    h=u.dropna(subset=['slope_deg'])
    return [g.pixels.sum(),len(u),len(h),u.z_m.median(),u.los.median(),corr(u,'z_m'),corr(h,'slope_deg'),corr(h,'relief_m')]
def run(out):
    out.mkdir(exist_ok=True,parents=True)
    def save(g,name):
        g.to_csv(out/(name+'.csv'),index=False,float_format='%.8f',lineterminator='\n')
    p=pd.read_csv(here.parent/'data/pixels.csv')
    summary=[];pairs=[]
    for qc in ['screened','all']:
        z=pd.read_csv(here/f'terrain_{qc}.csv')
        z['sector']=sector(z.north_m)
        for r in [30,40,50]:
            g=fit(z,r)
            for k,u in groups(g):summary.append([qc,r,k,*summarize(u)])
            for radius in [10,15,25,40]:
                t=match(g,p,radius)
                assert t.pixels.sum()<=len(p)
                for k,u in groups(t):pairs.append([qc,r,radius,k,*pair(u)])
                if (qc,r,radius)==('screened',40,15):main=t
    s=pd.DataFrame(summary,columns='qc radius sector cells p10_z median_z p90_z fitted slope_q1 slope_med slope_q3 relief_med rms_med'.split())
    m=pd.DataFrame(pairs,columns='qc radius match sector pixels paired_cells paired_planes median_z median_los rho_z rho_slope rho_relief'.split())
    save(s,'terrain_summary');save(m,'association');save(main,'cell_metrics')
    print(s.round(3).to_string(index=False))
    print(m[m.radius==40].round(3).to_string(index=False))
    elev=[]
    for k,u in groups(main):
        for b in range(0,26,5):
            v=u[(u.z_m>=b)&(u.z_m<b+5)]
            if len(v):elev.append([k,b,b+5,len(v),v.los.count(),v.los.count()/len(v),v.los.median() if v.los.count() else np.nan])
    bins=pd.DataFrame(elev,columns='sector lower_m upper_m cells paired coverage los'.split())
    save(bins,'coverage')
    print(bins.round(3))
    influence=[]
    for w in [100,200,400]:
        labels=np.floor((main.north_m-3368000)/w)
        for l in sorted(labels.unique()):
            u=main[labels!=l]
            influence.append([w,3368000+w*l,*pair(u)])
    a=pd.DataFrame(influence,columns=['width_m','start_m',*m.columns[4:]])
    save(a,'strip_check')
    print(a.groupby('width_m')[['rho_z','rho_slope']].agg(['min','max']))
    return main,s,m,bins
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=here/'results')
    args=parser.parse_args()
    data=run(args.out)
    from plots import render
    render(args.out,*data)

