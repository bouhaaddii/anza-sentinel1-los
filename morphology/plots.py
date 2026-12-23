from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch
ink='#173452'
colors={'North':'#007a83','South':'#bf5326','All':ink}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#697c8a','axes.titlelocation':'left','axes.titleweight':'bold','axes.titlesize':10,'xtick.labelsize':8,'ytick.labelsize':8})
def render(out,t,s,m,bins):
    def save(fig,name):
        for ext in ['png','pdf']:fig.savefig(out/(name+'.'+ext),dpi=450 if ext=='png' else 300,metadata={'CreationDate':None} if ext=='pdf' else None)
        plt.close(fig)
    def grid(ax):
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#dce6ea',lw=.6)
    q=t.dropna(subset=['los','slope_deg']).copy()
    # Exact decomposition using global midranks.
    rank=q[['slope_deg','los']].rank()
    dev=rank-rank.mean()
    norm=np.sqrt(dev.pow(2).sum().prod())
    res=dev-dev.groupby(q.sector).transform('mean')
    within=res.prod(axis=1).sum()/norm
    total=dev.prod(axis=1).sum()/norm
    between=dev.groupby(q.sector).transform('mean').prod(axis=1).sum()/norm
    assert np.isclose(within+between,total)
    pd.DataFrame([dict(n=len(q),pooled=total,within=within,between=between)]).to_csv(out/'rank_components.csv',index=False)
    tab=q.groupby([q.slope_deg//5*5,'sector']).los.agg(['size','median']).reset_index()
    tab.to_csv(out/'slope_classes.csv',index=False)
    print(total,within,between)
    fig,axes=plt.subplots(1,3,figsize=(8.1,6.35),sharey=True,layout='constrained')
    for ax,field,label,title,cm,hi in zip(axes,['z_m','slope_deg','relief_m'],['Elevation (m)','Slope (°)','P90 − P10 (m)'],['a   Ground elevation','b   Local slope','c   Local relief'],['viridis','magma_r','cividis'],[21,32,20]):
        ax.set_facecolor('#eff3f6')
        ax.set_aspect('equal')
        ax.scatter(t.east_m/1000,t.north_m/1000,c='#b3c0c9',marker='s',s=4,lw=0)
        im=ax.scatter(t.east_m/1000,t.north_m/1000,c=t[field],marker='s',s=4,cmap=cm,vmin=0,vmax=hi,lw=0)
        ax.set(xlim=(435.96,436.82),ylim=(3368.25,3370.08),xlabel='Easting (km)')
        ax.set_xticks([436,436.3,436.6])
        ax.ticklabel_format(useOffset=False)
        ax.axhline(3369.20548375534,ls='--',lw=.8,c=ink)
        ax.text(.8,.92,'↑ N',transform=ax.transAxes,weight='bold')
        ax.set_title(title)
        ax.plot([436.04,436.24],[3368.37]*2,color=ink,lw=2)
        ax.text(436.14,3368.42,'200 m',ha='center',fontsize=8)
        fig.colorbar(im,ax=ax,orientation='horizontal',pad=.09,shrink=.92,label=label,extend='max' if t[field].max()>hi else 'neither')
    axes[0].set_ylabel('Northing (km)  ·  UTM 29N')
    fig.get_layout_engine().set(rect=(0,0,1,0.945))
    save(fig,'Fig10')
    fig,axs=plt.subplots(2,2,figsize=(8.2,6.4),layout='constrained')
    for ax in axs.flat:grid(ax)
    for sec in ['North','South']:
        a=t[t.sector==sec]
        c=colors[sec]
        for ax,k in zip(axs[0],['z_m','slope_deg']):
            x=a[k].dropna().sort_values()
            ax.step(x,100*np.arange(1,len(x)+1)/len(x),where='post',lw=1.7,c=c,label=f'{sec} (n = {len(x)})')
            ax.set(ylabel='Cumulative share (%)',ylim=(0,105))
            ax.legend(loc='lower right',frameon=True,fontsize=8)
        b=s[(s.sector==sec)&(s.qc=='screened')]
        axs[1,0].plot(b.radius,b.slope_med,'o-',c=c,label=sec)
        axs[1,0].fill_between(b.radius,b.slope_q1,b.slope_q3,color=c,alpha=.15)
    axs[0,0].set(xlabel='Elevation (m)',title='a   Surveyed cells')
    axs[0,1].set(xlabel='Slope (°)',title='b   Valid local planes')
    axs[1,0].set(title='c   Neighbourhood sensitivity',xlabel='Fit radius (m)',ylabel='Median slope (°)',xticks=[30,40,50])
    axs[1,0].legend(frameon=False)
    ax=axs[1,1]
    a=bins[bins.sector=='All']
    ax.bar(np.arange(len(a)),a.coverage*100,color='#386887',width=.7)
    for j,r in enumerate(a.itertuples()):ax.text(j,100*r.coverage+3,f'{r.paired}/{r.cells}',ha='center',fontsize=8)
    ax.set_xticks(range(5),['0–5','5–10','10–15','15–20','20–25'])
    ax.set(title='d   Radar coverage',ylim=(0,119),xlabel='Elevation class (m)',ylabel='Matched cells (%)')
    save(fig,'Fig11')
    fig,axs=plt.subplots(2,2,figsize=(8.3,6.6),layout='constrained')
    for ax in axs.flat:grid(ax)
    for sec in ['North','South']:
        a=q[q.sector==sec]
        axs[0,0].scatter(a.slope_deg,a.los,s=18,color=colors[sec],marker='o' if sec=='North' else '^',alpha=.8,lw=0,label=f'{sec} (n = {len(a)})')
        b=tab[tab.sector==sec]
        offset=-.17 if sec=='North' else .17
        axs[0,1].bar(b.slope_deg/5+offset,b['size'],width=.32,color=colors[sec],label=sec)
    axs[0,0].set(xlabel='Slope (°)',ylabel='LOS velocity (mm/yr)',title='a   Matched cells')
    axs[0,0].legend(fontsize=8,frameon=False)
    axs[0,1].set(title='b   Shared slope range',xlabel='Slope class (°)',ylabel='Matched cells')
    axs[0,1].set_xticks(range(6),['0–5','5–10','10–15','15–20','20–25','25–30'],rotation=20)
    axs[0,1].legend(frameon=False)
    ax=axs[1,0]
    for sec,c in colors.items():
        a=m[(m.qc=='screened')&(m.sector==sec)]
        v=a.pivot(index='match',columns='radius',values='rho_slope')
        ax.fill_between(v.index,v.min(axis=1),v.max(axis=1),color=c,alpha=.17)
        ax.plot(v.index,v[40],'o-',c=c,label=sec,ms=4)
    ax.axhline(0,color=ink,linewidth=.6)
    ax.set(title='c   Sensitivity of rank correlation',xlabel='Matching distance (m)',ylabel='Spearman ρ',xticks=[10,15,25,40],ylim=(-.23,.75))
    ax.legend(ncol=3,fontsize=8,loc='upper center',frameon=False)
    ax=axs[1,1]
    ax.bar([0,1,2],[within,between,total],color=['#457e95','#98532f',ink],width=.56)
    ax.set_xticks([0,1,2],['Within sectors','Between sectors','Pooled'])
    ax.axhline(0,color=ink,lw=1)
    ax.set(title='d   Global rank decomposition',ylabel='Contribution to ρ',ylim=(-.4,.32))
    for i,y in enumerate([within,between,total]):ax.text(i,y+.025*np.sign(y),f'{y:+.3f}',ha='center',va='bottom' if y>0 else 'top')
    save(fig,'Fig12')
