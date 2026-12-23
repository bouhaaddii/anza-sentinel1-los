from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
base=Path(__file__).resolve().parent
out=base/'outputs'
out.mkdir(exist_ok=True)
p=pd.read_csv(base/'data/pixels.csv')
q=p[p.d<=50]
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#78909c','axes.labelcolor':'#183849','text.color':'#143447','axes.titleweight':'bold','axes.titlelocation':'left','pdf.fonttype':42})
blue,red,ink='#006c86','#c64f26','#143447'
def save(name):
 for ext in ['png','pdf']:plt.savefig(out/(name+'.'+ext),dpi=350,bbox_inches='tight',pad_inches=.12)
 plt.close()
def frame(ax,title):
 ax.set_title(title,pad=11)
 ax.grid(axis='y',alpha=.2)
 ax.set_axisbelow(True)
rows=[]
for r in [25,50,100]:
 for c in [.70,.75,.80,.85,.90,.95]:
  g=p[(p.d<=r)&(p.coh>=c)]
  h=g[g.north].v
  l=g[~g.north].v
  rows.append([r,c,len(g),len(h),len(l),g.v.median(),h.median(),l.median(),h.median()-l.median()])
tab=pd.DataFrame(rows,columns=['radius','coherence','pixels','N','S','median','north','south','difference'])
print(tab.round(3).to_string(index=False))
tab.to_csv(out/'direct.csv',index=False)

fig,axs=plt.subplots(1,2,figsize=(8,3.9),layout='constrained')
for ax,key,title in zip(axs,['difference','pixels'],['A   North − south (mm/yr)','B   Retained pixels']):
 frame(ax,title)
 for (r,g),col in zip(tab.groupby('radius'),[red,blue,ink]):
  ax.plot(g.coherence,g[key],'o-',label=f'{r} m',ms=4,color=col)
 ax.set_xlabel('Minimum temporal coherence')
 ax.axhline(0,color='grey',lw=.8)
axs[1].legend(frameon=False)
save('F05_direct')

rng=np.random.default_rng(118)
cuts=[]
for offset in range(-400,401,50):
 m=q.N>=3369205.48375534+offset
 cuts.append([offset,m.sum(),(~m).sum(),q.v[m].median()-q.v[~m].median()])
print(cuts)
pd.DataFrame(cuts,columns=['shift','north','south','contrast']).to_csv(out/'cuts.csv',index=False)
boots=[]
for width in [100,200,300]:
 samples=[]
 for flag in [True,False]:
  g=q[q.north==flag]
  groups=[x.v.values for _,x in g.groupby(np.floor(abs(g.N-3369205.48375534)/width))]
  samples.append(np.array([np.median(np.concatenate([groups[i] for i in idx])) for idx in rng.integers(len(groups),size=(5000,len(groups)))]))
  print(width,flag,len(groups))
 boots.append(samples[0]-samples[1])
print(np.quantile(boots,[.025,.5,.975],axis=1))
pd.DataFrame(np.array(boots).T,columns=['100m','200m','300m']).to_csv(out/'bootstrap.csv',index=False)

import matplotlib.pyplot as plt
canvas,axs=plt.subplots(1,2,figsize=(8,3.6),layout='constrained')
for ax,title in zip(axs,['A   Shift the sector boundary','B   Resample spatial blocks']):
 ax.set_title(title,loc='left',fontsize=11,weight='bold',color='#123750')
 ax.axhline(0,c='#78909c',lw=1)
 ax.set_ylim(-.48,.05)
 ax.spines[['right','top']].set_visible(False)
 ax.grid(axis='y',alpha=.2)
 ax.tick_params(labelsize=8)
axs[0].set_ylabel('North − south (mm/yr)')
axs[0].plot(*np.array(cuts).T[[0,3]],'o-',color='#006c86',ms=4)
axs[0].set_xlabel('Northward shift (m)')
for i,arr in enumerate(boots):
 l,m,u=np.quantile(arr,[.025,.5,.975])
 axs[1].plot([i,i],[l,u],lw=3,c='#006c86')
 axs[1].scatter(i,m,c='#be4f26',zorder=3)
axs[1].set_xticks(range(3),['100','200','300'])
axs[1].set(xlim=(-.5,2.5),xlabel='Block width (m)')
for ext in ['png','pdf']:canvas.savefig(out/('Blocks.'+ext),dpi=350)
def weighted(g,w,dx,dy):
 a=g.sort_values('v')
 n=a.groupby([np.floor((a.E-dx)/w),np.floor((a.N-3369205.48375534-dy)/w)]).v.transform('size')
 c=(1/n).cumsum().to_numpy()
 j=np.searchsorted(c,c[-1]/2-1e-10)
 return (a.v.iloc[j]+a.v.iloc[j+1])/2 if abs(c[j]-c[-1]/2)<1e-10 else a.v.iloc[j]
rows=[]
for w in [50,100,200]:
 for x in range(4):
  for y in range(4):
   a,b=[weighted(q[q.north==flag],w,x*w/4,y*w/4) for flag in [True,False]]
   rows.append([w,x,y,a,b,a-b])
z=pd.DataFrame(rows,columns=['width','x_quarters','y_quarters','north','south','contrast'])
z.to_csv(out/'weights.csv',index=False)
summary=z.groupby('width').contrast.agg(['min','median','max'])
print(summary)
plt.close('all')
panel,ax=plt.subplots(figsize=(8,3.5),layout='constrained')
for j,(w,g) in enumerate(z.groupby('width')):
 ax.scatter(j+np.linspace(-.21,.21,len(g)),g.contrast,s=26,color='#006c86')
 ax.plot([j-.25,j+.25],[g.contrast.median()]*2,c='#123750',lw=2)
ax.axhline(-.253034,c='#bc4d20',ls='--',label='Equal pixel weights')
ax.axhline(0,color='#333',lw=.7)
ax.set_xticks(range(3),['50','100','200'])
ax.set(xlabel='Cell side length (m)',ylabel='North − south (mm/yr)')
ax.spines[['top','right']].set_visible(False)
ax.set_title('Same 1,530 pixels   /   16 grid origins per cell size',loc='left',weight='bold',color='#123750')
ax.legend(loc='upper left',frameon=False)
for ext in ['png','pdf']:panel.savefig(out/('Weights.'+ext),dpi=350)


p=pd.read_csv(base/'data/grid.csv')
q=p[p.n>=20]
t=pd.read_csv(base/'data/spatial_timeseries_summary.csv',parse_dates=['date'])
rows=[]
for r in [50,100,150,np.inf]:
 for k in [3,10,20,30,40,50]:
  g=p[(p.n>=k)&(p.distance<=r)]
  u=g[g.north].v
  w=g[~g.north].v
  rows.append([r,k,len(g),len(u),len(w),g.v.median(),u.median(),w.median(),u.median()-w.median()])
a=pd.DataFrame(rows,columns=['radius','minimum','cells','N','S','median','north','south','difference'])
a.to_csv(out/'grid_sensitivity.csv',index=False)
print(a.round(3).to_string(index=False))
print(q.n.sum(),q.v.quantile([.25,.75]),q.v.lt(0).sum(),t.loc[[t.median_mm.idxmin(),t.median_mm.idxmax()]])

plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#78909c','axes.labelcolor':'#183849','text.color':'#143447','axes.titleweight':'bold','axes.titlelocation':'left','pdf.fonttype':42})
blue,red,ink='#006c86','#c64f26','#143447'
def save(name):
 for ext in ['png','pdf']:plt.savefig(out/(name+'.'+ext),dpi=350,bbox_inches='tight',pad_inches=.12)
 plt.close()
def frame(ax,title):
 ax.set_title(title,pad=11)
 ax.grid(axis='y',alpha=.2)
 ax.set_axisbelow(True)
fig,axs=plt.subplots(1,2,figsize=(8,4.5),layout='constrained')
for ax,title,key in zip(axs,['A   Local median','B   North minus south'],['median','difference']):
 mat=a[key].to_numpy().reshape(4,6)
 ax.imshow(mat,cmap='YlGnBu' if key=='median' else 'Oranges_r',aspect='auto',vmin=.45 if key=='median' else -.48,vmax=1.1 if key=='median' else 0)
 for (i,j),val in np.ndenumerate(mat):
  ax.text(j,i,f'{val:.2f}',ha='center',va='center',fontsize=8,color='white' if val>.8 or val<-.3 else ink)
 ax.set_xticks(range(6),[3,10,20,30,40,50])
 ax.set_yticks(range(4),['50 m','100 m','150 m','All'])
 ax.set_xlabel('Minimum pixels per cell')
 ax.set_title(title+' (mm/yr)',pad=12)
axs[0].set_ylabel('Distance limit from survey')
save('Sensitivity')
fig,ax=plt.subplots(figsize=(8,3.9),layout='constrained')
frame(ax,'Agadir   /   Spatial distribution across 20,808 sampled pixels')
ax.fill_between(t.date.to_numpy(),t.p10_mm.values,t.p90_mm.values,color='#bcdde0',label='10th–90th percentile')
ax.plot(t.date,t.median_mm,color=blue,lw=1,label='Median')
ax.axhline(0,c=ink,lw=.6)
ax.axvline(pd.Timestamp('20220104'),c=red,ls='--',label='Reference date')
ax.set_ylabel('Relative LOS displacement (mm)')
ax.legend(frameon=False,ncol=3,loc='lower center',fontsize=8)
save('Regional')

def delta(g):
 return g[g.north].v.median()-g[~g.north].v.median()
checks=[]
for width in [100,200,400]:
 for offset in [0,width/2]:
  ix=np.floor((q.y-390270-offset)/width)
  for j in sorted(ix.unique()):
   h=q[ix!=j]
   checks.append([width,offset,390270+offset+j*width,len(h),delta(h)])
ck=pd.DataFrame(checks,columns=['width','offset','start','remaining','contrast'])
ck.to_csv(out/'deletion.csv',index=False)
print(ck.groupby('width').contrast.agg(['size','min','max']),ck[ck.contrast>=0])
fig,axs=plt.subplots(1,2,figsize=(8,4.4),layout='constrained')
ax=axs[0]
frame(ax,'A   Cell medians')
for h,color,label in [(True,blue,'North'),(False,red,'South')]:
 g=q[q.north==h]
 ax.scatter(g.v,g.y/1000,s=16,c=color,alpha=.85,label=label)
ax.axvline(0,lw=.8,color=ink)
ax.set(xlabel='LOS velocity (mm/yr)',ylabel='Northing (km)')
ax.ticklabel_format(useOffset=False)
ax.legend(frameon=False)
ax=axs[1]
frame(ax,'B   Omit one strip')
for j,(width,g) in enumerate(ck.groupby('width')):
 ax.scatter(np.linspace(j-.22,j+.22,len(g)),g.contrast,s=18,color=blue)
ax.axhline(delta(q),color=red,ls='--',label='All 74 cells')
ax.axhline(0,color=ink,lw=.7)
ax.set_xticks(range(3),['100','200','400'])
ax.set(xlabel='Omitted strip width (m)',ylabel='North − south (mm/yr)')
ax.legend(frameon=False,loc='lower left')
save('Strips')


assert len(tab)==18 and len(z)==48 and len(ck)==73 and len(t)==245
assert np.isclose(tab.iloc[6].difference,-0.25303406)
assert np.isclose(a.iloc[20].difference,-0.13450009)
assert (z.contrast<0).all()
print('Checks passed')
