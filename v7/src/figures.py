"""Create manuscript figure from numerical evidence with no fit or smoothing."""
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
def rows(s):
    with open('results/'+s+'.csv') as f:
        return list(csv.DictReader(f))
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.45),layout='constrained')
colors=['#106E72','#A74722','#363C68']
for i,(design,label,wt) in enumerate([('two_blocks','Two groups',26),('isolated','One tie',25)]):
    data=[r for r in rows('sharp') if r['design']==design and r['q']=='4']
    theory=[r for r in rows('checksharp') if r['design']==design and r['q']=='4']
    x=np.arange(5)
    a.errorbar(x+.035*(2*i-1),[float(r['scaled']) for r in data],
               yerr=[1.96*float(r['scaled_se']) for r in data],color=colors[i],
               fmt=['o','s'][i],ms=4,capsize=2,label=label)
    a.plot(x,[float(r['check_scaled']) for r in theory],color=colors[i],lw=1)
    a.axhline(wt/(36*np.pi*np.sqrt(2)),ls=':',lw=1,color=colors[i])
a.set(xticks=x,xticklabels=['64','256','1024','4096','16384'],xlabel='Archive size T',ylabel=r'$\sqrt{T(T-L)}$ × squared risk',ylim=(.145,.266))
a.set_title('A   Inner ranking near saturation',loc='left',fontweight='bold')
a.legend(frameon=False)
for j,(key,count,label) in enumerate([('corrected','1','One frame'),('corrected','inf','UMVU'),('omit','inf','Conditioned omission')]):
    data=[r for r in rows('haar') if r['pairs']==count][:6]
    y=np.array([float(r[key+'_rmse_bp']) for r in data])
    b.scatter(np.arange(6)+.13*(j-1),y,s=20,marker=['o','s','^'][j],color=colors[j],label=label)
b.set(xticks=np.arange(6),xticklabels=[r['design'] for r in data],xlabel='V6 configuration',ylabel='RMSE (basis points)',ylim=(0,212))
b.legend(frameon=False,loc='upper right',fontsize=8)
b.set_title('B   Cost after averaging directions',loc='left',fontweight='bold')
for ax in (a,b):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e2e6eb')
Path('paper').mkdir(exist_ok=True)
fig.savefig('paper/risk.pdf',metadata={'CreationDate':None,'ModDate':None})

