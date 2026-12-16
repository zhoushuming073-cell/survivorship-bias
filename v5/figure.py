"""Optional figure: python figure.py DIR. Uses generated tables only."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
dest = Path(sys.argv[1])
dest.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none',
                     'svg.hashsalt':'V5','axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#93a5ad','axes.labelcolor':'#173442',
                     'text.color':'#173442','xtick.color':'#425965','ytick.color':'#425965'})

def read(name):
    df = pd.read_csv(here/'out'/(name+'.csv'))
    return df[(df['design']=='base') & (df['h']=='0') & (df['rep']==0)].sort_values('T')

c,w=read('coverage'),read('weights')
fig,axes=plt.subplots(1,2,figsize=(10.6,4.3),layout='constrained')
x = np.arange(3)
colors = ['#B14426','#00786E','#344D7A']
for i,(tag,label) in enumerate([('freeze','Frozen'),('replay','Reselected'),('box','Projection')]):
    z=c[c.method==tag]
    axes[0].plot(x,z.coverage*100,marker=['s','o','^'][i],color=colors[i],linewidth=2,label=label)
    axes[0].errorbar(x,z.coverage*100,yerr=np.maximum(0,100*np.vstack([z.coverage-z.wilson_lo,z.wilson_hi-z.coverage])),
                     ecolor=colors[i],fmt='none',capsize=3)
axes[0].axhline(95,color='#626f76',lw=.9,ls='--',zorder=0)
axes[0].set(ylim=(-4,105),ylabel='Coverage (%)',yticks=np.arange(0,101,20))
axes[0].set_title('A    Coverage of the same-history mean',loc='left',weight='bold',fontsize=12,pad=14)
axes[0].legend(frameon=False,loc='center right',fontsize=10)
axes[1].axhline(1/np.sqrt(12),color='#626f76',ls='--',lw=1,label='Uniform limit')
axes[1].plot(x,w.replay_p12_sd,marker='o',color=colors[1],lw=2,label='Full-size replay')
axes[1].plot(x,w.mout_p12_sd,marker='^',color=colors[2],lw=2,label='Smaller replay')
axes[1].set(ylim=(0,.33),ylabel='SD of estimated selection probability')
axes[1].set_title('B    Dispersion of the replay weight',loc='left',weight='bold',fontsize=12,pad=14)
axes[1].legend(frameon=False,loc='lower left',ncol=1,fontsize=10)
for ax in axes:
    ax.set_xticks(x,['120','480','1,920'])
    ax.set(xlabel='Panel length',xlim=(-.1,2.1))
    ax.grid(axis='y',color='#dae2e6',lw=.65)
    ax.set_axisbelow(True)
fig.savefig(dest/'tie.svg',metadata={'Date':None})
fig.savefig(dest/'tie.png',dpi=200)
