import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axes=plt.subplots(1,2,figsize=(11,4.5),sharey=True)
for ax,L in zip(axes,[1024,4096]):
    for prefix,c,label in [('long','#be4c26','Delay from start'),('history','#106880','After settling, actual history')]:
        f=np.load(f'{prefix}A_7_0_1_{L}_1.npz')
        v=f['v'].reshape(-1,50)
        t=(np.arange(len(v))+.5)*3.2
        ax.semilogy(t,np.median(v,1),color=c,label=label,lw=2)
    ax.set_title(f'Delay of {L:,} solver units',loc='left',fontweight='bold')
    ax.set_xlabel('Time since delay began (thousands)')
    ax.set_xlim(0,400)
    ax.grid(alpha=.2)
    ax.spines[['top','right']].set_visible(False)
axes[0].set_ylabel('Median RMS speed on 96 links')
axes[0].legend(frameon=False,loc='center left')
fig.suptitle('The starting state changes the response to delayed mismatch',fontsize=15,fontweight='bold')
fig.text(.08,.02,'Reciprocal restoration 0   /   h = 1   /   3,200-unit windows   /   pre-relaxation lasts 49,984 units',color='#435366')
fig.tight_layout(rect=(0,.065,1,.96))
fig.savefig('timing.png',dpi=155)
