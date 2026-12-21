from measure import *
import matplotlib.pyplot as plt
d=pd.read_csv(D/'measurements.csv')
c=pd.read_csv(D/'controls.csv')
assert len(c)==144
mixed=c[c.arm!='ratio']
print(mixed.groupby('treated').median(numeric_only=True))
print('both wins',sum(all(g[g.treated].drift8.values<g[~g.treated].drift8.values) for _,g in mixed.groupby('seed')))
fig,axs=plt.subplots(1,3,figsize=(12,4.3))
for ax,key,unit,title in zip(axs,['drift8','warp8','drift32'],['Mean chord distance','RMS chord distance','Mean chord distance'],['Shift during contact','Internal distortion','Shift after separation']):
    w=mixed.groupby(['seed','treated'])[key].mean().unstack()
    a,b=w[False],w[True]
    for x,y in zip(a,b):
        ax.plot([0,1],[x,y],'-o',c='#157a83' if y<x else '#c46332',lw=1,ms=3,alpha=.5)
    ax.plot([0,1],[a.median(),b.median()],'o-',lw=3,color='#152949',ms=6)
    ax.set_xticks([0,1],['Fresh','Prepared'])
    ax.set_ylabel(unit)
    ax.set_title(title,pad=12)
    ax.set_ylim(bottom=0)
    ax.set_xlim(-.16,1.16)
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.2)
    print(key,(b<a).sum(),a.median(),b.median())
fig.suptitle('One prepared side meets one fresh side, then roles reverse',fontsize=15)
fig.subplots_adjust(left=.07,right=.98,wspace=.36,bottom=.2,top=.76)
fig.text(.5,.04,'Each thin line averages both role assignments in one environment. Dark lines connect medians across 24 environments.',ha='center',fontsize=10)
fig.savefig(D/'comparison.png',dpi=145)
