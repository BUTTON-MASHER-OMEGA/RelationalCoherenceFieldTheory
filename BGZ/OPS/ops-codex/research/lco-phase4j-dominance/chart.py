from analyze import *
import matplotlib.pyplot as plt
d=pd.read_csv(D/'comparison.csv')
fig,axes=plt.subplots(1,4,figsize=(12,4.3),sharey=True)
for ax,arm,title in zip(axes,['size','memA','memB','mutual'],['No anchors','A anchored','B anchored','Both anchored']):
    q=d[d.arm==arm]
    for i,row in enumerate(q.itertuples()):
        a=(row.AA-row.AB)
        b=(row.BA-row.BB)
        ax.plot([a,b],[i,i],lw=2,color='#93a1b1')
        ax.scatter(a,i,s=62,facecolor='white',edgecolor='#215984',lw=1.9,zorder=4)
        ax.scatter(b,i,s=19,color='#c14c10',zorder=5)
    ax.axvline(0,ls=':',color='#b0b8c4')
    ax.set_xlim(-1.14,1.14)
    ax.set_xticks([-1,0,1],['A','Tie','B'])
    ax.set_yticks(range(8),range(1400,1408))
    ax.set_title(title,pad=13)
    ax.spines[['top','left','right']].set_visible(False)
    ax.tick_params(length=0,pad=6)
axes[0].invert_yaxis()
fig.subplots_adjust(top=.76,bottom=.20,left=.07,right=.98)
fig.suptitle('Which starting orientation is closer after contact?',fontsize=16,y=.98)
fig.text(.5,.865,'Blue ring = six-module side A     ?     Orange dot = twelve-module side B     ?     One row per paired environment',ha='center',fontsize=10)
fig.text(.5,.042,'Position shows normalized distance to A minus distance to B, averaged over the last 16 sweeps. All panels use 12 bridges.',ha='center',fontsize=10)
fig.savefig(D/'anchors.png',dpi=145)
