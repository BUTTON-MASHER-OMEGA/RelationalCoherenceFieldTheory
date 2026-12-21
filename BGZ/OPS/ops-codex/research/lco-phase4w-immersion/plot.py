from measure import *
import matplotlib.pyplot as plt
d=pd.read_csv('early.csv');r=pd.read_csv('controls.csv')
fig,ax=plt.subplots(figsize=(9.5,4.3));fig.subplots_adjust(left=.24,bottom=.17,top=.72,right=.96)
fig.text(.04,.91,'The 600-cell changes least on first contact',fontsize=16,weight='bold',color='#163047')
fig.text(.04,.84,'Median change in relations between cells at 32 solver units, across eight matched entries',color='#37516a',fontsize=10)
y=np.arange(5)
for l,(key,label,color,dy) in enumerate([('between32','From starting shape','#006e75',-.16),('induced32','From isolated twin','#d56a2e',.16)]):
 v=d.groupby('arm')[key].median().loc[list(kinds)].values
 ax.barh(y+dy,v,height=.28,color=color,label=label)
 for j,b in enumerate(v):ax.text(b+.002,j+dy,f'{b:.3f}',va='center',fontsize=9,color=color)
ax.set_yticks(y,['Regular 600-cell','3+2','2+2+1','Independent rotations','Shared right symmetry'])
ax.invert_yaxis();ax.set_xlim(0,.18)
ax.spines[:].set_visible(False);ax.tick_params(length=0,colors='#37516a')
ax.legend(loc='lower left',bbox_to_anchor=(-.01,1),ncol=2,frameon=False,fontsize=9)
ax.set_xlabel('RMS change in pairwise dot products   /   lower means less change')
fig.savefig('entry.png',dpi=140)
