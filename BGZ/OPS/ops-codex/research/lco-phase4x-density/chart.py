import pandas as pd,numpy as np
import matplotlib.pyplot as plt
d=pd.read_csv('trials.csv')
d=d[(d.arm=='R')&(d.pulse==32)]
fig,ax=plt.subplots(figsize=(9,4.4))
fig.subplots_adjust(left=.115,right=.78,bottom=.19,top=.73)
fig.text(.055,.89,'Dense contact speeds up the loss of 600-cell geometry',fontsize=16,weight='bold',color='#19324b')
fig.text(.055,.8,'Median change from the starting shape across eight entries. All external links are removed at time zero.',fontsize=10,color='#365169')
for arm,color in zip(['120','25','5','1','0'],['#a43263','#d56921','#087b86','#4357a5','#61707b']):
    s=d[d.links==arm].groupby('post').rms.median()
    ax.plot(s.index[:4],s.values[:4],color=color,marker='o',lw=2,label=arm+' link'+('' if arm=='1' else 's'))
ax.set(xlabel='Solver units since disconnection',ylabel='RMS change in dot products',xticks=[0,8,32,64,96,128],ylim=(-.015,.375))
ax.legend(loc='center left',bbox_to_anchor=(1.01,.5),frameon=False)
ax.spines[:].set_visible(False);ax.grid(axis='y',color='#dbe3ea');ax.tick_params(length=0,pad=5)
fig.text(.055,.03,'Contact duration was 32 solver units. Lines connect measured snapshots.',fontsize=9,color='#406076')
fig.savefig('release.png',dpi=145)
