from release import *
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows=[];p=np.triu_indices(24,1)
def gap(x):return np.sqrt(np.mean(x[:,p[0],p[1]]**2,1))
fig,ax=plt.subplots(1,2,figsize=(11,4.6))
for a in [0,1]:
    b=np.load(f'control{a}.npz')['g'][3125:]
    for l in [1024,4096]:
        g=np.load(f'off{a}_{l}_200000.npz')['g'];s=inputs()[1][a];m=np.triu(s!=0,1)
        f=np.load(root/f'longA_7_{a}_1_{l}_1.npz')
        for k,v in enumerate([f['v'][3125:],np.sqrt(np.mean(np.diff(g[:3126,m],axis=0)**2,1))/64]):
            ax[0].semilogy((np.arange(125)+.5)*1.6,np.median(v.reshape(125,25),axis=1),color=['#b84c22','#14778a'][k],alpha=.78,lw=1.35,label=['Keep delay','Remove delay'][k] if a==0 and l==1024 else None)
        h=np.load(f'follow{a}_{l}.npz')
        rows.append([a,l,*[gap(z-b)[-1] for z in (h['g'],np.load(f'inner{a}_{l}.npz')['g'],h['pert'])]])
df=pd.DataFrame(rows,columns=['arm','delay','original','dominant','broad'])
df.to_csv('sensitivity.csv',index=False);print(df)
for i,(key,label,c) in enumerate(zip(df.columns[2:],['Unchanged','Dominant modes','All modes'],['#273750','#cb853a','#14778a'])):
    ax[1].bar(np.arange(4)+(i-1)*.24,df[key],.23,label=label,color=c)
ax[1].set_yscale('log');ax[1].set_ylim(1e-4,1)
ax[1].set_xticks(range(4),['A / 1,024','A / 4,096','B / 1,024','B / 4,096'])
for a,title,x,y in zip(ax,['Motion after the switch','Residual difference after 2 million units'],['Thousands of solver units after switch','Restoration / prior delay'],['Median speed on 96 links','RMS difference from never-delayed control']):
    a.set_title(title,loc='left',weight='bold',pad=10);a.set_xlabel(x);a.set_ylabel(y);a.legend(frameon=False,fontsize=9,ncol=2)
    a.grid(axis='y',alpha=.2);a.spines[['top','right']].set_visible(False)
ax[0].set_ylim(1e-8,.3)
fig.tight_layout();fig.savefig('release.png',dpi=140)
