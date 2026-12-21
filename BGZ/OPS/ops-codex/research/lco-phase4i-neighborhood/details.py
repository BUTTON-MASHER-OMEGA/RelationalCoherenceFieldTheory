from summarize import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def details():
    r,b,l,a,e=[pd.read_csv(D/(n+'.csv'),dtype={"seed":str}) for n in ('neighborhoods','groups','contacts','alignment','events')]
    assert len(r)==80 and len(b)==320 and len(a)==sum(r.shared==24)
    m=a[a.kick_return.notna()]
    print('mixed',len(m),m[['duration','kick_return','control_return']].agg(['min','median','max']))
    print('all',a.duration.min(),a.duration.max())
    print('partial',r.partial_span.max())
    print('longest partial',e[(e.origins>1)&(e['size']<25)&e.signature.str.endswith('0.0001')].nlargest(2,'duration').to_string(index=False))
    cross=l[l.category!='random']
    print('flags',cross.groupby(['graph','window']).agg(links=('up','size'),high=('load_z',lambda x:sum(x>3)),busy=('up_z',lambda x:sum(x>3)),median_up=('up','median')))
    print(cross[cross.window=='late'].groupby('graph')[['seed','arm','pair','i','j','up','down','load']].apply(lambda x:x.loc[x.up.idxmax(),['seed','arm','pair','i','j','up','down','load']]))
    print('mixed release',pd.crosstab(b[b.category=='mixed'].start,b[b.category=='mixed'].released))
    print('early mixed largest',l[(l.category=='mixed')&(l.window=='early')].groupby(['graph','seed','pair']).up.mean().unstack().groupby(level=0).apply(lambda a:a.idxmax(axis=1).value_counts()))
    print('by endpoint',pd.crosstab([b.start,b.merge(r,on=['seed','graph','arm','category'],how='left').shared],b.released))
    fig,axes=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
    colors=['#18597e','#c54f16','#008479','#726582']
    names=['600-cell starts','3+2 starts','Mixed starts','Random starts']
    cats=['regular','trio','mixed','random']
    for idx,(ax,g) in enumerate(zip(axes,['linked','free'])):
        for cat,color,label in zip(cats,colors,names):
            rows=r[(r.category==cat)&(r.graph==g)]
            values=[]
            for row in rows.itertuples():
                with np.load(D/f'{row.seed}_{g}_{row.arm}.npz') as z:
                    mask=z['edges'][:,0]//5!=z['edges'][:,1]//5
                    values.append(z['flux'][:,mask,0].mean(1))
            y=np.mean(values,0)
            ax.semilogy(range(1,129),np.maximum(y,1e-8),lw=2,label=label,color=color)
        ax.set_title(['Internal links retained','Links assigned without group labels'][idx],fontsize=12)
        ax.set_xlabel('Neighborhood sweep')
        ax.set_ylim(1e-7,.03)
        ax.grid(alpha=.18)
        ax.spines[['top','right']].set_visible(False)
        if not idx:
            ax.set_ylabel('Mean positive change per contact slot')
            ax.legend(frameon=False)
    fig.suptitle('Gross mismatch increases at cross-group contacts',fontsize=16)
    fig.savefig(D/'activity.png',dpi=150)
if __name__=='__main__':details()

