from results import *
import matplotlib.pyplot as plt
def check():
    c=pd.read_csv(D/'encounters.csv')
    r=pd.read_csv(D/'recovery.csv')
    assert r[r.encounter=='sham'].drift.max()<1e-4
    for seed in SEEDS:
        for arm in ['size','mutual']:
            def get(name):return np.load(D/f'{seed}_{arm}_{name}_16.npz')
            a,b=get('ramp'),get('repeat')
            assert np.array_equal(a['contact'][:9],b['contact'][:9])
            for mode in ['kept','off'] if arm=='mutual' else ['bare']:
                for z in [a,b]:
                    assert np.array_equal(z[mode][0],z['contact'][-1])
                    assert z['flux'][:,0].sum()==96
            full=np.load(D/f'{seed}_{arm}_full_96.npz')
            for n in [1,8,16,32]:
                with np.load(D/f'{seed}_{arm}_full_{n}.npz') as z:
                    assert np.array_equal(full['contact'][:n+1],z['contact'])
    r['both']=r.alignedA*r.alignedB
    print('split-to-end distance summaries')
    print(r.groupby(['mode','encounter']).drift.agg(['min','median','max']).round(6))
    print('unresolved',r[r.both==0].groupby(['mode','seed']).size())
    print('late drift changes',r.loc[(r.drift-r.t56).abs()>.001,['mode','seed','encounter','t56','drift']].to_string(index=False))
    print('smaller side moves more',r[r['mode']=='bare'].groupby('encounter')[['A','B']].apply(lambda x:sum(x.A>x.B)))
    print('offset ramp vs repeat:')
    for mode in ['bare','off','kept']:
        w=r[r['mode']==mode].pivot(index='seed',columns='encounter',values='drift')
        print(mode,(w['repeat']-w['ramp']).round(5).values)
    fig,axes=plt.subplots(1,2,figsize=(11,4.9))
    colors=['#116680','#bd5128','#588444']
    names=['No anchors','Anchors removed at separation','Anchors retained']
    for ax,labels,ticks,title in zip(axes,[['1','8','16','32','96'],['8','half','ramp','repeat']],[['1','8','16','32','96'],['8 full','16 half','Rise, then fall','Rise twice']],['Constant contact through 12 links','Equal exposure across different schedules']):
        for mode,name,col in zip(['bare','off','kept'],names,colors):
            w=r[r['mode']==mode].pivot(index='seed',columns='encounter',values='drift')[labels]
            vals=w.to_numpy()
            axis=np.arange(len(labels))
            ax.plot(axis,np.median(vals,0),'-o',lw=2,label=name,c=col,ms=5)
            ax.fill_between(axis,*np.quantile(vals,[.25,.75],axis=0),color=col,alpha=.13)
        ax.set_xticks(axis,ticks)
        ax.set_title(title,pad=12,fontsize=12)
        ax.set_ylim(-.025,.72)
        ax.set_xlabel('Contact sweeps' if ax==axes[0] else '96 link-sweeps per encounter',labelpad=8)
        ax.grid(axis='y',alpha=.22)
        ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('Residual shift / initial separation')
    fig.suptitle('Orientation shift 64 sweeps after separation',fontsize=16)
    fig.subplots_adjust(top=.78,bottom=.23,wspace=.22)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,.93),ncol=3,frameon=False)
    fig.text(.5,.03,'Median across eight paired starts. Shading covers the middle half. Each side contributes equally.',ha='center',color='#455867')
    fig.savefig(D/'flyby.png',dpi=155)
if __name__=='__main__':check()

