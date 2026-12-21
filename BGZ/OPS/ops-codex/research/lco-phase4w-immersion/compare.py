from measure import *
def run():
    r=[]
    for i in range(8):
        for name in kinds:
            for mode in ['static','live','one','rigid','refined']:
                path='short'+str(i)+name+mode if mode not in ['rigid','refined'] else 'rigid'+str(i)+'_'+('4' if mode=='rigid' else '2')+name
                if not Path(path+'.npz').exists():continue
                x=np.load(path+'.npz')['x']
                g=gram(x[:,:120])
                for t,v in zip(([0,32,128,512,1024,2048,4096] if mode in ['rigid','refined'] else [0,4,8,16,32,64,128,256]),g):
                    d=v-g[0];e=v.reshape(5,24,5,24).max((1,3))
                    angle=np.degrees(np.arccos(np.clip(e[np.triu_indices(5,1)],-1,1)))
                    r.append(dict(mode=mode,arm=name,trial=i,t=t,within=rms(d[same]),between=rms(d[cross]),pr=14400/(v*v).sum(),score=loss(v),min_angle=angle.min(),max_angle=angle.max()))
    d=pd.DataFrame(r);d.to_csv('controls.csv',index=False)
    print(d[d.t.isin([32,128,4096])].groupby(['mode','t','arm'])[['within','between','pr']].median().round(5).to_string())
    print(d[d.t==4096].groupby('arm')[['min_angle','max_angle']].median())
if __name__=='__main__':run()
