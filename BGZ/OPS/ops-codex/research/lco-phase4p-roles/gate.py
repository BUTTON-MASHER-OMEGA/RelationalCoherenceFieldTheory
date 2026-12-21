from predict import *
def margin(q,c,w):
    scores=np.sort(choices(weights(q),c)[1][:,:6]@w)
    return scores[-1]-scores[-2]
def test():
    w=fit()[0]
    data=[]
    for name in ['X0.16','replicate_source','replicate_target']:
        z=np.load(O/(name+'.npz'))
        ref=np.load(D/'match909.npz')['target' if name.endswith('target') else 'source'].reshape(5,24,4)
        c=roles(ref,'X')[0]
        for q,y in zip(z['x'],z['y']): data.append((margin(q,c,w),kind(y)=='T'))
    scores,hit=map(np.array,zip(*data))
    thresholds=np.r_[-np.inf,np.sort(scores),np.inf]
    cut=thresholds[np.argmax([(np.mean(scores[hit]>v)+np.mean(scores[~hit]<=v))/2 for v in thresholds])]
    print('cut',cut)
    out=[]
    for name in ['small','large']:
        a=np.load(name+'_early.npz')
        y=np.load(name+'.npz')
        for t in [0,8,32]:
            v=np.array([margin(q,c,w) for q,c in zip(a['p'+str(t)],a['c'])])
            h=y['ll']=='T'
            d=v[h,None]-v[~h]
            row=dict(arm=name,t=t,threshold=cut,auc=((d>0)+.5*(d==0)).mean(),tp=sum(v[h]>cut),fn=sum(v[h]<=cut),tn=sum(v[~h]<=cut),fp=sum(v[~h]>cut))
            out.append(row)
    z=pd.DataFrame(out)
    print(z.to_string(index=False))
    z.to_csv('gate.csv',index=False)
if __name__=='__main__':test()
