from mixed import *
import pandas as pd
q=pd.read_csv('runs.csv')
ix=np.where(q.candidate384000.values[40:])[0]
def repeat(refined):
    f=np.load('mixed.npz')
    a=f['s0'][ix]
    t=0 if refined else 384000
    x=f['x0'][ix] if refined else f['x384000'][ix]
    ts=[];rates=[];snap=[];scores=[]
    while True:
        if t%1024==0:
            ts.append(t)
            d=field(x,a)@tr(x)
            rates.append(np.sqrt((((d+tr(d))*a)**2).sum((1,2))/192))
            scores.append(score(gram(x),a).mean(1))
            snap.append(gram(x)[:,np.triu_indices(24,1)[0],np.triu_indices(24,1)[1]])
        if t%384000==0 and t:
            np.savez('replay'+str(refined)+'.npz',ix=ix,t=ts,rates=rates,scores=scores,snap=snap,x=x,s=a)
            print(t,np.round(rates[-1],9),flush=True)
        if t==1920000:break
        h=(1 if t<48000 else 2 if t<384000 else 4) if refined else 8
        x=step(x,a,h);t+=h
if __name__=='__main__':repeat(int(sys.argv[1]))
