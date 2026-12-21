from sim import *
from scipy.signal import find_peaks
f=np.load('replay0.npz')
assert f['ix'][-1]==23
for h in [4,2]:
    s=f['s'][-1:];x=f['x'][-1:].copy()
    z=[];pair=np.triu_indices(24,1)
    for t in range(0,160000,h):
        if t%16==0:z.append(gram(x)[0][pair])
        x=step(x,s,h)
    a=np.array(z)
    sel=a[:5000].std(0).argmax()
    z0=a[:5000]-a[:5000].mean(0)
    power=np.sum(abs(np.fft.rfft(z0,n=10000,axis=0))**2,1)
    corr=np.fft.irfft(power)[:2501]
    lag=find_peaks(corr)[0][0]
    def error(v,k):return np.sqrt(((v[k:]-v[:-k])**2).mean()/v.var(0).mean())
    k=min(range(max(1,lag-20),lag+21),key=lambda j:error(a[:5000],j))
    print('h',h,'period',k*16,'train',error(a[:5000],k),'test',error(a[5000:],k),'pair',pair[0][sel],pair[1][sel],a[:,sel].min(),a[:,sel].max(),'live',s[0][pair][sel])
    np.savez('witness'+str(h)+'.npz',a=a,k=k,s=s,sel=sel)
