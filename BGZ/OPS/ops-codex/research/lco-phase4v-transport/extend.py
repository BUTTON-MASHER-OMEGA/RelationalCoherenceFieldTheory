from sim import *
f=np.load('main.npz')
y=f['x384000'];s=f['s384000']
for i in range(48000):
    y=step(y,s,32)
    if i+1 in (12000,24000,48000):
        d=field(y,s)@tr(y);v=d+tr(d)
        print(384000+32*(i+1),np.median(np.sqrt((v*v*abs(s)).sum((1,2))/192).reshape(4,8),1),flush=True)
np.savez('extended.npz',y=y,s=s)
