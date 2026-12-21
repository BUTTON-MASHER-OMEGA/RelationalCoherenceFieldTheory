from pulse import *
xs=[];refs=[];uc=[];full=[];proj=[]
for i in range(8):
    f=np.load('main'+str(i)+'.npz');p=f['y'][:,::5,:120];a,c,_,_=make(i)
    xs.extend(p.reshape(-1,120,24));refs.extend([a[0]]*32)
    uc.extend(unit(p@c.T).reshape(-1,120,4))
    full.extend(f['b'][0,:,::5].reshape(-1,120,24))
    z,d,v=np.linalg.svd(p,full_matrices=False)
    proj.extend(unit(z[:,:,:,:4]*d[:,:,None,:4]).reshape(-1,120,4))
refs=gram(np.array(refs))
def diff(x):
    return np.abs(gram(x)-refs).max((1,2)).reshape(8,4,8)
for name,x in [('original',uc),('best',proj)]:
    a=np.array(x);end=evolve(a,(1-np.eye(120))[None],[512],1)[0]
    d=diff(end);print(name,'restored by projection alone',sum((diff(a)[:,:,1:]<1e-4).ravel()),'end',np.sum(d[:,:,1:]<1e-4),np.median(d[:,:,1:],axis=(0,2)))
    np.savez(name+'.npz',start=diff(a),end=d)
# Compare at fixed elapsed time 160 regardless of pulse duration.
a=np.array(full).reshape(8,4,8,120,24)
out=[]
for j,p in enumerate([1,8,32,128]):
    z=evolve(a[:,j].reshape(-1,120,24),(1-np.eye(120))[None],[160-p],1)[0]
    out.append(z.reshape(8,8,120,24))
z=np.stack(out,1).reshape(-1,120,24)
err=np.sqrt(np.mean((gram(z)-refs)**2,axis=(1,2))).reshape(8,4,8)
err[:,:,0]=0
print(np.median(err,axis=0))
np.savez('equal.npz',rms=err)
