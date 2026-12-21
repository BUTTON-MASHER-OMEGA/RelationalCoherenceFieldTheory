from pulse import *
a=[];b=[]
for i in range(8):
    q=np.load('main'+str(i)+'.npz')['y'][-1,5::5,:120]
    u,d,v=np.linalg.svd(q,full_matrices=False)
    a.extend(unit(u[:,:,:4]*d[:,None,:4]))
    b.extend([make(i)[0][0]]*7)
a=np.array(a);g=gram(np.array(b))
for h in [1,.5]:
    v=evolve(a,(1-np.eye(120))[None],[512,1024,2048,4096],h)
    e=np.max(abs(gram(v)-g),axis=(2,3))
    print(h,(e<1e-4).sum(1),np.median(e,axis=1),flush=True)
    np.savez('long'+str(h)+'.npz',err=e)
