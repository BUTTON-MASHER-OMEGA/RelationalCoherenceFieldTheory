from experiment import *
for h in [64,32]:
    f=np.load('long_'+str(h//2)+'.npz')
    a=ref(24)@ref(24).T
    target=np.where(np.abs(a)==.5,-.5,1.)
    m=f['mask'][8:16]
    assert np.all(target[m[0].astype(bool)]==-.5) and np.linalg.matrix_rank(target)==2
    y=run(f['end'][8:16],m,h,'native',512000)
    print('max target error',np.abs(y-target).max(),flush=True)
