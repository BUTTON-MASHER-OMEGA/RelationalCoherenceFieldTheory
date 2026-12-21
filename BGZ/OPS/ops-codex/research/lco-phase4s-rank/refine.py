from experiment import *
for n in [5,8,13,24]:
    g=initial(n)
    if n!=8:g=g[[0,12,24]]
    run(g,mask(n,len(g)),1,'n'+str(n))
f=np.load('leak_2.npz')
run(f['end'],f['mask'],2,'extra',16000)
