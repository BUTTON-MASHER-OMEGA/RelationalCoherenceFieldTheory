from immerse import *
def control(i):
    a,c,p,q=make(i);y=phase(i)
    s=np.zeros((144,144));s[:120,:120]=1-np.eye(120);s[120:,120:]=sign
    for name,m in zip(kinds,a):
        for mode,n in [('static',25),('live',25),('one',1)]:
            z=s.copy();z[p[:n],120+q[:n]]=z[120+q[:n],p[:n]]=1
            if mode=='static':z[120:]=0
            x=np.vstack([m@c,y])
            op=law(z)
            snap=[]
            for t in range(257):
                if t in [0,4,8,16,32,64,128,256]:snap.append(x)
                if t!=256:x=op(x,1)
            if mode=='static':assert abs(x[120:]-y).max()<1e-12
            np.savez('short'+str(i)+name+mode+'.npz',x=snap)
    print('short',i,flush=True)
if __name__=='__main__':
    for i in range(8):control(i)
