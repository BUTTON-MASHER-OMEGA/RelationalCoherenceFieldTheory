from replay import *
from experiment import graph,SEEDS
def data():
    xx=[];graphs=[];ws=[];refs=[];prev=[]
    for a in ['size','memA','memB']:
        for s in SEEDS:
            z=np.load(J/f'{s}_{a}_12.npz')
            xx.append(m.H@z['frames'][0]);prev.append(m.H@z['frames'][-1]);refs.append(z['refs'])
            nb,_=graph(12,4,np.arange(6),np.arange(12),0)
            for i,j in z['edges']:nb[i].append(j);nb[j].append(i)
            graphs.append([sorted(row) for row in nb])
            ws.append([.05 if a==('memA' if i<6 else 'memB') else 0 for i in range(18)])
    x=np.array(xx)
    assert np.allclose(x[:8],x[8:16]) and np.allclose(x[:8],x[16:])
    return x,graphs,np.array(ws),refs,np.array(prev)
if __name__=='__main__':
    p,graphs,w,refs,prev=data()
    for name,h,n in cases():
        method='mid' if name=='half' else name
        solve(p,graphs,method,h,n,'contact_'+name,w=w)
