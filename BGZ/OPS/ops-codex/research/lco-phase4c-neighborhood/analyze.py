from pilot import *
import networkx as nx
import csv,itertools
def axes(p):
    # rows of the per-block symmetry sets p H p^-1 or p^-1 H p in the two hands
    inv=p[:,0:1]*[1,-1,-1,-1]
    return [mul(p,inv),mul(inv,p)]
def shared(p,tol=1e-4):
    out=[]
    for a in axes(p):
        # candidate shared rotation must preserve the first block
        dist=np.linalg.norm(a[:,None,:,:]-a[0,:,None,:],axis=-1).min(2).max(0)
        out.append(int(sum(dist<tol)))
    return out

def rotations(p,tol=1e-4):
    # Project possible images of point zero to unit left/right multipliers.
    # Screen on one sample from every block, verify all vertices of survivors.
    out=[]
    for hand in [1,-1]:
        v=p.reshape(-1,4)*[1,hand,hand,hand]
        cand=mul(v,v[0]*[1,-1,-1,-1])
        t=mul(cand[:,None],v[None,::24])
        keep=((t@v.T).max(2).min(1)>1-.5*tol**2)
        t=mul(cand[keep,None],v[None])
        ix=(t@v.T).argmax(2)
        ok=np.linalg.norm(t-v[ix],axis=2).max(1)<tol
        assert all(len(set(row))==576 for row in ix[ok])
        moves=np.sum(np.any(ix[ok]//24!=np.arange(576)//24,axis=1))
        out.append((int(ok.sum()),int(moves)))
    return out
def shapes(p):
    v=p.reshape(-1,4)
    d=np.degrees(np.arccos((v@v.T).reshape(24,24,24,24).max((1,3)).clip(-1,1)))
    # Test all 5-subsets regardless of graph. Necessary pair signatures only.
    def near(angle):
        return abs(d-angle)<.05
    def cliques(edges,n):
        for c in nx.enumerate_all_cliques(nx.from_numpy_array(edges)):
            if len(c)>n:break
            if len(c)==n:yield c
    integrated=sum(1 for _ in cliques(near(36),5))
    alt=0
    cross=near(23.924)
    pairs=near(25.45)
    for triple in cliques(near(32.5),3):
        mask=cross[triple].all(0)
        alt+=np.triu(pairs[np.ix_(mask,mask)],1).sum()
    return d,integrated,int(alt)
def main():
    rows=[]
    for path in sorted(ROOT.glob('*_480.npz')):
        data=np.load(path)
        name,seed,_=path.stem.split('_')
        short=np.load(ROOT/f'{name}_{seed}_120.npz')
        assert np.allclose(short['p120'],data['p120'],atol=1e-10,rtol=0)
        for n in (0,20,60,120,240,480):
            p=data['p'+str(n)]
            assert np.max(abs(p@p.transpose(0,2,1)-H@H.T))<1e-9
            d,i,a=shapes(p)
            e=d[np.arange(24)[:,None],data['nb']]
            l,r=shared(p)
            gl=gr=ex=None
            if n in (0,120,480):
                (gl,x),(gr,y)=rotations(p)
                ex=x+y
                assert gl+gr==l+r+ex
            rows.append(dict(name=name,seed=seed,sweep=n,left=l,right=r,wholeL=gl,wholeR=gr,exchanges=ex,
                matched600=i,matched32=a,min_edge=e.min(),median_edge=np.median(e),max_edge=e.max(),
                active=int(data['log'][n-1,0]) if n else 0))
            if n==480:print(name,seed,l,r,ex,i,a,round(np.median(e),2))
    print('total signatures',sum(r['matched600']+r['matched32'] for r in rows))
    with (ROOT/'summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
