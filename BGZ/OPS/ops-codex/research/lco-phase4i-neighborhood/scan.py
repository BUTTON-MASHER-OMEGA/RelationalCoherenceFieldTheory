from simulate import *
import csv
from scipy.spatial import cKDTree
from collections import defaultdict,Counter
def write(path,rows,keys):
    with (D/path).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(keys.split())
        w.writerows(rows)
def shapes(p,d):
    # Necessary condition for the reference 600 shell, since each module has 24 vertices
    # and max cross-dot cannot exceed cos(36). Use full shell on all 5-cliques.
    g=nx.from_numpy_array(d>35.98)
    for group in nx.enumerate_all_cliques(g):
        if len(group)>5:break
        if len(group)==5 and m.shell_error_600(p[group])<1e-4:
            yield 'R',tuple(sorted(group))
    mask=abs(d-23.924)<.05
    for i,j in zip(*np.where(np.triu(abs(d-25.45)<.05,1))):
        for a,b,c in combinations(np.flatnonzero(mask[i]&mask[j]),3):
            if max(abs(d[a,b]-32.5),abs(d[a,c]-32.5),abs(d[b,c]-32.5))<.05:
                yield 'T',tuple(sorted((i,j,a,b,c)))
def sharing(p):
    # A clique must agree on the SAME nontrivial quaternion, including its hand.
    for h,arr in zip('LR',m.stabilizers(p)):
        z=arr.reshape(-1,4)
        keep=np.flatnonzero(abs(z[:,0])<.9)
        points=z[keep]
        ij=cKDTree(points).query_pairs(.01,output_type='ndarray')
        if not len(ij):continue
        dist=np.linalg.norm(points[ij[:,0]]-points[ij[:,1]],axis=1)
        for tol in (.0001,.01):
            edges=ij[dist<tol]
            if len(edges)<3:continue
            from scipy.sparse import coo_matrix
            from scipy.sparse.csgraph import connected_components
            adj=coo_matrix((np.ones(len(edges)),edges.T),shape=(len(keep),)*2)
            n,idx=connected_components(adj,directed=False)
            size=np.bincount(idx)
            ec=np.bincount(idx[edges[:,0]],minlength=n)
            for j in np.flatnonzero(size>=3):
                if ec[j]*2==size[j]*(size[j]-1):
                    cliques=[np.flatnonzero(idx==j)]
                else:
                    G=nx.Graph()
                    G.add_edges_from(edges[idx[edges[:,0]]==j].tolist())
                    cliques=nx.find_cliques(G)
                for clique in cliques:
                    if len(clique)<3:continue
                    members=tuple(sorted(keep[clique]//24))
                    if members[0]//5!=members[-1]//5:
                        yield h+str(tol),members
def scan(path):
    seed,graph,arm=path.stem.split('_')
    with np.load(path) as z:
        p=m.H@z['frames']
        a,b=z['edges'].T
        loads,flux,motion=z['loads'],z['flux'],z['motion']
    assert ''.join(kind(x) for x in p[0].reshape(5,5,24,4))==arm.replace("N","-")
    ident=[seed,graph,arm]
    events=defaultdict(list)
    base=[tuple(range(i,i+5)) for i in range(0,25,5)]
    distances=[]
    for t,x in enumerate(p[:129]):
        v=x.reshape(-1,4)
        d=np.degrees(np.arccos(np.clip((v@v.T).reshape(25,24,25,24).max((1,3)),-1,1)))
        distances.append(np.array([np.sort(d[np.ix_(ii,ii)][np.triu_indices(5,1)]) for ii in base]))
        for key in set(shapes(x,d))|set(sharing(x)):
            events[key].append(t)
    ev=[]
    for (key,group),ts in events.items():
        for run in np.split(ts,1+np.flatnonzero(np.diff(ts)>1)):
            ev.append(ident+[key,'-'.join(map(str,group)),len(group),len(set(i//5 for i in group)),run[0],run[-1],len(run)])
    groups=[]
    errors=np.sqrt(((np.array(distances)-distances[0])**2).mean(2))
    for j,ii in enumerate(base):
        assert arm[j]=="N" or 0 in events[arm[j],ii]
        assert kind(p[128,list(ii)])==next((k for k in 'RT' if 128 in events[k,ii]),'-')
        turn=motion[:128,list(ii)].mean(1)
        groups.append(ident+[j,arm[j],kind(p[128,list(ii)]),kind(p[-1,list(ii)]),errors[-1,j],turn.sum(),turn[-16:].sum()])
    links=[]
    for k,(i,j) in enumerate(zip(a,b)):
        if i//5==j//5:continue
        pair=''.join(sorted([arm[i//5],arm[j//5]]))
        for window,start in [('early',0),('middle',16),('late',112)]:
            stop=112 if start==16 else start+16
            vals=loads[start+1:stop+1,k]
            up,down=flux[start:stop,k].mean(0)
            links.append(ident+[i,j,pair,window,vals.mean(),vals.max(),up,down,up-down])
    return ev,groups,links
def export(paths):
    events=[];groups=[];links=[]
    for f in paths:
        a,b,c=scan(f)
        events.extend(a);groups.extend(b);links.extend(c)
    common='seed graph arm '
    write('events.csv',sorted(events),common+'signature modules size origins first last duration')
    write('groups.csv',groups,common+'slot start loaded released drift motion late_motion')
    write('contacts.csv',links,common+'i j pair window load peak up down net')
if __name__=='__main__':
    export(sorted(D.glob('12*.npz')))

