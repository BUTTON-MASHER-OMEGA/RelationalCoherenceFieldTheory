from run import *
rows=list(csv.DictReader((D/'pairs.csv').open()))
for L in ('1','4'):
    u,v=[np.array([float(r['coreUp'])/float(r['path']) for r in rows if r['held']=='0' and r['links']==L and r['core']==k]) for k in groups]
    print(L,u.mean(),v.mean(),np.quantile((v-u)[np.random.default_rng(407).integers(0,16,(20000,16))].mean(1),[.025,.975]))
# Extend only the unresolved endpoint using unchanged step history.
r,=[r for r in rows if r['end']=='-']
seed=int(r['seed'])
e=m.setup_environment(seed)
p=m.make_initial_state(e,0)
x=X[int(r['index'])][e['core_perm']]
if (-1)**seed*m.subset_chirality(x)[2]<0:x=m.qconj(x)
p[:5]=m.unit(m.mul(m.mul(e['u_core'],x),e['v_core']))
ang=m.sorted_pair_min_angles_deg(p[:5])
for start,n,L,part in [(112,32,0,'outside'),(0,32,int(r['links']),'all'),(32,80,0,'inside'),(112,80,0,'inside')]:
    if start!=112 or L or part=='outside':a=np.full(24,.1)
    for order in e['order'][start:start+n]:
        for i in order:
            if part=='outside' and i<5 or part=='inside' and i>=5:continue
            m.update_single_module(p,a,i,e['stack'][L][i],e['basis'][i],6)
    drift=np.mean((m.sorted_pair_min_angles_deg(p[:5])-ang)**2)**.5
    if start==32:assert abs(drift-float(r['residual']))<1e-10
    if part=='inside':print(seed,start+n-32,kind(p[:5]),drift,m.shell_error_600(p[:5]))
print("seed 909 sorted angles",m.sorted_pair_min_angles_deg(p[:5]), "gradient norm",np.linalg.norm(gradient(p,e["stack"][0])))
