"""Single-thread matched Phase 4F experiment. Source packages are read-only."""
import sys,os,time,hashlib,json
from pathlib import Path
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
SRC=ROOT.parents[2]/'ops-antigravity/research/lco_phase4e_information'
sys.path.insert(0,str(SRC))
import model_dynamics as m
from threadpoolctl import threadpool_info
np=m.np
SEEDS=range(810,826)
ARMS=('continuous','late','disconnected')
def reflect(e):
    # Quaternion conjugation exchanges the two generator triples and reverses signs.
    return dict(e,u_core=m.qconj(e['v_core']),v_core=m.qconj(e['u_core']),
                p_ext0=m.qconj(e['p_ext0']),basis=-e['basis'][:,[3,4,5,0,1,2],:])
def sweep(p,steps,order,nb,e):
    for i in order:
        m.update_single_module(p,steps,int(i),nb[i],e['basis'][i],6)
def advance(e,p,first,last,coupled):
    x=p.copy()
    a=np.full(24,.1)
    saved={}
    for t in range(first,last+1):
        if t in m.STEP_RESET_SWEEPS:a.fill(.1)
        level=m.RAMP_LEVELS[t-1] if coupled else 0
        sweep(x,a,e['order'][t-1],e['stack'][level],e)
        if t in (56,112,192):saved[t]=x.copy()
    return saved
def run(seed):
    start=time.perf_counter()
    data={}
    rng=np.random.default_rng(89000+seed)
    warm_orders=[rng.permutation(np.arange(5,24)) for _ in range(56)]
    env=m.setup_environment(seed)
    for hand,e in enumerate((env,reflect(env))):
        warm=m.make_initial_state(e,0)
        steps=np.full(24,.1)
        for order in warm_orders:sweep(warm,steps,order,e['stack'][0],e)
        for bit in range(2):
            key=f'h{hand}b{bit}_'
            x=m.make_initial_state(e,bit)
            x[5:]=warm[5:]
            data[key+'initial']=x.copy()
            peak=advance(e,x,1,56,True)[56]
            disc=advance(e,x,1,56,False)[56]
            late=peak.copy()
            late[5:]=disc[5:]
            for name,state in zip(ARMS,(peak,late,disc)):
                data[key+name+'56']=state
                for t,y in advance(e,state,57,192,name!='disconnected').items():
                    data[key+name+str(t)]=y
    dest=ROOT/f'seed{seed}.npz'
    tmp=ROOT/f'seed{seed}.tmp.npz'
    np.savez_compressed(tmp,**data)
    tmp.replace(dest)
    print(seed,round(time.perf_counter()-start,2),flush=True)
if __name__=='__main__':
    info=threadpool_info()
    assert all(x['num_threads']==1 for x in info)
    meta=dict(threads=info,python=sys.version,numpy=np.__version__,seeds=list(SEEDS),
        hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (SRC/'model_dynamics.py',ROOT/'PLAN.md',ROOT/'run.py')})
    path=ROOT/'run.json'
    if path.exists():assert json.loads(path.read_text())['hashes']==meta['hashes']
    path.write_text(json.dumps(meta,indent=2))
    for seed in SEEDS:
        if not (ROOT/f'seed{seed}.npz').exists():run(seed)
