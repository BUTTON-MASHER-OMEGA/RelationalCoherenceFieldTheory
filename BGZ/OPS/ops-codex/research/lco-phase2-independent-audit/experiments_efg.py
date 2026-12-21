"""Receiving structure, transport-aware collective fits and resolution/stiffness audit."""
import gzip,itertools,math,sys
import numpy as np
from core import *
from fixtures import make
from experiments_dh import bank
sys.dont_write_bytecode=True;sys.path.insert(0,str(SUBJECT))

def fit(A,B):
    u,sv,vt=np.linalg.svd(B.T@A);Q=u@vt;raw=float(np.square(B-A).sum());res=float(np.square(B-A@Q.T).sum())
    a=A.mean(axis=0);b=B.mean(axis=0);na=np.linalg.norm(a);nb=np.linalg.norm(b)
    return {'raw_rms':math.sqrt(raw/len(A)),'residual_rms':math.sqrt(max(0,res)/len(A)),
            'rigid_fraction':1-res/raw if raw>1e-16 else 0.,'mean_angle_deg':math.degrees(math.acos(float(np.clip(a@b/(na*nb),-1,1)))) if na*nb>1e-12 else None,
            'Q_minus_I_F':float(np.linalg.norm(Q-np.eye(Q.shape[0]))),'input_rank':int(np.linalg.matrix_rank(A)),
            'gram_change_rms':float(np.sqrt(np.mean(np.square(B@B.T-A@A.T)))),'Q':Q}

def common_frame(s,vertices,tree_edges=None,root=None):
    root=vertices[0] if root is None else root;allowed=set(vertices);Ts={root:np.eye(s.m.shape[1])};todo=[root]
    eligible=set(range(len(s.cids))) if tree_edges is None else set(tree_edges)
    while todo:
        v=todo.pop(0)
        for e in np.flatnonzero(s.inc[v]):
            if e not in eligible:continue
            u,w=s.ends[e];other=int(u if w==v else w)
            if other not in allowed or other in Ts:continue
            # Matrix into v, mapping other -> v, then to root.
            Ts[other]=Ts[v]@(s.U[e] if v==w else s.U[e].T);todo.append(other)
    if len(Ts)!=len(vertices):raise ValueError('common-frame tree disconnected')
    return np.stack([Ts[v]@s.m[v] for v in vertices]),Ts

def gauges(s,Qs):
    z=s.clone()
    for v,Q in enumerate(Qs):z.m[v]=Q@s.m[v];z.H[v]=Q@s.H[v]
    for e,(u,v) in enumerate(s.ends):z.U[e]=Qs[v]@s.U[e]@Qs[u].T
    return z

def diagnostics(a,b,recv,bc,ic):
    A,Ta=common_frame(a,recv,ic);B,Tb=common_frame(b,recv,ic)
    f=fit(A,B);old=a.ell();new=b.ell()
    hol=[];relative=[]
    for st,Ts,M in ((a,Ta,A),(b,Tb,B)):
        hol.append(max(float(np.max(np.abs(Ts[int(st.ends[e][1])]@st.U[e]@Ts[int(st.ends[e][0])].T-np.eye(st.m.shape[1])))) for e in ic))
        e=bc[0];u,v=st.ends[e];r=int(v if int(v) in set(recv) else u);ref=Ts[r]@st.transport(e,r);mean=M.mean(axis=0)
        relative.append(float(mean@ref/np.linalg.norm(mean)) if np.linalg.norm(mean)>1e-12 else None)
    return {'internal_total_before':float(old[ic].sum()),'internal_total_after':float(new[ic].sum()),
            'internal_mean_before':float(old[ic].mean()),'internal_mean_after':float(new[ic].mean()),
            'internal_variance_before':float(old[ic].var()),'internal_variance_after':float(new[ic].var()),
            'boundary_total_before':float(old[bc].sum()),'boundary_total_after':float(new[bc].sum()),
            'internal_transport_change_max':float(np.max(np.abs(a.U[ic]-b.U[ic]))),'internal_loop_identity_errors':hol,
            'mean_vs_first_external_reference_cosines':relative,**f}

def receiving(topology='dense',theta=math.radians(7.5),contacts=1,distribution='spread',multiplicity=1,pins=False,outward=False,incoming=math.pi/2,plane=1,permutation=None):
    d=4;m={'s_0':np.eye(d)[0]};edges=[];recv=[f'r_{i}' for i in range(8)]
    for i,v in enumerate(recv):
        phi=2*math.pi*(i if permutation is None else permutation[i])/8;m[v]=np.array([math.cos(theta),0.,math.sin(theta)*math.cos(phi),math.sin(theta)*math.sin(phi)])
    bc=[];ic=[]
    for k in range(contacts):
        cid=f'b_{k}';edges.append((cid,'s_0',recv[0 if distribution=='concentrated' else k],0));bc.append(cid)
    # Keep the number and orientation distribution of vertices constant across contact counts;
    # unused seed pads become isolated, and are never hidden active constraints.
    for k in range(3):
        v=f'pad_{k}';m[v]=np.eye(d)[0]
        if k<4-contacts:edges.append((f'seed_pad_{k}','s_0',v,0))
    for k in range(2):v=f'neg_{k}';m[v]=-np.eye(d)[0];edges.append((f'seed_neg_{k}','s_0',v,0))
    target=math.cos(incoming)*np.eye(d)[0]+math.sin(incoming)*np.eye(d)[plane]
    m['guide']=target;edges.append(('seed_guide','s_0','guide',0))
    pairs=[(i,(i+1)%8) for i in range(8)] if topology=='sparse' else [(i,j) for i in range(8) for j in range(i+1,8)]
    for i,j in pairs:
        for rep in range(multiplicity):
            cid=f'int_{i}_{j}_{rep}';edges.append((cid,recv[i],recv[j],0));ic.append(cid)
    if pins:
        for i,v in enumerate(recv):m[f'pin_{i}']=np.eye(d)[0];edges.append((f'pin_edge_{i}',v,f'pin_{i}',0))
    if outward:
        m['outside']=m['r_4'].copy();edges.append(('outward','r_4','outside',0))
    s=make(m,edges);r=[s.vi[v] for v in recv];b=[s.ei[e] for e in bc];internal=[s.ei[e] for e in ic]
    # Same source ordering: boundary mixes, internal mixes, then resultants per receiver.
    ops=[]
    for v in r+([s.vi['outside']] if outward else []):
        inc=list(np.flatnonzero(s.inc[v]));ordered=[e for e in inc if e in b]+[e for e in inc if e not in b]
        for e in ordered:
            for a in (.1,.25,.5,1.):ops.append({'id':f'mix_{v}_{e}_{a}','kind':'neighbor','v':v,'e':int(e),'alpha':a})
        for a in (.25,.5,1.):ops.append({'id':f'res_{v}_{a}','kind':'resultant','v':v,'alpha':a})
    return s,{'mu':{s.vi['s_0']:target},'label':'receiving_seed'},ops,r,b,internal

def structure():
    from lco_p2_core.experiments_cd import build_receiving_neighborhood_fixture,compute_collective_orientation_diagnostics
    source=[];new=[];gaugecontrols=[];trace=gzip.open(OUT/'E_receiving_traces.jsonl.gz','wt',encoding='utf-8');rng=np.random.default_rng(2026120301)
    cases=[(topo,spread,c) for topo in ('sparse_C8','dense_K8') for spread in ('loose','tight','perfect') for c in (1,4)]
    cases +=[(topo,spread,2) for topo in ('sparse_C8','dense_K8') for spread in ('loose','tight')]
    for topo,spread,c in cases:
        st,p,op,vs,bc,ic=build_receiving_neighborhood_fixture(topo,spread,c);s=State.from_source(st);seed=event_from_source(s,p);ops=[op_from_source(s,x) for x in op]
        r=[s.vi[v] for v in vs];b=[s.ei[e] for e in bc];ii=[s.ei[e] for e in ic];run=run_pair(s,seed,ops,periods=3,trace=trace,tag=f'E_source/{topo}/{spread}/{c}')
        own=diagnostics(s,run['final_C'],r,b,ii)
        source.append({'topology':topo,'spread':spread,'contacts':c,'published_case':not(spread=='loose' and c==4),**strip_run(run),'orientation_C':own,'orientation_S':diagnostics(s,run['final_S'],r,b,ii)})
        # Apply the same independent site frames to both snapshots; transports and anchors transform too.
        Qs=[np.linalg.qr(rng.normal(size=(4,4)))[0] for v in s.names];ga=gauges(s,Qs);gb=gauges(run['final_C'],Qs)
        corrected=diagnostics(ga,gb,r,b,ii);naive=fit(ga.m[r],gb.m[r]);raw=fit(s.m[r],run['final_C'].m[r])
        gaugecontrols.append({'topology':topo,'spread':spread,'contacts':c,'original_common_frame':own,'gauged_common_frame':corrected,
                              'original_naive':raw,'gauged_naive':naive,'mismatch_invariance_error':float(np.max(np.abs(s.ell()-ga.ell()))),
                              'corrected_fraction_error':abs(own['rigid_fraction']-corrected['rigid_fraction'])})
    # A bounded list of matched structural controls, rather than a large factorial search.
    specs=[]
    for topo in ('sparse','dense'):
        for mult in (1,2):specs.append({'topology':topo,'multiplicity':mult})
        for dist in ('spread','concentrated'):specs.append({'topology':topo,'contacts':4,'distribution':dist})
        for theta in (0.,math.radians(7.5),math.radians(38.)):specs.append({'topology':topo,'theta':theta,'outward':True})
        specs.append({'topology':topo,'pins':True});specs.append({'topology':topo,'incoming':math.pi/6});specs.append({'topology':topo,'plane':2})
        # Equal INTERNAL edge mean under different connectivity, with appropriately reported distributions.
        for mean in (.02,.10):
            factor=1-math.cos(math.pi/4) if topo=='sparse' else 8/7
            specs.append({'topology':topo,'theta':math.asin(math.sqrt(mean/factor)),'matched_mean_target':mean})
    # Same graph and same mode multiset; find equal edge mean with distinct edge variance.
    groups={};matched=None
    for _ in range(256):
        perm=tuple(rng.permutation(8));dots=[math.cos(2*math.pi*(perm[i]-perm[(i+1)%8])/8) for i in range(8)];key=round(sum(dots),10);var=float(np.var(dots))
        if key in groups and abs(groups[key][1]-var)>1e-5:matched=(groups[key][0],perm);break
        groups[key]=(perm,var)
    if matched:
        for perm in matched:specs.append({'topology':'sparse','theta':math.radians(38.),'permutation':perm,'matched_variance_pair':True})
    for i,spec in enumerate(specs):
        kw={k:v for k,v in spec.items() if k not in ('matched_mean_target','matched_variance_pair')};s,p,ops,recv,b,ii=receiving(**kw)
        run=run_pair(s,p,ops,periods=3,trace=trace,tag='E_controls/'+str(i));outward_index=s.ei.get('outward')
        outwardevents=[x for x in run['records'] if x['committed_C'] and outward_index is not None and x['C']['de'][outward_index]>TOL]
        new.append({'case':i,'spec':spec,'vertices':len(s.names),'edges':len(s.cids),**strip_run(run),'orientation_C':diagnostics(s,run['final_C'],recv,b,ii),
                    'outward_generation_events':len(outwardevents),'outward_newly_enabled_events':sum(x['enabled_outside_generation'] for x in outwardevents)})
    trace.close();dump('E_source_fixture_reproduction.json',source);dump('E_structural_controls.json',new);dump('F_site_frame_controls.json',gaugecontrols)
    print('Receiving original cases:',len(source),'additional structural controls:',len(new),flush=True)

def orientation_counterexamples():
    a=make({0:np.array([1.,0.]),1:np.array([1.,0.]),2:np.array([1.,0.])},[('e',0,1,0),('external_reference',2,0,0)]);b=a.clone();b.m[:2]=np.array([0.,1.])
    Q=[np.eye(2),np.diag([1.,-1.]),np.eye(2)];ga=gauges(a,Q);gb=gauges(b,Q)
    A,_=common_frame(ga,[0,1]);B,_=common_frame(gb,[0,1])
    minimal={'original_naive':fit(a.m[:2],b.m[:2]),'gauged_naive':fit(ga.m[:2],gb.m[:2]),'transport_aware':fit(A,B),
             'internal_mismatches':[a.ell(),b.ell(),ga.ell(),gb.ell()],'frames':Q,
             'interpretation':'Two receiving vertices plus an unchanged external reference. Same snapshots and a pure site-frame relabeling change the naive rigid fraction 1 to 0; common-frame transport recovers 1. The boundary mismatch rises 0 to 1 in every convention.'}
    R90=np.array([[0.,-1.],[1.,0.]])
    pure=gauges(a,[R90,R90,np.eye(2)])
    pure_gauge={'naive_orientation':fit(a.m[:2],pure.m[:2]),'edge_mismatch_before':a.ell(),'edge_mismatch_after':pure.ell(),
                'interpretation':'Pure frame change only: raw modes suggest a rigid 90-degree turn but all boundary and internal mismatches are unchanged. Transports, including the external reference edge, transform.'}
    # Non-flat triangle: two spanning trees give different path conventions.
    R=np.array([[0.,-1.],[1.,0.]])
    a=make({0:np.array([1.,0.]),1:np.array([1.,0.]),2:np.array([1.,0.])},[('01',0,1,0),('12',1,2,0),('02',0,2,0,R)])
    b=a.clone();b.m[1]=angle(.4);b.m[2]=angle(.8)
    paths=[]
    for tree in ([0,1],[2,1]):
        A,_=common_frame(a,[0,1,2],tree);B,_=common_frame(b,[0,1,2],tree);paths.append({'tree_edges':tree,'fit':fit(A,B),'initial_gram':A@A.T,'final_gram':B@B.T})
    # Independent root-frame choice at the final snapshot preserves every instantaneous
    # relational observable but changes the across-snapshot displacement denominator.
    s,seed,ops,recv,bc,ic=receiving('dense');run=run_pair(s,seed,ops,periods=3);f=run['final_C']
    R4=np.eye(4);R4[:2,:2]=R90;changed=gauges(f,[R4 for _ in s.names])
    root_control={'original':diagnostics(s,f,recv,bc,ic),'independently_gauged_final':diagnostics(s,changed,recv,bc,ic),
                  'relational_invariance_error':float(np.max(np.abs(f.ell()-changed.ell()))),
                  'interpretation':'Procrustes residual and pairwise Gram changes are invariant to independent root bases. Mean turn angle, raw displacement and rigid-fraction denominator require an across-snapshot frame convention.'}
    dump('F_orientation_counterexamples.json',{'minimal_frame_counterexample':minimal,'pure_gauge_control':pure_gauge,'independent_final_root_frame':root_control,'nonflat_path_controls':paths,
        'nonflat_loop_holonomy':R.T,'holonomy_trace':float(np.trace(R)), 'loop_unchanged':True,
        'scope':'No globally path-independent common frame exists for the non-flat triangle; tree results are explicitly conditional conventions.'})

def resistance():
    rows=[];resolution=[]
    angles=[1e-6,1e-4,.001,.01,.1,.5,1,2,5,10,15,30,45,90]
    for K in (1,2,4,7,15,31,63,127):
        n=K+2
        def C(t):
            a=1-math.cos(t);b=1-math.sin(t);S=K*a+b;SS=K*a*a+b*b
            return S/n+SS/n-(S/n)**2
        def derivative(t):
            a=1-math.cos(t);ap=math.sin(t);b=1-math.sin(t);bp=-math.cos(t);S=K*a+b;Sp=K*ap+bp
            return (Sp+2*K*a*ap+2*b*bp)/n-2*S*Sp/n**2
        lo=0.;hi=math.pi/2
        for _ in range(70):
            mid=(lo+hi)/2
            if derivative(mid)<0:lo=mid
            else:hi=mid
        root=(lo+hi)/2
        rows.append({'K':K,'slots':n,'raw_equilibrium_angle':math.atan(1/K),'B1_stationary_angle':root,'K_times_B1_angle':K*root,
                     'B1_derivative_at_zero':-3/n+2/n**2,'B1_curvature_at_zero':1-2*(K+1)/n**2,
                     'curvature_small_root_estimate':(3/n-2/n**2)/(1-2*(K+1)/n**2)})
        for deg in angles:
            t=math.radians(deg);a=1-math.cos(t);raw=K*a;quadratic=K*t*t/2
            resolution.append({'K':K,'angle_deg':deg,'raw_aligned_only_cost':raw,'small_angle_quadratic':quadratic,
                               'driven_relational_delta':K*a-math.sin(t),'B1_driven_delta':C(t)-C(0),'accepted_B1':C(t)-C(0)<-TOL,
                               'aligned_only_B1_delta':K*a/(K+1)+K*a*a/(K+1)**2,'aligned_only_accepted':False})
    # Same perfectly aligned receiving cells, different finite interpolation resolutions;
    # fixed external source, receiver nodes compliant, optional fixed east pins.
    accommodation=[]
    for topo in ('sparse','dense'):
        for pins in (False,True):
            for alphas in ((.5,1.),(.1,.25,.5,1.),(.001,.01,.05,.1)):
                s,p,_,recv,b,ii=receiving(topo,theta=0,pins=pins);ops=bank(s,'neighbor',alphas,recv)+bank(s,'resultant',alphas,recv)
                run=run_pair(s,p,ops,periods=8)
                accommodation.append({'topology':topo,'external_east_pins':pins,'alphas':alphas,'period_budget':8,**strip_run(run),
                                      'diagnostics':diagnostics(s,run['final_C'],recv,b,ii)})
    dump('G_stiffness.json',rows);dump('G_resolution_sweep.json',resolution);dump('G_compliant_and_anchored.json',accommodation)
    from lco_p2_core.experiments_cd import _build_c0a_immediate_resistance_fixture
    same=[]
    for alphas in ((.5,1.),(.1,.25,.5,1.)):
        src,sp,sops=_build_c0a_immediate_resistance_fixture(alphas);s=State.from_source(src);seed=event_from_source(s,sp);ops=[op_from_source(s,o) for o in sops]
        recv=[s.vi[v] for v in ['u1']+[f'c{i}' for i in range(1,8)]]
        for resultants in (False,True):
            stream=ops+(bank(s,'resultant',alphas,recv) if resultants else [])
            rr=run_pair(s,seed,stream,periods=2)
            same.append({'alphas':alphas,'include_resultants':resultants,**strip_run(rr)})
    dump('G_same_fixture_generator_control.json',same)
    print('Angular resolution probes:',len(resolution),'compliant/anchored runs:',len(accommodation),flush=True)

def regional_control():
    m={v:np.array([1.,0.]) for v in ('hub','u1','u2','u3','out1','out2','out3')};m['u3']=np.array([-1.,0.])
    es=[('h1','hub','u1',0),('h2','hub','u2',0),('h3','hub','u3',0),('tail1','u1','out1',0),('tail2','out1','out2',0),('tail3','out2','out3',0)]
    s=make(m,es);seed={'mu':{s.vi['hub']:np.array([0.,1.])}}
    ops=[{'id':name,'kind':'neighbor','v':s.vi[v],'e':s.ei[e],'alpha':a} for name,v,e,a in [('hop1','u1','h1',.5),('hop2','out1','tail1',.5),('hop3','out2','tail2',.5),('leaf','u3','h3',1.)]]
    with gzip.open(OUT/'F1_regional_trace.jsonl.gz','wt',encoding='utf-8') as f:r=run_pair(s,seed,ops,trace=f,tag='F1_independent')
    sr=evaluate(s,seed);_,ed=shells(s,sr['affected_edges'],sr['written_vertices']);outer=float(r['final_C'].ell()[ed>0].sum())
    dump('F1_additive_accounting.json',{'initial_state':s.snapshot(),**strip_run(r),'shell_indices':{str(k):np.flatnonzero(ed==k) for k in set(ed)},
         'outer_before':float(s.ell()[ed>0].sum()),'outer_after':outer,'shell_partition_final':{str(k):float(r['final_C'].ell()[ed==k].sum()) for k in set(ed)}})

if __name__=='__main__':structure();orientation_counterexamples();resistance();regional_control()
