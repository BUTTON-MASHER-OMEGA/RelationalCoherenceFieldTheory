from pathlib import Path
from itertools import combinations
from collections import Counter
import sys,json,gzip,hashlib,time,importlib.util
import numpy as np
import networkx as nx
P=Path(__file__).resolve().parent;ROOT=P.parents[3];SOURCE=ROOT/'projects/ops-antigravity/research/phase_b1_600cell_dynamics';PHASEA=P.parent/'phase-a-audit-2026-11-28'
sys.path.insert(0,str(SOURCE));import phase_b1_engine as subject
from operations import Operations
RUNS=['B1_C_fixed','B1_W_fixed','B1_C_adaptive','B1_W_adaptive']
data=json.loads((PHASEA/'ensemble.json').read_text());mat=np.load(PHASEA/'matrices.npz');edges=np.array(data['simplices'][1]);adj=mat['adj'];nb=np.array([np.flatnonzero(row) for row in adj]);ei={tuple(e):i for i,e in enumerate(edges)};ne=np.array([[ei[tuple(sorted((v,int(u))))] for u in ns] for v,ns in enumerate(nb)]);op=Operations(edges,nb,ne)
topo=subject.SubstrateTopology(120,720,tuple(map(tuple,edges)),ei,nb,ne)
pair_edges=[];pair_vertices=[]
for v in range(120):
 for u,w in combinations(nb[v],2):pair_edges.append([ei[tuple(sorted((v,int(u))))],ei[tuple(sorted((v,int(w))))]]);pair_vertices.append(sorted([v,int(u),int(w)]))
assert len(pair_edges)==len(set(tuple(sorted(e)) for e in pair_edges))==7920
pair_edges=np.array(pair_edges);pair_vertices=np.array(pair_vertices)
def dump(name,value): (P/name).write_text(json.dumps(value,indent=2,default=lambda x:x.tolist() if isinstance(x,np.ndarray) else x.item())+'\n',encoding='utf-8')
def pack(x):return sum(1<<int(i) for i in np.flatnonzero(x))
def bits(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
def apply(rows,x):return sum(1<<i for i,r in enumerate(rows) if (r&x).bit_count()%2)
D1=[pack(r) for r in mat['D1']];D2=[pack(r) for r in mat['D2']];COL=[pack(mat['D1'][:,i]) for i in range(720)];DE=np.array(data['dual_edges']);BELT=[pack(r) for r in mat['belts']]
meta=np.load(SOURCE/'diagnostics/diagnostic_bases_metadata.npz');FIVE={k:[pack(r) for r in meta[k]] for k in meta.files if k!='L_belt_1440x720'}
def statehash(m,h,a):return hashlib.sha256(np.ascontiguousarray(m,dtype='<f8').tobytes()+np.ascontiguousarray(h,dtype='<f8').tobytes()+np.ascontiguousarray(a,dtype='uint8').tobytes()).hexdigest()
def load(rid,which='final',folder=SOURCE/'states'):
 f=np.load(folder/f'{rid}_initial_final.npz');return [f[f'{which}_{k}'].copy() for k in ('modes','anchors','transports')]
def diag(a):
 f=apply(D1,pack(a));g=nx.Graph();g.add_edges_from(DE[list(bits(f))]);components=list(nx.connected_components(g));degrees=dict(g.degree());assert apply(D2,f)==0
 return {'curvature':list(bits(f)),'weight':f.bit_count(),'components':len(components),'simple_cycles':sum(all(degrees[v]==2 for v in c) for c in components),'degree4':sum(d==4 for d in degrees.values()),'degree_hist':dict(Counter(degrees.values())),
 'belt_readings':list(bits(apply(BELT,pack(a)))),'fivefold_readings':{k:list(bits(apply(rows,pack(a)))) for k,rows in FIVE.items()}}
def score(m,h,a,vertices):return op.scores(m[None],h[None],a[None],np.array(vertices)[None])[0]
def replay_delta(m,h,a,delta,verify=True):
 for key,arr in (('modes',m),('anchors',h),('transports',a)):
  for i,change in delta.get(key,{}).items():
   i=int(i)
   if verify:assert np.array_equal(arr[i],change['prev'])
   arr[i]=change['next']
def stage_a():
 results=[]
 for rid in RUNS:
  m,h,a=load(rid,'initial');ck=np.load(SOURCE/'checkpoints'/f'{rid}_checkpoints.npz');checkpoints={}
  for i,p in enumerate(ck['proposal_indices']):checkpoints.setdefault(int(p),[]).append(i)
  def check(p):
   for i in checkpoints.get(p,[]):
    assert np.array_equal(m,ck['modes'][i]) and np.array_equal(h,ck['anchors'][i]) and np.array_equal(a,ck['transports'][i]);assert statehash(m,h,a)==str(ck['state_hashes'][i])
  check(0);count=0
  with gzip.open(SOURCE/'ledgers'/f'{rid}_events.jsonl.gz','rt',encoding='utf-8') as f:
   for n,line in enumerate(f,1):
    r=json.loads(line);assert r['proposal_index']==n
    if r['accepted']:count+=1;assert r['accepted_event_index']==count;replay_delta(m,h,a,r['delta'])
    else:assert r['delta']=={}
    check(n)
  expected=load(rid);assert all(np.array_equal(x,y) for x,y in zip((m,h,a),expected));actualhash=statehash(m,h,a);assert actualhash==str(np.load(SOURCE/'states'/f'{rid}_initial_final.npz')['final_state_sha256'])
  scores=score(m,h,a,list(range(120)));diagnostic=diag(a)
  with gzip.open(SOURCE/'diagnostics'/f'{rid}_diagnostics.jsonl.gz','rt') as f:last=list(map(json.loads,f))[-1]
  assert np.isclose(scores.sum(),last['total_parent_lco_score'],atol=1e-12)
  results.append({'run':rid,'hash':actualhash,'accepted_events':count,'proposals':n,'checkpoints':len(ck['proposal_indices']),'scores':scores,'score_total':scores.sum(),'diagnostics':diagnostic,'saved_final_diagnostics':last})
  dump(f'{rid}-endpoint-verification.json',results[-1]);print(rid,'replay',diagnostic['weight'],diagnostic['components'],flush=True)
 dump('endpoints.json',results)
if __name__=='__main__':stage_a()
