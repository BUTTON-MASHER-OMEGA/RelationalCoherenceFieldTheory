"""Retrospective retained-edge component overlap; never used by operations."""
from common import *
def components(ids):
 g=nx.Graph();g.add_edges_from(DE[list(ids)])
 return [set(i for i in ids if int(DE[i,0]) in v) for v in nx.connected_components(g)]
def overlap(before,after):
 old,new=components(before),components(after);incidence=[[i for i,c in enumerate(old) if c&n] for n in new]
 return {'old_components':[sorted(c) for c in old],'new_components':[sorted(c) for c in new],
 'new_to_old_retained_edge_overlap':incidence,'overlap_merges':sum(len(row)>1 for row in incidence),
 'overlap_splits':sum(sum(i in row for row in incidence)>1 for i in range(len(old))),
 'old_without_retained_edge_continuation':[i for i in range(len(old)) if not any(i in row for row in incidence)],
 'new_without_retained_edge_predecessor':[i for i,row in enumerate(incidence) if not row],
 'interpretation':'Overlap counts only; disjoint replacement, merges and splits do not define unique loop identities.'}
def main():
 result=[]
 for summary in P.glob('*-frozen-summary.json'):
  s=json.loads(summary.read_text());before=s['diagnostics']['curvature']
  with gzip.open(P/f"{s['label']}-frozen.jsonl.gz",'rt') as f:
   for line in f:
    r=json.loads(line)
    if r['accepted'] and r['write_edges']:
     result.append({'label':s['label'],'family':r['family'],'site':r['site'],**overlap(before,r['diagnostics']['curvature'])})
 # Trajectory component overlaps are recovered from exact transport-delta replay.
 for rid in RUNS:
  for arm in ('native','expanded'):
   m,h,a=load(rid);f=apply(D1,pack(a));label=rid+'-'+arm
   with gzip.open(P/f'{label}-events.jsonl.gz','rt') as stream:
    for line in stream:
     r=json.loads(line)
     if r['accepted'] and r['delta'].get('transports'):
      before=f
      for edge in r['delta']['transports']:f^=COL[int(edge)]
      result.append({'label':label,'proposal':r['proposal'],'family':r['family'],**overlap(list(bits(before)),list(bits(f)))})
 dump('component-overlaps.json',result);print('Recorded retained-edge overlap merges, splits and unmatched components for all accepted frozen and trajectory transport changes.')
if __name__=='__main__':main()
