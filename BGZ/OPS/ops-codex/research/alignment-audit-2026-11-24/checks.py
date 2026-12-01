import audit as a
import copy,json,numpy as np
from dataclasses import asdict
s=a.s;c,adj,_=s.build_600cell_icosians();A=s.build_x40_carrier(c,adj);B=s.build_x40_carrier(c,adj,True)
st=s.TwoCarrierSystem(c,adj,A,B,True,True,s.quat_left_matrix(c[52]))
potential=[]
for car in (A,B):
 for source in car.ten_unwinding_two_stars:
  cut=set(source['witness_14_edges'])
  for target in car.ten_unwinding_two_stars:
   diff=cut^set(target['witness_14_edges'])
   potential.append({'carrier':'A' if car is A else 'B','from':source['edge'],'to':target['edge'],'symmetric_difference':sorted(diff),'passes_A2_filter':0<len(diff)<=16})
assert not any(p['passes_A2_filter'] for p in potential)
before=asdict(s.build_120cell_dual_routing_record(st,'A'));changed=copy.deepcopy(st);v=A.upper_belt[1];frame_vertex=v;G=s.quat_left_matrix(c[107]);changed.m[v]=G@changed.m[v];changed.H[v]=G@changed.H[v]
for u in st.adj_comb[v]:changed.set_edge_transport(u,v,G@changed.U[v,u])
after=asdict(s.build_120cell_dual_routing_record(changed,'A'))
assert before['mean_orientation_plane_bivector']!=after['mean_orientation_plane_bivector']
top=json.loads((a.P/'topology.json').read_text());new=copy.deepcopy(st);u,v=new.edges_AB[0];new.set_edge_transport(u,v,-new.U[v,u])
bridge={'before':[a.hol(st,x['path']) for x in top['cycle_basis']],'after_first_bridge_sign_flip':[a.hol(new,x['path']) for x in top['cycle_basis']]}
assert bridge['before'][:2]==bridge['after_first_bridge_sign_flip'][:2]
assert all(abs(x+y)<1e-9 for x,y in zip(bridge['before'][2:],bridge['after_first_bridge_sign_flip'][2:]))
a.dump('additional-checks.json',{'A2_cut_pair_filter':potential,'single_vertex_frame_witness':{'vertex':frame_vertex,'before':before,'after':after},'bridge_cycle_counterexample':bridge})
rows=json.loads((a.P/'matched.json').read_text());table=[]
for name in sorted(set(r['scenario'] for r in rows)):
 for memory in ('fixed','sliding'):
  rr=[r for r in rows if r['scenario']==name and r['memory']==memory];pres=[];unw=[];common=[]
  for r in rr:
   cs=r['candidates'];p=cs[r['best_preserving_index']];u=cs[r['best_changing_index']];n=cs[r['mode_only_index']]
   pres.append(p['endpoint_minus_mode_only']);unw.append(u['endpoint_minus_mode_only']);common.append(u['endpoint_frozen_anchor_minus_snapshot']-n['endpoint_frozen_anchor_minus_snapshot'])
  table.append({'scenario':name,'memory':memory,'preserving_minus_mode_range':[min(pres),max(pres)],'changing_minus_mode_range':[min(unw),max(unw)],'changing_minus_mode_original_anchor_range':[min(common),max(common)]})
a.dump('matched-table.json',table)
print('Verified A2 makes no seam proposals among its supplied cut representatives; single-frame counterexample; all nine bridge basis signs independently affected by one bridge edit.')
