"""Adversarial correctness tests; a false research hypothesis is not a test bug."""
from copy import deepcopy
import unittest
import numpy as np
from scipy.sparse.csgraph import shortest_path
from repository import geometry
from lco_adapter import LocalState,DocumentedLCO
from simulation import Simulation

def relabel(sim,p):
 inv=np.argsort(p);a=sim.a[np.ix_(inv,inv)];e=np.sort(p[sim.edges],axis=1)
 t=p[sim.triangles];b=p[sim.interface];n=p[sim.neighbors[inv]];colors=sim.colors[inv]
 other=Simulation((a,e,t,b,n,colors),sim.seed,False,sim.boundary_kind,sim.gamma,sim.ports,sim.M)
 for name in ('current','initial','anchor','banks','allowed','boundary','multiplicity'):
  getattr(other,name)[p]=getattr(sim,name)
 other.U[np.ix_(p,p)]=sim.U;other.loop=p[sim.loop];other._initial_holonomy=sim._initial_holonomy
 other.edge_anchor=sim.edge_anchor;other.edge_candidates=sim.edge_candidates.copy()
 return other

class Tests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):cls.geo=geometry()
 def test_repository_geometry(self):
  a,e,t,b,n,c=self.geo
  self.assertEqual((len(a),len(e),len(t),len(b)),(120,720,1200,24))
  self.assertTrue(np.all(a.sum(1)==12));self.assertTrue(np.all(c[e[:,0]]!=c[e[:,1]]))
 def test_documented_score_equals_explicit_population_variance(self):
  rng=np.random.default_rng(41);relations=np.exp(1j*rng.uniform(-np.pi,np.pi,(4,12)))
  anchors=np.exp(1j*rng.normal(size=4));banks=np.tile(np.exp(2j*np.pi*np.arange(24)/24),(4,1))
  ext=np.exp(1j*rng.normal(size=4));lco=DocumentedLCO()
  for gamma in (0,.5,1):
   for count in (0,3,192):
    scores,_,_=lco.batch_scores(relations,anchors,banks,gamma,ext,np.full(4,count))
    for v in range(4):
     rs=np.r_[relations[v],np.full(count,ext[v])]
     for k in (0,7,19):
      direct=lco.compute_local_coherence(LocalState(rs,anchors[v],banks[v,k],gamma,banks[v]))
      self.assertAlmostEqual(scores[v,k],direct,places=12)
  state=LocalState(np.array([1+0j]),1+0j,-1+0j,.5,np.array([1+0j,-1+0j]))
  self.assertIsInstance(lco.apply_update_policy(state),LocalState)
 def test_genuine_transport_closure_not_mode_tag(self):
  s=Simulation(self.geo,twisted=True)
  self.assertAlmostEqual(abs(s.holonomy()+1),0,places=12)
  self.assertEqual(s.observe(0)['nontrivial_triangle_holonomies'],5)
  i,j,k=s.loop;r=s.residual_transports()
  self.assertAlmostEqual(abs(r[i,j]*r[j,k]*r[k,i]-s.holonomy()),0,places=12)
 def test_ordinary_connection_change_can_unwind_continuously(self):
  s=Simulation(self.geo,twisted=True);i,j=s.loop[:2]
  for t in np.linspace(0,1,21):
   s.U[i,j]=np.exp(1j*np.pi*(1-t));s.U[j,i]=np.conj(s.U[i,j])
   self.assertAlmostEqual(abs(s.U[i,j]),1)
  self.assertAlmostEqual(abs(s.holonomy()-1),0,places=12)
 def test_local_edge_lco_destroys_closure_without_mode_change(self):
  s=Simulation(self.geo,twisted=True);s.current[:]=0;s.anchor[:]=1
  before=s.observe(0);self.assertEqual(s.edge_repair(1),1);after=s.observe(1)
  self.assertTrue(before['nontrivial_closure']);self.assertFalse(after['nontrivial_closure'])
  self.assertEqual(before['admissible_modes'],after['admissible_modes'])
  self.assertEqual(before['directional_centroid_magnitude'],after['directional_centroid_magnitude'])
 def test_vertex_relabeling(self):
  s=Simulation(self.geo,23,True,'competing',.5,12);p=np.random.default_rng(7).permutation(120)
  r=relabel(s,p);s.run(max_sweeps=12);r.run(max_sweeps=12)
  self.assertTrue(np.allclose(s.modes(),r.modes()[p]));self.assertTrue(np.allclose(s.anchor,r.anchor[p]))
 def test_h4_antipodal_symmetry(self):
  s=Simulation(self.geo,23,True,'competing',.5,12)
  dist=shortest_path(s.a.astype(float),directed=False,unweighted=True)
  p=np.argmax(dist,axis=1);self.assertTrue(np.array_equal(s.a,s.a[np.ix_(p,p)]))
  r=relabel(s,p);s.run(max_sweeps=8);r.run(max_sweeps=8)
  self.assertTrue(np.allclose(s.modes(),r.modes()[p]))
 def test_mode_label_permutation(self):
  s=Simulation(self.geo,11,True,'uniform',.5,4);r=deepcopy(s)
  p=np.random.default_rng(9).permutation(s.M);inv=np.argsort(p)
  r.banks=r.banks[:,p];r.allowed=r.allowed[:,p];r.current=inv[r.current];r.initial=inv[r.initial]
  s.run(max_sweeps=20);r.run(max_sweeps=20)
  self.assertTrue(np.allclose(s.modes(),r.modes()));self.assertTrue(np.allclose(s.anchor,r.anchor))
 def test_local_frame_covariance_with_edge_adversary(self):
  s=Simulation(self.geo,11,True,'competing',.5,12);r=deepcopy(s)
  phase=np.exp(1j*np.random.default_rng(1).uniform(-np.pi,np.pi,120))
  r.banks*=phase[:,None];r.anchor*=phase;r.boundary*=phase
  r.U=phase[:,None]*r.U*np.conj(phase)[None,:]
  i,j=r.loop[:2];factor=phase[i]*np.conj(phase[j])
  r.edge_anchor*=factor;r.edge_candidates*=factor
  s.run(max_sweeps=12,edge_adversary=True);r.run(max_sweeps=12,edge_adversary=True)
  self.assertTrue(np.allclose(s.modes()*phase,r.modes()))
  self.assertAlmostEqual(abs(s.holonomy()-r.holonomy()),0,places=10)
 def test_commuting_causal_events_do_not_depend_on_implementation_order(self):
  s=Simulation(self.geo,11,True,'competing',.5,12);r=deepcopy(s)
  for c in range(s.colors.max()+1):
   v=np.flatnonzero(s.colors==c)
   s.visit(v,1)
   for i in v[::-1]:r.visit([i],1)
  self.assertTrue(np.allclose(s.modes(),r.modes()));self.assertTrue(np.allclose(s.anchor,r.anchor))
 def test_adjacency_unit_norm_history_and_local_acceptance(self):
  s=Simulation(self.geo,47,True,'uniform',.5,12);original=s.a.copy();result=s.run(max_sweeps=15)
  self.assertTrue(np.array_equal(s.a,original));self.assertTrue(np.allclose(abs(s.modes()),1))
  self.assertTrue(np.allclose(abs(s.anchor),1))
  self.assertTrue(all(e['new_score']<e['old_score']-1e-12 for e in s.events))
  self.assertTrue(result['final']['nontrivial_closure'])
  self.assertGreater(len(s.events),0)
 def test_pruning_is_irreversible_and_not_a_centroid_invariant(self):
  s=Simulation(self.geo,11,True,'uniform',.5,12);old=s.allowed.copy();s.prune(1.)
  self.assertTrue(np.all(s.allowed<=old));retained=s.allowed.copy()
  s.prune(2.);self.assertTrue(np.array_equal(s.allowed,retained))
  self.assertTrue(s.observe(0)['nontrivial_closure'])

if __name__=='__main__':unittest.main(verbosity=2)
