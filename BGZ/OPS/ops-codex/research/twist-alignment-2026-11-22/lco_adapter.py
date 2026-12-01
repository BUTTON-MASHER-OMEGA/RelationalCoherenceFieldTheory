"""Concrete experimental profile of the upstream ABSTRACT LCO interface.

Uses the documented score mean(ell)+population_variance(ell), including memory
as gamma*(1-H.m). No geometry, graph labels or loop invariants enter this class.
"""
from dataclasses import dataclass,replace
import numpy as np
from repository import AbstractLocalCoherenceOperator

@dataclass
class LocalState:
 relations: np.ndarray
 anchor: complex
 mode: complex
 gamma: float
 candidates: np.ndarray

class DocumentedLCO(AbstractLocalCoherenceOperator[LocalState,np.ndarray]):
 def compute_local_coherence(self,state):
  assert 0<=state.gamma<=1
  assert np.allclose(abs(state.relations),1) and np.isclose(abs(state.mode),1) and np.isclose(abs(state.anchor),1)
  ell=np.r_[1-np.real(np.conj(state.mode)*state.relations),state.gamma*(1-np.real(np.conj(state.mode)*state.anchor))]
  return float(ell.mean()+ell.var())
 def extract_local_modes(self,state):return state.candidates
 def apply_update_policy(self,state):
  scores=np.array([self.compute_local_coherence(LocalState(state.relations,state.anchor,m,state.gamma,state.candidates)) for m in state.candidates])
  best=np.flatnonzero(np.isclose(scores,scores.min(),atol=1e-12,rtol=0))
  old=self.compute_local_coherence(state)
  mode=state.candidates[best[0]] if len(best)==1 and scores[best[0]]<old-1e-12 else state.mode
  return replace(state,mode=mode)
 def batch_scores(self,relations,anchors,banks,gamma,external=None,multiplicity=None,dispersion=True):
  # Repeated external observations are distinct port relations with identical
  # values. Sufficient sums implement the SAME uniform mean and variance.
  ell=1-np.real(np.conj(banks[:,:,None])*relations[:,None,:])
  mem=gamma*(1-np.real(np.conj(banks)*anchors[:,None]))
  sums=ell.sum(2)+mem;squares=(ell*ell).sum(2)+mem*mem
  count=np.full(len(banks),relations.shape[1]+1,dtype=float)
  if external is not None:
   ext=1-np.real(np.conj(banks)*external[:,None]);k=np.asarray(multiplicity)
   sums+=k[:,None]*ext;squares+=k[:,None]*ext*ext;count+=k
  mean=sums/count[:,None];var=np.maximum(0,squares/count[:,None]-mean*mean)
  return mean+var if dispersion else mean,mean,var

def select(scores,current,allowed):
 masked=np.where(allowed,scores,np.inf);best=np.argmin(masked,axis=1)
 minimum=masked[np.arange(len(best)),best]
 unique=np.sum(abs(masked-minimum[:,None])<1e-12,axis=1)==1
 old=masked[np.arange(len(best)),current]
 change=unique&(minimum<old-1e-12)
 return np.where(change,best,current),change
