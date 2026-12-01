"""Independent local numeric engine. No curvature, carriers, symmetry or diagnostics."""
import numpy as np
EPS=1e-9;NORM=1e-12
class Operations:
 def __init__(self,edges,neighbors,neighbor_edges):self.edges=np.asarray(edges);self.nb=neighbors;self.ne=neighbor_edges
 def scores(self,m,h,a,vertices,gamma=.25):
  # m,h,a have trial batch dimension; vertices has (batch, region).
  ix=np.arange(len(m))[:,None];v=vertices;vm=m[ix,v];nm=m[np.arange(len(m))[:,None,None],self.nb[v]]
  signs=1-2*a[np.arange(len(m))[:,None,None],self.ne[v]].astype(float)
  rel=1-np.einsum('bki,bkni->bkn',vm,nm)*signs
  mem=gamma*(1-np.einsum('bki,bki->bk',vm,h[ix,v]));terms=np.concatenate([rel,mem[:,:,None]],axis=2)
  mean=terms.mean(2);return mean+((terms-mean[:,:,None])**2).mean(2)
 def propose(self,m,h,a,vertices,edits,kind,adaptive=False,eta=.25):
  B=len(vertices);ix=np.arange(B)[:,None];v=np.asarray(vertices);a0=np.broadcast_to(a,(B,len(a))).copy();h0=np.broadcast_to(h,(B,*h.shape));m0=np.broadcast_to(m,(B,*m.shape))
  before=self.scores(m0,h0,a0,v).sum(1);af=a0.copy()
  if len(edits[0]):af[ix,np.asarray(edits)]^=1
  def branch(abits):
   nm=m0[np.arange(B)[:,None,None],self.nb[v]];signs=1-2*abits[np.arange(B)[:,None,None],self.ne[v]].astype(float)
   w=(signs[:,:,:,None]*nm).sum(2)+.25*h0[ix,v];norm=np.linalg.norm(w,axis=2);wh=w/np.maximum(norm[:,:,None],1e-30)
   best=np.full(B,np.inf);bestm=np.zeros((B,len(v[0]),4));alpha=np.zeros(B);trials=[];trial_modes=[]
   for step in (1.,.5):
    raw=(1-step)*m0[ix,v]+step*wh;rn=np.linalg.norm(raw,axis=2);cand=raw/np.maximum(rn[:,:,None],1e-30);world=m0.copy();world[ix,v]=cand
    sc=self.scores(world,h0,abits,v).sum(1);valid=np.all((norm>NORM)&(rn>NORM),axis=1);take=valid&(sc<best);trials.append(sc);trial_modes.append(cand)
    best[take]=sc[take];bestm[take]=cand[take];alpha[take]=step
   return best,bestm,alpha,np.array(trials).T,np.stack(trial_modes,axis=1)
  if kind=='transport':after=self.scores(m0,h0,af,v).sum(1);cand=m0[ix,v].copy();alpha=np.zeros(B);keep=before.copy();fliptrials=after[:,None];keeptrials=before[:,None];fm=cand[:,None];km=cand[:,None]
  else:
   after,cand,alpha,fliptrials,fm=branch(af)
   if kind=='joint':ks,_,_,keeptrials,km=branch(a0);keep=np.minimum(before,ks)
   else:keep=before.copy();keeptrials=before[:,None];km=m0[ix,v][:,None]
  accept=(after<before-EPS)&((after<keep-EPS) if kind=='joint' else True)
  newh=h0[ix,v].copy()
  if adaptive and kind!='transport':
   blend=(1-eta)*newh+eta*cand;hn=np.linalg.norm(blend,axis=2);newh=np.where(hn[:,:,None]>NORM,blend/np.maximum(hn[:,:,None],1e-30),cand)
  world=m0.copy();world[ix,v]=cand;hw=h0.copy();hw[ix,v]=newh
  post=self.scores(world,hw,af,v).sum(1)
  return dict(before=before,after=after,post=post,keep=keep,accepted=accept,modes=cand,anchors=newh,alpha=alpha,flip_trials=fliptrials,keep_trials=keeptrials,flip_trial_modes=fm,keep_trial_modes=km)
 def commit(self,m,h,a,vertices,edits,result,index=0):
  if not result['accepted'][index]:return False
  if edits:a[edits]^=1
  m[vertices]=result['modes'][index];h[vertices]=result['anchors'][index];return True
