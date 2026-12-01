"""Read normative repository code; never import previous research outputs."""
from pathlib import Path
import sys
import hashlib
import json
import time
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT/'rcf/src/python'))
from rcf_core.operators.lco import AbstractLocalCoherenceOperator
from rcf_core.geometry.polytopes.regular_4d import SixHundredCell,TwentyFourCell

def geometry():
 p=SixHundredCell();a=p.adjacency_matrix().astype(bool)
 edges=np.argwhere(np.triu(a,1));triangles=np.array([s.vertices for s in p.simplices(dim=2)],dtype=int)
 assert a.shape==(120,120) and len(edges)==720 and len(triangles)==1200
 assert len(p.simplices(dim=3))==600 and np.all(a.sum(1)==12) and p.is_valid()
 d4=TwentyFourCell();assert d4.num_vertices==24 and len(d4.simplices(dim=1))==96
 # This coordinate test selects an existing inscribed D4 interface; coordinates
 # are then discarded and never used as substrate distance or in the LCO.
 boundary=np.where(np.all(np.isclose(p.vertex_coordinates,np.round(p.vertex_coordinates),atol=1e-6),axis=1))[0]
 assert len(boundary)==24 and not a[np.ix_(boundary,boundary)].any()
 neighbors=np.array([np.flatnonzero(row) for row in a])
 colors=np.full(120,-1,dtype=int)
 for i in range(120):
  used=set(colors[neighbors[i]]);c=0
  while c in used:c+=1
  colors[i]=c
 return a,edges,triangles,boundary,neighbors,colors

if __name__=='__main__':
 start=time.perf_counter();a,e,t,b,n,c=geometry()
 out={'vertices':120,'edges':720,'triangles':1200,'tetrahedra':600,'boundary_vertices':b.tolist(),
      'color_classes':int(c.max()+1),'adjacency_sha256':hashlib.sha256(a.tobytes()).hexdigest(),
      'seconds':round(time.perf_counter()-start,3)}
 (HERE/'geometry-audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
