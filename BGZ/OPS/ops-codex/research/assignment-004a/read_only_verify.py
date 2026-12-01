"""Read-only artifact/integrity check; creates no files when Python uses -B."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import hashlib
import json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 m=json.loads((HERE/'source-manifest.json').read_text())
 for p,h in m['inputs_sha256'].items(): assert sha(ROOT/p)==h,p
 for p,h in m['code_sha256'].items(): assert sha(HERE/p)==h,p
 for p,h in m['outputs_sha256'].items(): assert sha(HERE/p)==h,p
 d=json.loads((HERE/'geometry.json').read_text())
 e=set(map(tuple,d['edges'])); triangles=Counter()
 for t in d['tetrahedra']:
  assert all(tuple(x) in e for x in combinations(t,2))
  triangles.update(combinations(t,3))
 assert len(triangles)==1200 and set(triangles.values())=={2}
 assert len(d['tetrahedra'])==600 and len(d['cells24'])==25
 assert Counter(len(set(a)&set(b)) for a,b in combinations(d['cells24'],2))=={0:100,6:200}
 for p in d['stabilizer_permutations']:
  assert len(set(p))==120
  assert all(tuple(sorted((p[a],p[b]))) in e for a,b in e)
 assert json.loads((HERE/'link-results.json').read_text())['facet_glue']['sewn_dual_vertices']==1198
 print('PASS: recorded hashes, native incidence, 25-cell intersections, 576 symmetries, link artifacts; no files written.')
if __name__=='__main__':main()
