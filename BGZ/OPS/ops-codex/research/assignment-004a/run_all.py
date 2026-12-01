"""Run three small checks with per-process limits and source-integrity hashes.

Set OPS004A_OUTPUT to an existing/creatable scratch directory to rerun without
changing the Codex-owned artifacts. No source simulations are executed.
"""
from pathlib import Path
import hashlib
import json
import os
import platform
import subprocess
import sys
import time

CODE=Path(__file__).resolve().parent
ROOT=CODE.parents[3]
OUTPUT=Path(os.environ.get('OPS004A_OUTPUT',str(CODE)))
INPUTS=[
 'projects/Operational_Phase_Space/SIM15.5.py',
 'projects/Operational_Phase_Space/recorded_output/SIM15.5.txt',
 'projects/lisi-smg-test/PHASE3A_VALIDITY_PREDICATE.md',
 'projects/lisi-smg-test/artifacts/inscribed_24cells.json',
 'projects/lisi-smg-test/artifacts/24cell_overlap_graph.json',
 'projects/lisi-smg-test/artifacts/24cell_incidence.json',
 'projects/lisi-smg-test/REPORT_PHASE6B.md',
 'projects/lisi-smg-test/REPORT_PHASE6D.md',
 'rcmt/smg_v2.1/smg_contract.md',
 'rcmt/smg_v2.1/REFACTOR_STATUS.md',
 'rcmt/smg_v2.1/translations/24-cell-tranlsation.md',
 'rcmt/local/constraints/projection.md',
 'rcf/modules/geometry/projection/interface.md',
 'rcf/modules/geometry/discrete/600-cell/survival-stats.md',
]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
 OUTPUT.mkdir(parents=True,exist_ok=True)
 before={p:sha(ROOT/p) for p in INPUTS}; started=time.perf_counter(); runs=[]
 for script in ('geometry.py','links.py','compare.py'):
  t=time.perf_counter()
  p=subprocess.run([sys.executable,'-X','utf8','-B',str(CODE/script)],capture_output=True,
     text=True,encoding='utf-8',timeout=25)
  (OUTPUT/(script+'.stdout.txt')).write_text(p.stdout,encoding='utf-8')
  (OUTPUT/(script+'.stderr.txt')).write_text(p.stderr,encoding='utf-8')
  runs.append({'script':script,'returncode':p.returncode,'seconds':round(time.perf_counter()-t,3)})
  if p.returncode:raise RuntimeError(p.stderr)
 assert before=={p:sha(ROOT/p) for p in INPUTS}
 commits={}
 for repo in ('rcf','rcmt'):
  path=ROOT/repo
  commits[repo]=subprocess.check_output(['git','-c',f'safe.directory={path.as_posix()}',
       '-C',str(path),'rev-parse','HEAD'],text=True).strip()
 manifest={'date':'2026-10-27','commits':commits,'inputs_sha256':before,
  'code_sha256':{p.name:sha(p) for p in CODE.glob('*.py')},
  'outputs_sha256':{p.name:sha(p) for p in OUTPUT.glob('*.json') if p.name!='source-manifest.json'},
  'non_repository_inputs':'Copied OPS and lisi-smg-test research records',
  'references':['https://www.qhull.org/html/qdelaun.htm',
                'https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.Delaunay.html',
                'https://nilesjohnson.net/hopf-production.html'],
  'runs':runs,'recorded_sources_unchanged':True,'python':platform.python_version(),
  'seconds':round(time.perf_counter()-started,3)}
 (OUTPUT/'source-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
 print(json.dumps({'status':'PASS','runs':runs,'seconds':manifest['seconds'],'output':str(OUTPUT)},indent=2))
if __name__=='__main__':main()
