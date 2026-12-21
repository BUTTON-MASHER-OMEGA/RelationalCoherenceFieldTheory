"""Matched Phase 4A Butterfly runs using the original autonomous banks."""
import sys,json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'lco-phase4a-butterfly-audit'))
import audit, half_bank
def main():
    results=[]
    original=half_bank.setup
    try:
        for g in ['T','I']:
            half_bank.setup=lambda _,seed: original(g,seed)
            for n in range(101,113):
                r=audit.run(('drive',g,101,n,0,0,0))
                results.append(dict(group=g,base_edits=r['edits'],base_modes=r['modes'],**half_bank.simulate(n)))
    finally:
        half_bank.setup=original
    (ROOT/'carrier.json').write_text(json.dumps(results,indent=1))
    for g in ['T','I']:
        t=[r for r in results if r['group']==g]
        print(g,sum(r['base_edits']==0 for r in t),sum(max(r['final_loop_deg'])<1e-8 for r in t),max(max(r['final_loop_deg']) for r in t))
if __name__=='__main__':main()
