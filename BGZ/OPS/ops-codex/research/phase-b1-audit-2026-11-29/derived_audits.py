from frozen import *
def main():
 for rid in RUNS:
  for suffix in ('native','expanded'):
   label=rid+'-'+suffix;f=np.load(P/f'{label}-initial_final.npz');st=[f[f'final_{k}'].copy() for k in ('modes','anchors','transports')];r=audit_snapshot(label,*st,'adaptive' in rid,pairs=True,oracle=False)
   print(label,{k:v['counts']['accepted'] for k,v in r['families'].items()},flush=True)
if __name__=='__main__':main()
