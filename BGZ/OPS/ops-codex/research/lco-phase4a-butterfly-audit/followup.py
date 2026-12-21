"""Exploratory follow-up. Change physical drive direction, keeping frames fixed.
Run disjoint processes, restoring the original drive function after each arm."""
import audit as a
import numpy as np
import math,csv
from concurrent.futures import ProcessPoolExecutor

def execute(job):
    axis,task=job
    orig=a.op.compute_covariant_boundary_drive_modes
    def drive(state,base,theta):
        assert all(np.allclose(state.external_frame(v),[1,0,0,0]) for v in base)
        q=a.rotor(np.eye(3)['ijk'.index(axis)],math.radians(theta))
        return {v:a.q_mul(q,b) for v,b in base.items()}
    try:
        if axis!='j': a.op.compute_covariant_boundary_drive_modes=drive
        return dict(axis=axis,**a.run(task))
    finally:
        a.op.compute_covariant_boundary_drive_modes=orig

if __name__=='__main__':
    jobs=[(axis,('drive',g,101,n,80,0,0)) for axis in 'ik' for g in a.trio for n in range(101,113)]
    jobs += [('j',('random','I',n,m,0,0,p)) for n in range(101,113) for m in range(101,105) for p in (1,2,4,8,12,48)]
    with ProcessPoolExecutor(max_workers=8) as pool:
        rows=list(pool.map(execute,jobs,chunksize=3))
    with (a.ROOT/'followup.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
