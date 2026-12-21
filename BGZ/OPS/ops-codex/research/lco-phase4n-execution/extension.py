from discrete import *
from congruence import match
import tables
for seed in [4901,4902]:
    p=np.load(f'finite_{seed}.npz')['p']
    uncertain=[i for i,x in enumerate(p) if kind(x)=='?']
    if uncertain:
        print('secondary extension, same policy new radius cycle',seed,uncertain,flush=True)
        v,a=finite(p[uncertain],seed+100,per_scale=48)
        np.savez(f'extended_finite_{seed}.npz',p=v,accept=a)
        print([tables.label(x) for x in v],tables.diag(v,[clique(5)]*len(v)))

