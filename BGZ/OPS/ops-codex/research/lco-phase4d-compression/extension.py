from fresh import *
seed=631
p=np.load(ROOT/'fresh.npz')['631_pulse_both']
steps=np.full(5,.1)
rng=np.random.default_rng(90631)
nb=[sorted(set(range(5))-{i}) for i in range(5)]
basis=np.broadcast_to(np.eye(6),(5,6,6))
assert not alt(signature(p))
for t in range(1,321):
    sweep(p,steps,rng.permutation(5),nb,basis,6)
    if t in (20,80,160,320):
        print(t,alt(signature(p)),shell(p),np.round(signature(p)[i,j],4))
np.save(ROOT/'extension631.npy',p)
