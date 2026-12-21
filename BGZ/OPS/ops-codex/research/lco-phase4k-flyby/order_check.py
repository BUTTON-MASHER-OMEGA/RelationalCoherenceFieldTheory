"""Post hoc paired control. Change only the order of the second eight sweeps."""
from flyby import *
def follow(seed):
    links,orders,recovery=setup(seed)
    s=ramp+ramp
    assert sorted(s)==sorted(schedules['ramp'])
    for arm in ('size','mutual'):
        z=np.load(J/f'{seed}_{arm}_12.npz')
        x=m.H@z['frames'][0]
        f,paths,flux=run(x,x,links,orders,s,arm=='mutual')
        data=dict(contact=f,motion=paths,flux=flux,refs=z['refs'])
        for mode in (['kept','off'] if arm=='mutual' else ['bare']):
            y,steps,_=run(m.H@f[-1],x,links,recovery,[0]*64,mode=='kept')
            data[mode]=y
            data[mode+'_motion']=steps
        np.savez(D/f'{seed}_{arm}_repeat_16.npz',**data)
if __name__=='__main__':
    for seed in SEEDS:follow(seed)
