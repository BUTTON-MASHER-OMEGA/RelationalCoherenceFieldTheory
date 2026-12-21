from checks import *
r=read('fresh.csv')
s=np.load('fresh.npz')
assert len(r)==36
for a in ['flat','ramp_both','pulse_both']:
    t=[x for x in r if x['arm']==a]
    print(a,sum(int(x['match']) for x in t),sum(int(x['alt']) for x in t),[x['last_miss'] for x in t if x['match']=='1'],min(float(x['peak']) for x in t))
    for x in t:
        p=s[x['seed']+'_'+a]
        assert np.max(abs(p@p.transpose(0,2,1)-H@H.T))<1e-9
        assert int(shell(p)<1e-4)==int(x['match']) and alt(signature(p))==int(x['alt'])
        if int(x['match']):certify(p.reshape(120,4))
        elif not int(x['alt']):print(x,signature(p)[i,j])
for a,b in [('ramp_both','flat'),('ramp_both','pulse_both')]:
    changes=np.array([int(x['match']) for x in r if x['arm']==a])-np.array([int(x['match']) for x in r if x['arm']==b])
    print(a,b,sum(changes>0),sum(changes<0))
