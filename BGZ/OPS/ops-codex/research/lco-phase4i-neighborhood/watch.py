from scan import *
import time
def cache(f):
    out=f.with_suffix('.log')
    if out.exists():return
    ev,gr,lk=scan(f)
    with np.load(f) as z:
        final=m.discrete_shared_counts(m.H@z['frames'][128])
        initial=m.discrete_shared_counts(m.H@z['frames'][0])
    assert max(initial)==2
    for hand,n in zip('LR',final):
        assert (n>2)==any(v[3]==hand+'0.0001' and v[5]==25 and v[-2]==128 for v in ev)
    import json
    out.write_text(json.dumps([ev,gr,lk,final],default=int))
    print(f.stem,final,flush=True)
if __name__=='__main__':
    end=time.time()+800
    while time.time()<end:
        for f in sorted(D.glob('12*.npz')):
            if time.time()-f.stat().st_mtime>1:cache(f)
        if len(list(D.glob('12*.log')))>=64:break
        time.sleep(2)
