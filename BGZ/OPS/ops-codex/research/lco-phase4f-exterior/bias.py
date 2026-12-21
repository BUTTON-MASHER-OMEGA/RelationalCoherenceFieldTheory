"""Exploratory analysis of initial exterior bias and terminal response."""
from analyze import *
def compare():
    allrows=[]
    for s in SEEDS:
        f=np.load(ROOT/f'seed{s}.npz')
        for h in range(2):
            def ext(b,k):return chi_check(f[f'h{h}b{b}_'+k][5:])
            x0=ext(0,'initial')
            for arm in ARMS:
                y=[ext(b,arm+'192') for b in (0,1)]
                initial=x0 if arm=='continuous' else ext(0,'disconnected56')
                allrows.append(dict(seed=s,mirror=h,arm=arm,warm=x0,prior=initial,y0=y[0],y1=y[1],
                    correct_both=int(y[0]>0>y[1]),incorrect_both=int(y[1]>0>y[0]),
                    unchanged_sign=int(y[0]*initial>0)+int(y[1]*initial>0),
                    sign_same_as_isolated=int(y[0]*ext(0,'disconnected192')>0)+int(y[1]*ext(1,'disconnected192')>0),
                    shifted=int(y[0]>y[1])))
    write('bias.csv',allrows)
    for a in ARMS:
        r=[x for x in allrows if x['arm']==a and not x['mirror']]
        print(a,[(k,sum(x[k] for x in r)) for k in ('correct_both','incorrect_both','unchanged_sign','sign_same_as_isolated','shifted')])
if __name__=='__main__':compare()
