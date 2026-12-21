from latency import *
for arm in [0,1]:
    x,b=inputs();s=b[arm];nb,sg=graph(s)
    w=delay(x.copy(),nb,sg,1.,50000,0,0,sg,64)[-1]
    for L in [4096,1024]:
        y=delay(w.copy(),nb,sg,1.,400000,L,1,sg,64)
        save(f'settleA_7_{arm}_1_{L}_1',y,s,64)
