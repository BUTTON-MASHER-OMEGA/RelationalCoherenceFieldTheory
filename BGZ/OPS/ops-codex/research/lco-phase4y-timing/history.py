from latency import *
for arm in [0,1]:
    x,b=inputs();s=b[arm];nb,sg=graph(s)
    w=delay(x.copy(),nb,sg,1.,49984,0,0,sg,1)
    for L in [1024,4096]:
        y=delay(w[-1].copy(),nb,sg,1.,400000,L,1,sg,64,w)
        save(f'historyA_7_{arm}_1_{L}_1',y,s,64)
