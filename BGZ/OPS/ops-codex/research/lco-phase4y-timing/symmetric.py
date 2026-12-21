from latency import *
for a in [0,1]:
    for L in [0,1024,4096]:
        case(7,a,6,L,1,tag='sym')
        if L:case(7,a,6,L,.5,tag='sym')
