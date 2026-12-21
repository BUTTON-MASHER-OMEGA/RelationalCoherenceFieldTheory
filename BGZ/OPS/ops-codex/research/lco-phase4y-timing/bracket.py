from latency import *
for a in [0,1]:
    for L in [384,512,640,768,896]:
        case(7,a,1,L,1,tag='mid')
    case(7,a,1,1024,.25,tag='fine')
