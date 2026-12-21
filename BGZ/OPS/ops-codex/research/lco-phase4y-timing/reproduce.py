from orders import *
import subprocess
def run(script,*args):
    subprocess.run([sys.executable,'-B',script+'.py',*args],check=True)
if __name__=='__main__':
    run('latency','0','1')
    run('orders')
    case(7,2,0,0,1)
    for a in [0,1]:
        for m in range(2,6):
            for L in (10,64,256,1024,4096):case(7,a,m,L,2)
        for m,L in [(1,1024),(1,4096),(3,4096),(4,4096),(5,4096),(3,1024)]:
            for h in [1,.5]:case(7,a,m,L,h,tag='ref')
        for L in [1024,4096]:case(7,a,1,L,1,T=400000,tag='long')
        for m in range(5):bcase(7,a,m,.5,tag='ref')
    for i in range(60,64):
        for m,L in [(0,0),(1,20),(1,1024),(1,4096),(2,4096),(4,4096)]:case(i,0,m,L,1,tag='new')
        bcase(i,0,4,1,tag='new')
    for script in ['bracket','audit','settle','history','symmetric','screen','analyze','plot']:run(script)
