from model import *
import model
def late():
    g=np.load(S/'long_32.npz')['end'][8:16]
    m=graphs()[8:16].astype(bool)
    return g,m
if __name__=='__main__':
    model.initial24=late
    for a in ['fixed','birth','exchange','weight']:
        evolve(a,1,tag='_late')
