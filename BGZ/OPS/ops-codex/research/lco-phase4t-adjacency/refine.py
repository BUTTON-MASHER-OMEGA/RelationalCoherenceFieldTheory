from model import *
arms=['fixed','literal','birth','weight','exchange']
if __name__=='__main__':
    for a in arms:evolve(a,.5,np.array([0,8,16]),tag='_half')
