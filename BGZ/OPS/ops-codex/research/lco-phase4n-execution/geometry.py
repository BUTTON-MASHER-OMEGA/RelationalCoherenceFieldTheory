from engine import *
from scipy.spatial import ConvexHull
from itertools import combinations
from collections import Counter
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
def classify(p):
    v=p.reshape(120,4)
    angles=np.degrees(np.arccos(np.clip((v@v.T).reshape(5,24,5,24).max((1,3)),-1,1)))
    h=ConvexHull(v)
    q=h.equations[:,:4]/-h.equations[:,4:]
    assert np.all((q@v.T>1-1e-6).sum(1)==4)
    counts=Counter(Counter(e for t in h.simplices for e in combinations(sorted(t),2)).values())
    return angles,len(q),counts
p=np.load(D/'shapes_euler.npz')['p']
fig,axs=plt.subplots(1,3,figsize=(12,5))
fig.patch.set_facecolor('#f6f7f9')
colors=['#007a83','#c45716','#6651ad']
names=['Regular 600-cell','3+2','Seed 909 match']
for ax,i,title in zip(axs,[5,0,1],names):
    ax.set(xlim=(-1.42,1.42),ylim=(-1.95,1.5),aspect='equal')
    ax.axis('off')
    ang,n,counts=classify(p[i])
    print(title,n,counts)
    if i==1:
        for x in [np.load('match909.npz')['target']]+[v for method in ('euler','mid','seq') for v in np.load('recheck909_'+method+'.npz')['p']]:
            a,b,c=classify(x)
            assert b==n and c==counts
        xy=np.array([[0,1],[0,0],[0,-1],[1,0],[-1,0]],float)
        # Reorder into two pairs, each pair adjacent on the drawing.
        xy=np.array([[-.88,.83],[.025,-.24],[-.88,-.83],[.88,-.83],[.88,.83]])
    else:
        theta=np.pi/2+np.arange(5)*2*np.pi/5
        xy=np.stack([np.cos(theta),np.sin(theta)],axis=1)
        if i==0:xy=xy[[0,2,3,1,4]]
    ax.text(0,1.32,title,weight='bold',fontsize=15,ha='center',color='#132946')
    labels=Counter(round(ang[j,k],3) for j,k in combinations(range(5),2))
    for r,(value,count) in enumerate(sorted(labels.items())):
        y=-1.24-r*.245
        ax.plot([-.74,-.44],[y,y],lw=3,c=colors[r])
        ax.text(-.32,y,f'{count} × {value:.3f}°',va='center',fontsize=11)
        for j,k in combinations(range(5),2):
            if round(ang[j,k],3)==value:
                ax.plot(*xy[[j,k]].T,c=colors[r],lw=2.5,zorder=2)
    for x,y in xy:
        ax.add_patch(Circle((x,y),.095,fc='#132946',ec='white',lw=1.5,zorder=5))
fig.subplots_adjust(left=.02,right=.98,top=.86,bottom=.09,wspace=.1)
fig.suptitle('Five 24-cells, three arrangements',fontsize=19,weight='bold',color='#132946')
fig.text(.5,.041,'Each dot represents one 24-cell. Color gives the smallest angle between vertices of two modules. Positions are schematic.',ha='center',fontsize=10)
fig.savefig('geometry.png',dpi=160,facecolor=fig.get_facecolor())
from PIL import Image
Image.open('geometry.png').resize((816,340)).save('preview.png')

