from sim import *
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
a=np.load('rk.npz');f=np.load('witness2.npz');k=int(f['k'])
j=int(a['j']);v=a['a'];s=f['s'][0];m=s[np.triu_indices(24,1)]!=0
assert tuple(np.array(np.triu_indices(24,1))[:,j])==(5,20)
assert s[5,20]==s[20,5]==1
t=np.arange(5000,10000)*16
fig,(ax,b)=plt.subplots(1,2,figsize=(11,3.7),width_ratios=[2.25,1])
fig.subplots_adjust(left=.085,right=.973,top=.73,bottom=.22,wspace=.35)
fig.text(.035,.9,'One reciprocal link keeps oscillating in a mixed network',fontsize=16,color='#163047',weight='bold')
fig.text(.035,.81,'Seed 47047   /   72 of 96 links have opposite signs by direction   /   Held-out continuation',color='#406076',fontsize=10)
for p in [ax,b]:
 p.spines[['top','right']].set_visible(False)
 p.spines[['left','bottom']].set_color('#c1cdd6')
 p.grid(axis='y',color='#dde7ed')
 p.tick_params(colors='#39546a',labelsize=9,length=0,pad=6)
ax.plot(t/1000,v[5000:,j],color='#007a79',lw=2)
ax.set(xlabel='Thousands of solver units after checkpoint',ylabel='Dot product of points 5 and 20',xlim=(80,160),ylim=(-.45,-.32))
ax.axvspan(84,84+k*.016,color='#007a79',alpha=.095)
ax.annotate('',xy=(84,-.329),xytext=(84+k*.016,-.329),arrowprops=dict(arrowstyle='<->',color='#164957'))
ax.text(84+k*.008,-.327,'13,104',ha='center',fontsize=8,color='#164957')
x=v[5000:,m];d=np.arange(k-60,k+61)
err=[np.sqrt(np.mean((x[u:]-x[:-u])**2)/x.var(0).mean()) for u in d]
b.plot(d*16,err,color='#bc551a',lw=2);b.scatter([k*16],[err[60]],c='#bc551a',s=24)
b.set(xlabel='Lag in solver units',ylabel='Normalized return error',xticks=[12400,13104,13800])
fig.savefig('recurrence.png',dpi=140)
