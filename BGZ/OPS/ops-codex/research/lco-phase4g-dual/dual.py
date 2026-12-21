from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
import numpy as np
from scipy.spatial import ConvexHull
import json
D=Path(__file__).resolve().parent
X=np.load(D.parent/'lco-phase4b-composite/batch2081.npz')['end']
def build(x):
    p=x.reshape(-1,4)
    h=ConvexHull(p)
    q=h.equations[:,:4]/-h.equations[:,4:]
    s=q@p.T
    assert np.all((abs(s-1)<1e-9).sum(1)==4) and s.max()<1+1e-9
    angles=np.degrees(np.arccos(np.clip((p@p.T).reshape(5,24,5,24).max((1,3)),-1,1)))
    pair=set(np.where(abs(angles-25.45)<.05)[0].tolist())
    assert len(pair) in (0,2)
    edges=defaultdict(list)
    for j,t in enumerate(h.simplices):
        for e in combinations(sorted(t),2):edges[e].append(j)
    counts=Counter((sum(i//24 in pair for i in e),len(v)) for e,v in edges.items())
    if pair:
        assert Counter(tuple(i//24 for i in e) for e,v in edges.items() if len(v)==7)==Counter({tuple(sorted([a,b])):4 for a in pair for b in set(range(5))-pair})
    cells={}
    for i in range(120):
        ff=[v for e,v in edges.items() if i in e]
        ids=sorted(set(sum(ff,[])))
        key=(int(i//24 in pair),tuple(sorted(Counter(map(len,ff)).items())))
        if key not in cells:
            y=(q[ids]-p[i])@np.linalg.svd(p[i:i+1])[2][1:].T
            faces=[]
            for f in ff:
                ii=np.array([ids.index(j) for j in f])
                w=y[ii]-y[ii].mean(0)
                u,v=(w@np.linalg.svd(w)[2][:2].T).T
                ii=ii[np.argsort(np.arctan2(v,u))]
                if np.cross(y[ii[1]]-y[ii[0]],y[ii[2]]-y[ii[0]])@y[ii].mean(0)<0:ii=ii[::-1]
                faces.append(ii.tolist())
            assert all(v==2 for v in Counter(tuple(sorted(e)) for f in faces for e in zip(f,f[1:]+f[:1])).values())
            cells[key]=dict(points=y.tolist(),faces=faces,n=0)
        cells[key]['n']+=1
    return (len(q),len(q)*2,len(edges),len(p)),counts,cells
ref={}
for i,x in enumerate(X):
    vec,c,cells=build(x)
    sig=(vec,c,{k:v['n'] for k,v in cells.items()})
    assert sig==ref.setdefault(vec,sig)
    if i==0:alt=[cells[k] for k in sorted(cells)]
    if i==5:reg=list(cells.values())
for t in ref.values():print(t)
data=reg+alt
for j,a in enumerate(data):
    a['label']=['Regular','Trio A','Trio B','Trio C','Pair A','Pair B'][j]
    a['desc']='   '.join(str(n)+' x '+str(k) for k,n in sorted(Counter(map(len,a['faces'])).items()))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.colors import to_rgb
colors=['#48bfbb','#679cfa','#f3b658','#f86484']
bg='#0e192b'
fig=plt.figure(figsize=(12,8.7),facecolor=bg)
fig.text(.04,.932,'The 3+2 polar dual',fontsize=25,weight='bold',color='white')
fig.text(.04,.886,'One regular reference and five observed face patterns  /  Orthographic views at a common scale',fontsize=12,color='#b7cce2')
for j,name in enumerate(['Quadrilateral','Pentagon','Hexagon','Heptagon']):
    fig.text(.04+j*.24,.82,name,fontsize=13,color=colors[j],weight='bold')
for j,a in enumerate(data):
    y=np.array(a['points'])
    faces=a['faces']
    rng=np.random.default_rng(97)
    best=-1e6
    for r in range(500):
        R=np.linalg.qr(rng.normal(size=(3,3)))[0]
        v=y@R
        areas=defaultdict(float)
        for f in faces:
            g=v[f]
            areas[len(f)]+=max(0,np.cross(g,np.roll(g,-1,axis=0)).sum(0)[2]/2)
        score=sum(np.sqrt(t) for t in areas.values())+np.sqrt(areas[7])
        if score>best:best=score;w=v
    a['points']=w.tolist()
    x0=.17+(j%3)*.33
    y0=.535-(j//3)*.375
    ax=fig.add_axes([x0-.15,y0,.3,.275],aspect='equal',xlim=(-.64,.64),ylim=(-.64,.64))
    ax.axis('off')
    for f in faces:
        g=w[f]
        n=np.cross(g,np.roll(g,-1,axis=0)).sum(0)
        n/=np.linalg.norm(n)
        if n[2]>0:
            col=np.array(to_rgb(colors[len(f)-4]))*(.72+.28*max(0,n@[-.4,.5,.75]))
            ax.add_patch(Polygon(g[:,:2],fc=col,ec=bg,lw=1.3))
    fig.text(x0,y0-.01,a['label']+'   /   '+str(len(faces))+' faces',ha='center',color='white',weight='bold',fontsize=13)
    fig.text(x0,y0-.042,'    '.join(str(n)+' '+s for n,s in zip([sum(len(f)==i for f in faces) for i in range(4,8)],['quad','pent','hex','hept']) if n),ha='center',color='#b7cce2',fontsize=10)
fig.text(.5,.042,'Each 3+2 pattern occurs 24 times. The regular 120-cell has 120 identical dodecahedra.',ha='center',fontsize=12,color='#b7cce2')
fig.savefig(D/'dual.png',dpi=165)
from PIL import Image
Image.open(D/'dual.png').resize((780,566)).save(D/'preview.png')
html="""<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>3+2 polar dual</title><style>
body{background:#0e192b;color:white;font:16px system-ui;max-width:1080px;margin:auto;padding:18px}
p,small{color:#b7cce2}main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(285px,100%),1fr));gap:12px}
article{text-align:center;background:#15243a;border-radius:14px;padding:12px}canvas{width:100%;touch-action:none;cursor:grab}
button{float:right;color:white;background:#254065;border:0;border-radius:6px;padding:10px}
span{margin-right:16px}</style><button onclick="location.reload()">Reset views</button>
<h1>The 3+2 polar dual</h1><p>Drag any cell to rotate it. Each view shows a single 3D cell from the 4D polar dual at a common scale.</p>
<div id="legend"></div><br><main></main>
<p>Each of the five 3+2 face patterns occurs 24 times. Every pink face joins a Trio C cell to a Pair A cell. The regular reference belongs to the separate 120-cell.</p>
<script>
const data=DATA,colors=COLORS,names=['quadrilaterals','pentagons','hexagons','heptagons'];
document.querySelector('#legend').innerHTML=names.map((n,i)=>'<span style="color:'+colors[i]+'">'+n+'</span>').join('');
for(const a of data){
 const el=document.createElement('article');document.querySelector('main').append(el);
 el.innerHTML='<b>'+a.label+' · '+a.faces.length+' faces</b><canvas width="720" height="720"></canvas><small>'+names.map((n,i)=>{let count=a.faces.filter(f=>f.length===i+4).length;return count?count+' '+n.slice(0,count===1?-1:undefined):''}).filter(Boolean).join(' · ')+'</small>';
 const c=el.querySelector('canvas'),ctx=c.getContext('2d');
 function draw(){
 ctx.clearRect(0,0,720,720);
 for(const face of a.faces){
 let p=face.map(i=>a.points[i]),area=0;
 p.forEach(([x,y],i)=>{let [u,v]=p[(i+1)%p.length];area+=x*v-y*u});
 if(area<=0)continue;
 ctx.beginPath();for(let [x,y] of p)ctx.lineTo(360+x*550,360-y*550);ctx.closePath();
 ctx.fillStyle=colors[face.length-4];ctx.fill();ctx.lineWidth=4;ctx.strokeStyle='#0e192b';ctx.stroke();
 }}
 let x0,y0;
 c.onpointerdown=e=>{x0=e.clientX;y0=e.clientY;c.setPointerCapture(e.pointerId)};
 c.onpointermove=e=>{if(!c.hasPointerCapture(e.pointerId))return;
 let u=(e.clientX-x0)*.013,v=(e.clientY-y0)*.013;x0=e.clientX;y0=e.clientY;
 for(let p of a.points){for(let [i,t] of [[0,u],[1,-v]]){let x=p[i],z=p[2];p[i]=x*Math.cos(t)+z*Math.sin(t);p[2]=z*Math.cos(t)-x*Math.sin(t)}}draw()};
 draw();
}
</script>"""
(D/'dual.html').write_text(html.replace('DATA',json.dumps(data)).replace('COLORS',json.dumps(colors)),encoding='utf8')
