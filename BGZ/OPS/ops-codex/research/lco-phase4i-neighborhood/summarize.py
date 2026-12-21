from scan import *
import json
import pandas as pd
def combine():
    event=[];block=[];link=[];result=[]
    for f in sorted(D.glob('*.log')):
        ev,b,l,final=json.loads(f.read_text())
        seed,g,arm=b[0][:3]
        cat={'NNNNN':'random','RRRRR':'regular','TTTTT':'trio'}.get(arm,'mixed')
        result.append([seed,g,arm,cat,*final])
        for data,db in [(ev,event),(b,block),(l,link)]:
            for row in data:db.append(row[:3]+[cat]+row[3:])
    def data(rows,keys):return pd.DataFrame(rows,columns=('seed graph arm category '+keys).split())
    e=data(event,'signature modules size origins first last duration')
    b=data(block,'slot start loaded released drift motion late_motion')
    b=b[b.start!='N'].copy()
    l=data(link,'i j pair window load peak up down net')
    r=data(result,'left right')
    r['shared']=r[['left','right']].max(axis=1)
    strict=e[e.signature.isin(['R0.0001','L0.0001'])]
    r['span']=0
    r['largest']=0
    r['partial_span']=0
    for idx,row in r.iterrows():
        a=strict[(strict.seed==row.seed)&(strict.graph==row.graph)&(strict.arm==row.arm)]
        spans=a[(a['size']==25)&(a['last']==128)]
        if len(spans):r.loc[idx,'span']=spans.duration.max()
        if len(a):
            r.loc[idx,'largest']=a['size'].max()
            r.loc[idx,'partial_span']=max([0]+a.loc[a['size']<25,'duration'].tolist())
    for key in ['up','load']:
        def robust(s):
            med=s.median()
            return (s-med)/(1.4826*(s-med).abs().median())
        l[key+'_z']=l.groupby(['graph','window',l.category=='random'])[key].transform(robust)
    for nm,df in [('events',e),('groups',b),('contacts',l),('neighborhoods',r)]:
        df.to_csv(D/(nm+'.csv'),index=False)
    print(pd.crosstab([r.graph,r.category],r.shared))
    print('new shapes',len(e[(e.origins>1)&e.signature.isin(['R','T'])]))
    print('initial shapes last',e[e.signature.isin(['R','T'])]['last'].value_counts().head())
    print(pd.crosstab([b.graph,b.start],b.released))
    print(b.groupby(['graph','start'])[['drift','motion','late_motion']].mean())
    print(l[(l.category=='mixed')&(l.window!='middle')].groupby(['graph','window','pair'])[['load','up','net']].mean())
if __name__=='__main__':combine()
