from frozen import *
def main():
 results=[]
 for rid in RUNS:
  m,h,a=load(rid,'initial');adaptive='adaptive' in rid;errors=[];maxerr=0.;counts=Counter();rng=np.random.default_rng(2026112902)
  base=[(name,kind,i,vs[i].tolist(),es[i].tolist()) for name,kind,vs,es in elementary_arrays() for i in range(len(vs))]
  expected=[]
  for sweep in range(12):expected.extend(base[i] for i in rng.permutation(1560))
  with gzip.open(SOURCE/'ledgers'/f'{rid}_events.jsonl.gz','rt') as stream:
   for i,line in enumerate(stream):
    record=json.loads(line);name,kind,site,v,e=expected[i];assert (record['event_type'],record['target_id'])==(name,site)
    r=evaluate(m,h,a,adaptive,kind,[v],[e]);err=abs(float(r['before'][0])-record['score_before']['C_eval'])
    if record['score_after'] is not None:err=max(err,abs(float(r['after'][0])-record['score_after']['C_eval']))
    maxerr=max(maxerr,err)
    if bool(r['accepted'][0])!=record['accepted'] or err>1e-12:errors.append({'proposal':i+1,'score_error':err,'accept_expected':record['accepted'],'accept_recomputed':bool(r['accepted'][0])})
    if record['accepted']:
     affected=sorted(set(v)|{int(u) for w in v for u in nb[w]}) if kind!='transport' else v
     before=float(score(m,h,a,affected).sum());oldh=h.copy();replay_delta(m,h,a,record['delta']);pre=float(score(m,oldh,a,affected).sum());post=float(score(m,h,a,affected).sum())
     counts['accepted']+=1;counts['affected_precommit_nondescending']+=pre>=before-1e-9;counts['anchor_commit_raises_affected_score']+=post>pre+1e-12
    else:assert record['delta']=={}
  assert not errors,errors[:3]
  result={'run':rid,'opportunities_independently_rescored':i+1,'scheduler_exact':True,'decision_discrepancies':errors,'max_score_error':maxerr,'counts':dict(counts),'final_hash':statehash(m,h,a)};results.append(result);print(rid,result,flush=True)
 dump('historical-scoring.json',results)
if __name__=='__main__':main()
