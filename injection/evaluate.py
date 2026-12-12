from inject import *
from collections import defaultdict,Counter
records=list(csv.DictReader(open(out/'injections.csv')))
cases=defaultdict(list)
for r in records:
 cases[r['scenario'],r['source'],float(r['loss'])].append(r)
order=lambda r:(int(r['sector']),int(r['block']),int(r['cycle']))
for rows in cases.values():rows.sort(key=order)
null=cases['null','none',0]
assert all(list(map(order,r))==list(map(order,null)) for r in cases.values())
def evaluate(level,group):
 ids=sorted(set(group(r) for r in null))
 ix={x:i for i,x in enumerate(ids)}
 bins=np.array([ix[group(r)] for r in null]);n=np.bincount(bins)
 print(level,len(ids),Counter(n))
 ss=np.array([i[0] for i in ids]);sectors,inv=np.unique(ss,return_inverse=True)
 def mean(rows):
  return np.stack([np.bincount(bins,weights=[float(r[m]) for r in rows])/n for m in methods],axis=1)
 vals={k:mean(v) for k,v in cases.items()}
 z=vals['null','none',0]
 thresh=np.stack([np.quantile(abs(z[ss!=s]),.95,axis=0) for s in sectors])[inv]
 rng=np.random.default_rng(485)
 weights=rng.multinomial(len(sectors),np.ones(len(sectors))/len(sectors),size=10000)
 for (scenario,source,loss),v in vals.items():
  for j,method in enumerate(methods):
   for rule in ['forced','screened']:
    pred=np.where(abs(v[:,j])>(0 if rule=='forced' else thresh[:,j]),np.sign(v[:,j]),0)
    a,b,c=[int(sum(pred==x)) for x in (1,-1,0)]
    good,bad=(a,b) if source=='485' else (b,a)
    hit=pred==(1 if source=='485' else -1) if source!='none' else pred==0
    totals=weights @ np.bincount(inv)
    ci=np.quantile((weights @ np.bincount(inv,weights=hit))/totals,[.025,.975])
    summary.append(dict(level=level,scenario=scenario,loss=loss,source=source,method=method,rule=rule,n=len(ids),choose485=a,choose489=b,abstain=c,correct_pct=100*hit.mean(),low_pct=100*ci[0],high_pct=100*ci[1]))
    if scenario=='moving' and loss==1.4 and rule=='forced' and level=='series':
     for s in sectors:
      m=ss==s
      bysector.append(dict(sector=s,source=source,method=method,n=sum(m),correct=sum(hit[m]),wrong=sum((~hit[m])&(pred[m]!=0)),abstain=sum(pred[m]==0)))
 if level=='series':
  for kind in ['pri','sec']:
   for j,m in enumerate(methods):
    result=[]
    for s in sectors:
     r=[q for q in obs if q['kind']==kind and int(q['sector'])==s]
     v=np.mean([float(q[m+'_rss489'])-float(q[m+'_rss485']) for q in r])
     result.append([v,thresh[ss==s,j][0]])
     observed.append(dict(kind=kind,sector=s,method=m,margin=v,threshold=result[-1][1]))
    v,t=np.array(result).T
    print(kind,m,sum(v>0),sum(v>t),sum(v< -t))
summary=[];bysector=[];observed=[]
evaluate('event',order)
evaluate('series',lambda r:order(r)[:2])
save('summary.csv',summary);save('by_sector.csv',bysector);save('actual.csv',observed)
