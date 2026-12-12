from extract import *
from itertools import combinations
def test(a,ccd):
 late=sectors>=87
 perm=np.array([0.])
 obs=0
 for c in [1,2,3]:
  m=ccd==c
  z=a[m];n=sum(late&m)
  sums=z[np.array(list(combinations(range(len(z)),n)))].sum(1)
  b=(sums/n-(sum(z)-sums)/(len(z)-n))*n/sum(late)
  obs+=(a[m&late].mean()-a[m&~late].mean())*n/sum(late)
  perm=(perm[:,None]+b).ravel()
 return obs,(abs(perm)>=abs(obs)-1e-10).mean()
def summarize(v,key):
 a,b=v[sectors<40],v[sectors>=87]
 boot=b[ib].mean(1)-a[ia].mean(1)
 omit=[v[(sectors>=87)&(sectors!=i)].mean()-v[(sectors<40)&(sectors!=i)].mean() for i in sectors]
 d,p=test(v,ccd)
 return dict(key=key,s1=v[sectors<14].mean(),s2=v[(sectors>=27)&(sectors<40)].mean(),early=a.mean(),late=b.mean(),change=b.mean()-a.mean(),low=np.percentile(boot,2.5),high=np.percentile(boot,97.5),matched=d,conditional_p=p,drop90_94=v[(sectors>=87)&(sectors!=90)&(sectors!=94)].mean()-a.mean(),omit_min=min(omit),omit_max=max(omit))
events=list(csv.DictReader(open(out/'events.csv')))
sectors=np.array(sorted(old))
assert len(sectors)==33
ccd=np.array([int(old[s]['ccd']) for s in sectors])
rng=np.random.default_rng(485)
ib=rng.integers(8,size=(30000,8));ia=rng.integers(25,size=(30000,25))
rows=[]
for s in sectors:
 r=dict(sector=s,ccd=old[s]['ccd'])
 for kind in ['pri','sec']:
  selected=[e for e in events if int(e['sector'])==s and e['kind']==kind]
  for key in list(events[0])[4:]:
   r[kind+'_'+key]=np.mean([float(e[key]) for e in selected])
 for k in ['sap','maskbg','box3','box5','fit45','fit55','fit65','raw3','raw5']:
  r['ratio_'+k]=r['sec_'+k]/r['pri_'+k]
 rows.append(r)
write('sectors.csv',rows)
summary=[]
for key in list(rows[0])[2:]:
 v=np.array([r[key] for r in rows])
 summary.append(summarize(v,key))
write('summary.csv',summary)
for r in summary:
 print(r['key'],np.round(list(r.values())[3:11],4))
print('max_mask_error',max(abs(float(e['sap'])-float(e['mask'])) for e in events))
print('events',len(events),sum(e['kind']=='sec' for e in events))
