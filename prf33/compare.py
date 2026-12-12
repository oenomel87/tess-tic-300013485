from experiment import csv,np,save,out,Path
models=['gauss','prf','aligned','tracked','motionG','motionP','motionA']
events=list(csv.DictReader(open(out/'events.csv')))
old={(int(r['sector']),r['kind'],int(r['cycle'])):float(r['fit55']) for r in csv.DictReader(open(Path(__file__).resolve().parents[1]/'pixel33/results/events.csv'))}
assert len(old)==len(events)==258
assert max(abs(float(r['gauss_485'])-old[int(r['sector']),r['kind'],int(r['cycle'])]) for r in events)<1e-8
s=np.array(sorted(set(int(r['sector']) for r in events)))
def get(kind,key):
 return np.array([np.mean([float(r[key]) for r in events if int(r['sector'])==i and r['kind']==kind]) for i in s])
rng=np.random.default_rng(485)
idx=rng.integers(33,size=(30000,33))
ia=rng.integers(25,size=(30000,25));ib=rng.integers(8,size=(30000,8))
def interval(a):return list(np.percentile(a,[2.5,97.5]))
def change(v):
 a,b=v[:25],v[25:]
 return [a.mean(),b.mean(),b.mean()-a.mean(),*interval(b[ib].mean(1)-a[ia].mean(1))]
rows=[];sector=[dict(sector=i) for i in s]
for model in models:
 for kind in ['pri','sec']:
  baseline=get(kind,'gauss_cv');v=get(kind,model+'_cv')
  diff=100*(1-np.sqrt(v.mean()/baseline.mean()))
  low,high=interval(100*(1-np.sqrt(v[idx].mean(1)/baseline[idx].mean(1))))
  pref=get(kind,model+'_rss485')<get(kind,model+'_rss489')
  loss=get(kind,model+'_485')
  print(model,kind,'rmse, gain CI sectors pref',np.round([np.sqrt(v.mean()),diff,low,high,sum(v<baseline),sum(pref)],4),'loss',np.round(change(loss),4))
  r=dict(method=model,kind=kind,rmse=np.sqrt(v.mean()),gain_pct=diff,low=low,high=high,better=sum(v<baseline),prefer485=sum(pref))
  for i in range(33):
   sector[i].update({model+'_'+kind+'_rmse':np.sqrt(v[i]),model+'_'+kind+'_485':loss[i],model+'_'+kind+'_489':get(kind,model+'_489')[i]})
  rows.append(r)
 ratio=get('sec',model+'_485')/get('pri',model+'_485')
 print('ratio',np.round(change(ratio),4),'neighbor',np.round(change(get('sec',model+'_489')),4))
 for i in range(33):sector[i][model+'_ratio']=ratio[i]
save('summary.csv',rows)
save('sectors.csv',sector)
for r in sector:
 if r['sector'] in (90,94):print(r['sector'],r['tracked_sec_485'],r['tracked_sec_489'],r['tracked_ratio'])
