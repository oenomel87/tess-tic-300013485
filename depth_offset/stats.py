from common import *
rng=np.random.default_rng(485)
N=10000
rows=records('sectors.csv')
pr=records('../prf33/sectors.csv')
c=lambda k:col(rows,k)
s=c('sector')
assert np.array_equal(col(pr,'sector'),s)
epoch=np.searchsorted([13,39],s)
x=c('sec_pdc');e=c('aligned_e');d=c('aligned_dist')
def q(v):return dict(zip(['low','median','high'],np.percentile(v,[2.5,50,97.5])))
boot=rng.integers(33,size=(N,33))
out=[]
def check(label,u,v,w):
 out.append(dict(test=label,n=len(u),east=rho(u,v),distance=rho(u,w)))
for label,u in [('PDC',x),('SAP',c('sec_sap')),('relative',x/c('pri_pdc'))]+[(k,col(pr,k)) for k in ('aligned_sec_485','aligned_sec_489','aligned_ratio')]:
 check(label,u,e,d)
for m in ['catalog','gaussian','corr_aligned']:
 check(m,x,c(m+'_e'),c(m+'_dist'))
check('motionSAP',c('corr_sec_sap'),c('corr_aligned_e'),c('corr_aligned_dist'))
groups=[]
for label,b in [('inside',c('aligned_edge')==0),('omit90_94',~np.isin(s,[90,94])),('positive',x>0)]+[('epoch'+str(j+1),epoch==j) for j in range(3)]+[('ccd'+str(j),c('ccd')==j) for j in range(1,5)]:
 check(label,x[b],e[b],d[b])
 groups.append(dict(group=label,n=b.sum(),mean_depth=x[b].mean(),median_e=np.median(e[b]),median_dist=np.median(d[b])))
write('groups.csv',groups)
write('checks.csv',out)
for a in out:print(a['test'],a['n'],round(float(a['east']),3),round(float(a['distance']),3))
print('edges',s[c('aligned_edge')>0],c('sec_n').sum())
ang=np.radians(c('orientation'))
cov={k:c(k) for k in ['jitter_pix','sec_motion_rms','sec_motion_e','sec_motion_n','mask_e','mask_n']}
cov.update(cos=np.cos(ang),sin=np.sin(ang))
write('motion.csv',[dict(variable=k,depth=rho(v,x),east=rho(v,e),distance=rho(v,d)) for k,v in cov.items()])
A=np.eye(3)[epoch];B=np.eye(4)[c('ccd').astype(int)-1];C=np.c_[np.cos(ang),np.sin(ang)]
R=rankdata(np.c_[x,e,d],axis=0)
partial=[]
for label,M in [('epoch',A),('CCD',B),('angle',np.c_[np.ones(33),C]),('combined',np.c_[A,B,C]),('with_jitter',np.c_[A,B,C,rankdata(c('jitter_pix'))])]:
 u,v,w=(R-M@np.linalg.pinv(M)@R).T
 partial.append(dict(control=label,rank=np.linalg.matrix_rank(M),east=corr(u,v),distance=corr(u,w)))
write('partial.csv',partial)
inj=records('injections.csv')
splits=np.load(here/'splits.npz')
Z=np.stack([a[rng.integers(len(a),size=N)] for i in range(33) for a in [splits[str(i)]] if len(a)],axis=1)
sim=[]
for j,(k,y) in enumerate([('aligned_e',e),('aligned_dist',d)]):
 real=rho(x,y)
 def add(label,v):
  sim.append(dict(metric=k,test=label,**q(v),fraction_le_obs=np.mean(v<=real),negative=np.mean(v<0)))
 add('bootstrap',rho(x[boot],y[boot]))
 add('split',rho(Z[:,:,0],Z[:,:,j+1]))
 add('matched',rho(Z[:,:,3],Z[:,:,j+1]))
 for src in ['empirical','prf']:
  for ratio in [.16,.22,.29]:
   a=[r for r in inj if r['source']==src and float(r['ratio'])==ratio]
   assert np.array_equal(col(a,'sector'),np.repeat(s,8))
   take=rng.integers(8,size=(N,33))
   sample=lambda key:col(a,key).reshape(33,8)[np.arange(33),take]
   add(src+str(ratio),rho(sample('pdc'),sample(k)))
even=c('sec_n')%2==0
for j,k in enumerate(['aligned_e','aligned_dist']):
 for index,name in [(3,'matched_even'),(0,'split_even')]:
  v=rho(Z[:,even,index],Z[:,even,j+1])
  sim.append(dict(metric=k,test=name,**q(v),fraction_le_obs='',negative=np.mean(v<0)))
write('simulations.csv',sim)
