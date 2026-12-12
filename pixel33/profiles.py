"""Fixed, uniform phase tests and eclipse profiles, using the same extraction weights as extract.py."""
from extract import *
def trace(name):
 with fits.open(manifest[name][0]) as h, fits.open(manifest[name.replace('_tp.fits','_lc.fits')][0]) as l:
  s=h[0].header['SECTOR']
  lc=l[1].data;d=h[1].data
  m=(lc['QUALITY']==0)&np.isfinite(lc['TIME']+lc['PDCSAP_FLUX']+lc['SAP_FLUX'])
  t=lc['TIME'][m].astype(float)
  ix=np.searchsorted(d['CADENCENO'],lc['CADENCENO'][m])
  flux=d['FLUX'][ix].astype(float)
  w=WCS(h[2].header,naxis=2)
  pos=position(w,2000+(np.median(t)+5455)/365.25)
  sap=lc['SAP_FLUX'][m].astype(float)
 yy,xx=np.indices(flux.shape[1:]);x,y=pos[0]
 dist=np.maximum(abs(xx-round(x)),abs(yy-round(y)))
 def g(d):
  return .5*(erf((d+.5)/(np.sqrt(2)*.55))-erf((d-.5)/(np.sqrt(2)*.55)))
 X=np.stack([g(xx-xp)*g(yy-yp) for xp,yp in pos]+[np.ones_like(xx),xx-x,yy-y],axis=2)
 pinv=np.linalg.pinv(X[dist<=3])
 y=np.c_[sap,flux[:,dist<=3] @ pinv.T[:,:3],flux[:,dist<=1].sum(1)]
 return s,t,y
def profile(t,y,ph):
 x=(t-T)/P-ph
 n=np.rint(x);u=(x-n)*P*24
 vals=[]
 for k in np.unique(n[abs(u)<1.5]):
  m=(n==k)&(abs(u)<6)
  a=u[m]
  if min(sum(a<-3),sum(a>3))<50 or sum(abs(a)<1.5)<60:continue
  side=abs(a)>2.6
  design=np.c_[a,np.ones(len(a))]
  diff=design @ np.linalg.pinv(design[side]) @ y[m][side]-y[m]
  bins=[]
  for center in np.arange(-3,3.1,.5):
   b=diff[abs(a-center)<.25]
   bins.append(b.mean(0) if len(b)>5 else np.full(5,np.nan))
  vals.append(bins)
 return np.nanmean(vals,0)
phases=np.r_[np.arange(.08,.44,.005),np.arange(.595,.925,.005),.5165]
keys=['sap','fit55','neighbor489','neighbor484','raw3']
controls=[];profiles=[]
for name in names:
 s,t,y=trace(name)
 vals=[]
 for ph in phases:
  ev=[d for k,d,_ in trial(t,y,y[:,0],ph)]
  vals.append(np.mean(ev,0) if ev else np.full(5,np.nan))
 controls.append(vals)
 profiles.append([profile(t,y,ph) for ph in [0,.5165]])
ss=np.array([int(n.split('-')[1][1:]) for n in names])
assert np.all(np.diff(ss)>0)
controls=np.array(controls)
def contrast(v):return np.nanmean(v[ss>=87],0)-np.nanmean(v[ss<40],0)
diff=contrast(controls)
write('control_phases.csv',[dict(phase=p,**dict(zip(keys,row))) for p,row in zip(phases,diff)])
for i,key in enumerate(keys):
 z=diff[:,i]
 print(key,z[-1],sum(abs(z[:-1])>=abs(z[-1])),len(z)-1,np.percentile(z[:-1],[2.5,97.5]))
rows=[]
for group,keep in [('early',ss<40),('late',ss>=87)]:
 for k,kind in enumerate(['pri','sec']):
  for time,value in zip(np.arange(-3,3.1,.5),np.nanmean(np.array(profiles)[keep,k],0)):
   rows.append(dict(group=group,kind=kind,hour=time,**dict(zip(keys,value))))
write('profiles.csv',rows)
