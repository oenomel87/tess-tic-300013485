"""Inject into disjoint out-of-eclipse TPF windows. No writes to input FITS."""
from pathlib import Path
import sys,csv
root=Path(__file__).resolve().parents[1]
out=root/'output/injection'
out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(root/'prf33'))
from experiment import data,fits,np,position,WCS,response,map_coordinates,erf,trial,P,T
obs=list(csv.DictReader(open(out.parent/'prf33/events.csv')))
methods=['gauss','prf','tracked']
labels=['485','489']
phases=[m+h/(24*P) for m in [.5165/2,(1+.5165)/2] for h in [-19.5,-6.5,6.5,19.5]]
def save(n,rows):
 with (out/n).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def calc(path):
 with fits.open(path) as h, fits.open(next(data.glob('*/'+path.name.replace('_tp.fits','_lc.fits')))) as l:
  s=int(h[0].header['SECTOR']);ccd=h[0].header['CCD']
  b=l[1].data;a=h[1].data
  m=(b['QUALITY']==0)&np.isfinite(b['TIME']+b['PDCSAP_FLUX']+b['SAP_FLUX'])
  t=b['TIME'][m].astype(float)
  ix=np.searchsorted(a['CADENCENO'],b['CADENCENO'][m])
  assert np.array_equal(a['CADENCENO'][ix],b['CADENCENO'][m])
  im=a['FLUX'][ix].astype(float)
  point=np.c_[a['POS_CORR1'][ix],a['POS_CORR2'][ix]].astype(float)
  hdr=h[2].header
  pos=position(WCS(hdr,naxis=2),2000+(np.median(t)+5455)/365.25)[:2]
  x,y=pos[0]
  model=response(s,ccd,hdr['CRVAL1P']+x,hdr['CRVAL2P']+y)
 yy,xx=np.indices(im.shape[1:])
 region=np.maximum(abs(xx-round(x)),abs(yy-round(y)))<=3
 xx=xx[region].astype(float);yy=yy[region].astype(float)
 im=im[:,region];assert np.isfinite(im).all()
 plane=np.stack([np.ones_like(xx),xx-x,yy-y],axis=1)
 Q=np.eye(49)-plane @ np.linalg.pinv(plane)
 phase=(t-T)/P
 clear=np.minimum(abs(phase-np.rint(phase)),abs(phase-.5165-np.rint(phase-.5165)))*P*24>4
 mid=np.nanmedian(point[clear],axis=0)
 drift=np.where(np.isfinite(point),point,mid)-mid
 ref={(r['kind'],int(r['cycle'])):r for r in obs if int(r['sector'])==s}
 r=next(iter(ref.values()));offset=np.array([float(r['dx']),float(r['dy'])])
 def psf(p,width=None):
  dx=xx-p[...,0,None];dy=yy-p[...,1,None]
  if width is None:return map_coordinates(model,[58+9*dy,58+9*dx],order=1,mode='constant')
  def g(d):return .5*(erf((d+.5)/(np.sqrt(2)*width))-erf((d-.5)/(np.sqrt(2)*width)))
  return g(dx)*g(dy)
 def basis(inner):
  a=np.stack([psf(pos,.55),psf(pos),psf(pos+offset+drift[inner].mean(0))]) @ Q
  return a/np.linalg.norm(a,axis=-1,keepdims=True)
 def score(diff,B):
  # Reduction in squared residual after fitting one nonnegative amplitude plus a plane.
  z=np.maximum(diff @ B.reshape(6,49).T,0)**2
  return z[...,::2]-z[...,1::2]
 # Confirm algebra against the previous event-by-event fits.
 for kind,ph in [('pri',0),('sec',.5165)]:
  for k,img,_ in trial(t,im,t,ph):
   prior=ref[kind,k]
   expected=[float(prior[u+'_rss489'])-float(prior[u+'_rss485']) for u in methods]
   np.testing.assert_allclose(score(img,basis(abs(phase-ph-k)*P*24<1.25)),expected,atol=1e-9)
 rows=[];used=np.zeros(len(t),bool)
 rng=np.random.default_rng(485+s)
 err=rng.normal(0,.10,size=2)
 for block,ph in enumerate(phases):
  cycle=np.rint(phase-ph);u=(phase-ph-cycle)*P*24
  for k,img,_ in trial(t,im,t,ph):
   w=(cycle==k)&(abs(u)<6);inner=w&(abs(u)<1.25)
   assert clear[w].all() and not used[w].any()
   used[w]=True
   B=basis(inner)
   def record(scenario,source,loss,scores):
    rows.append(dict(sector=s,block=block,cycle=k,scenario=scenario,source=source,loss=loss,**dict(zip(methods,scores))))
   record('null','none',0,score(img,B))
   # Per-cadence response, with a fixed additional astrometric error in a stress test.
   p=pos[:,None,:]+offset+drift[inner]
   sources=[('moving',psf(p)),('shifted',psf(p+err)),('broad',psf(p,.65))]
   for loss,total,flat in [(6.2,3.69,.78),(1.4,4.22,.4),(.7,4.22,.4)]:
    shape=np.clip((total/2-abs(u[inner]))/((total-flat)/2),0,1)
    shape/=shape.mean()
    for scenario,pattern in sources:
     # The baseline starts at 2.6h. Linearity permits applying the mean flux loss to the difference image.
     fake=img+loss*np.mean(pattern*shape[None,:,None],axis=1)
     if len(rows)==1 and scenario=='moving':
      synth=im[w].copy();a=abs(u[w])
      mask=a<total/2
      curve=np.clip((total/2-a[mask])/((total-flat)/2),0,1)
      synth[mask]-=loss*psf(pos[0]+offset+drift[w][mask])*curve[:,None]/curve[a[mask]<1.25].mean()
      actual=next(trial(t[w],synth,t[w],ph))[1]
      np.testing.assert_allclose(actual,fake[0],atol=1e-8)
     for label,v in zip(labels,score(fake,B)):record(scenario,label,loss,v)
 return rows
if __name__=='__main__':
 rows=[]
 for path in sorted(data.glob('*/*300013489*tp.fits'),key=lambda f:(f.parent.name!='tess',f.name)):
  r=calc(path);rows.extend(r)
  print(r[0]['sector'],len(r)//19,flush=True)
 save('injections.csv',rows)
