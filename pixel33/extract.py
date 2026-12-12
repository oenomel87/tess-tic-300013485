"""Matched-window TESS TPF comparison. Units of difference images are electrons/second."""
from fetch import np, fits, out, names, here, manifest
from astropy.wcs import WCS
import csv
from scipy.special import erf
P,T=5.214519630505921,1326.3493161418673
old={int(r['sector']):r for r in csv.DictReader(open(here/'coverage.csv'))}
cat=list(csv.DictReader(open(here/'positions.csv')))
ids=['5280724172322159872','5280724176618264192','5280724176618264064']
def write(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def position(w,year):
 pos=[]
 for i in ids:
  c=next(r for r in cat if r['source_id']==i)
  ra,dec=float(c['ra']),float(c['dec'])
  pmra,pmdec=(7.267,46.336) if i==ids[1] else (float(c['pmra']),float(c['pmdec']))
  pos.append((ra+pmra*(year-2016)/3.6e6/np.cos(np.deg2rad(dec)),dec+pmdec*(year-2016)/3.6e6))
 return w.all_world2pix(pos,0)
def trial(t,flux,sap,phase,half=1.25):
 x=(t-T)/P-phase
 n=np.rint(x);u=(x-n)*P*24
 for k in np.unique(n[abs(u)<1.5]):
  m=(n==k)&(abs(u)<6)
  a=u[m]
  if min(sum(a<-3),sum(a>3))<50 or sum(abs(a)<1.5)<60:continue
  side=abs(a)>2.6
  design=np.c_[a,np.ones(len(a))]
  inner=abs(a)<half
  weight=-inner.astype(float)/sum(inner)
  weight[side]=design[inner].mean(0) @ np.linalg.pinv(design[side])
  yield int(k),np.tensordot(weight,flux[m],axes=1),weight @ sap[m]
def run(name):
 f=manifest[name][0]
 lc=manifest[name.replace('_tp.fits','_lc.fits')][0]
 with fits.open(f) as h, fits.open(lc) as l:
  lc=l[1].data;d=h[1].data
  s=int(h[0].header['SECTOR'])
  m=(lc['QUALITY']==0)&np.isfinite(lc['TIME']+lc['PDCSAP_FLUX']+lc['SAP_FLUX'])
  t=lc['TIME'][m].astype(float);sap=lc['SAP_FLUX'][m].astype(float)
  ix=np.searchsorted(d['CADENCENO'],lc['CADENCENO'][m])
  assert np.array_equal(d['CADENCENO'][ix],lc['CADENCENO'][m])
  flux=d['FLUX'][ix].astype(float)
  ap=(h[2].data&2)>0
  w=WCS(h[2].header,naxis=2)
  pos=position(w,2000+(np.median(t)+5455)/365.25)
 assert np.isfinite(flux).all(),s
 yy,xx=np.indices(ap.shape);x,y=pos[0]
 dist=np.maximum(abs(xx-round(x)),abs(yy-round(y)))
 assert sum((dist<=2).ravel())==25
 def psf(x0,y0,width):
  def g(d):
   return .5*(erf((d+.5)/(np.sqrt(2)*width))-erf((d-.5)/(np.sqrt(2)*width)))
  return g(xx-x0)*g(yy-y0)
 kernels={};models={}
 for width in [.45,.55,.65]:
  g=[psf(*p,width) for p in pos]
  X=np.stack(g+[np.ones_like(xx),xx-x,yy-y],axis=2)
  pinv=np.linalg.pinv(X[dist<=3])
  kernels[width]=pinv
  models[width]=X[dist<=3].copy()
  if width==.55:frac=g[0][ap].sum()
 rows=[]
 for kind,phase in [('pri',0),('sec',.5165)]:
  events=list(trial(t,flux,sap,phase))
  assert len(events)==int(old[s][kind+'_n']),s
  if kind=='pri':template=np.mean([a for _,a,_ in events],axis=0)
  for k,img,loss in events:
   bg=np.median(img[dist>3])
   diff=img-bg
   r=dict(sector=s,ccd=int(old[s]['ccd']),kind=kind,cycle=k,frac=frac,
          sap=loss,mask=img[ap].sum(),maskbg=diff[ap].sum(),bg=bg,
          box3=diff[dist<=1].sum(),box5=diff[dist<=2].sum(),
          raw3=img[dist<=1].sum(),raw5=img[dist<=2].sum())
   for width,xinv in kernels.items():
    fit=xinv @ img[dist<=3]
    r['fit'+str(round(width*100))]=fit[0]
    if width==.55:r.update(neighbor489=fit[1],neighbor484=fit[2])
   temp=template-np.median(template[dist>3])
   r['template']=(temp[dist<=2] @ diff[dist<=2])/(temp[dist<=2] @ temp[dist<=2])
   for width,matrix in models.items():
    matrix[:,0]=temp[dist<=3]
    co=np.linalg.lstsq(matrix,img[dist<=3],rcond=None)[0]
    r['emp'+str(round(width*100))]=co[0]
    if width==.55:r['residual489']=co[1]
   rows.append(r)
 return rows
if __name__=='__main__':
 allrows=[]
 for n in names:
  r=run(n);allrows.extend(r)
  print(r[0]['sector'],len(r),round(max(abs(q['mask']-q['sap']) for q in r),5),flush=True)
 if len(set(r['sector'] for r in allrows))==33:write('events.csv',allrows)
