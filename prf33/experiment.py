"""TESS PRF tests for TIC 300013485. Calibration uses only images outside dips."""
from get_models import data,cache,out,fits,np
import csv,sys
from pathlib import Path
from functools import lru_cache
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from scipy.special import erf
from astropy.wcs import WCS
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'pixel33'))
from extract import trial,position,P,T
cat=list(csv.DictReader(open(Path(__file__).with_name('field.csv'))))
def save(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
@lru_cache(None)
def grid(era,ccd,x,y):
 f,=cache.glob(f'tess{era}*-prf-4-{ccd}-row{y:04d}-col{x:04d}.fits')
 a,h=fits.getdata(f,0,header=True)
 assert h['CCD_CREF']==x and h['CCD_RREF']==y and h['NSAMP']==9 and a.shape==(117,117)
 return a
def bracket(z,loc):
 i=np.searchsorted(loc,z)
 a,b=loc[i-1:i+1]
 return [(a,(b-z)/(b-a)),(b,(z-a)/(b-a))]
def response(s,c,x,y):
 return sum(v*w*grid(2018 if s<4 else 2019,c,i,j) for i,v in bracket(x,[45,557,1069,1580,2092]) for j,w in bracket(y,[1,513,1025,1536,2048]))
def gaussian(d):
 return .5*(erf((d+.5)/(.55*np.sqrt(2)))-erf((d-.5)/(.55*np.sqrt(2))))
def run(path):
 with fits.open(path) as h, fits.open(next(data.glob('*/'+path.name.replace('_tp.fits','_lc.fits')))) as l:
  s=h[0].header['SECTOR'];ccd=h[0].header['CCD']
  a=h[1].data;b=l[1].data
  m=(b['QUALITY']==0)&np.isfinite(b['TIME']+b['PDCSAP_FLUX']+b['SAP_FLUX'])
  t=b['TIME'][m].astype(float);ix=np.searchsorted(a['CADENCENO'],b['CADENCENO'][m])
  assert np.array_equal(a['CADENCENO'][ix],b['CADENCENO'][m])
  im=a['FLUX'][ix].astype(float)
  pointing=np.c_[a['POS_CORR1'][ix],a['POS_CORR2'][ix]].astype(float)
  hdr=h[2].header;w=WCS(hdr,naxis=2)
  year=2000+(np.median(t)+5455)/365.25
  pos=position(w,year)
  x,y=pos[0]
  model=response(s,ccd,hdr['CRVAL1P']+x,hdr['CRVAL2P']+y)
 yy,xx=np.indices(im.shape[1:])
 region=np.maximum(abs(xx-round(x)),abs(yy-round(y)))<=3
 xx=xx[region].astype(float);yy=yy[region].astype(float)
 im=im[:,region]
 plane=np.stack([np.ones_like(xx),xx-x,yy-y],axis=1)
 def stars(p,kind='prf'):
  dx=xx[:,None]-p[:,0];dy=yy[:,None]-p[:,1]
  if kind=='gauss':return gaussian(dx)*gaussian(dy)
  return map_coordinates(model,[58+9*dy,58+9*dx],order=1,mode='constant')
 # Additional calibration stars (G<19). The first three use the exact same astrometry as the original reduction.
 cal=list(pos)
 for i in (2,3,5,6,7):
  r=cat[i];dec=float(r['dec']);dt=(year-2016)/3.6e6
  sky=[float(r['ra'])+float(r['pmra'] or 0)*dt/np.cos(np.deg2rad(dec)),dec+float(r['pmdec'] or 0)*dt]
  cal.append(w.all_world2pix([sky],0)[0])
 cal=np.array(cal)
 phase=(t-T)/P
 outside=np.minimum(abs(phase-np.rint(phase)),abs(phase-.5165-np.rint(phase-.5165)))*P*24>4
 ref=np.median(im[outside],axis=0)
 mid=np.nanmedian(pointing[outside],axis=0)
 disp=np.where(np.isfinite(pointing),pointing,mid)-mid
 # Estimate how pointing variations change each pixel from pairs outside eclipses.
 lag=45
 pair=outside[lag:] & outside[:-lag] & (t[lag:]-t[:-lag]<.08)
 delta_d=(disp[lag:]-disp[:-lag])[pair]
 delta_f=(im[lag:]-im[:-lag])[pair]
 slope=np.linalg.lstsq(delta_d,delta_f,rcond=None)[0]
 for _ in range(2):
  err=np.sqrt(np.mean((delta_f-delta_d @ slope)**2,axis=1))
  keep=err<np.percentile(err,98)
  slope=np.linalg.lstsq(delta_d[keep],delta_f[keep],rcond=None)[0]
 def align(shift):
  X=np.c_[stars(cal+shift),plane]
  return X @ np.linalg.lstsq(X,ref,rcond=None)[0]-ref
 shift=least_squares(align,[0,0],bounds=(-.45,.45)).x
 def matrices(delta):
  return {'gauss':stars(pos,'gauss'),'prf':stars(pos),'aligned':stars(pos+shift),'tracked':stars(pos+shift+delta),'motionG':stars(pos,'gauss'),'motionP':stars(pos+delta),'motionA':stars(pos+shift+delta)}
 rows=[]
 for kind,ph in [('pri',0),('sec',.5165)]:
  n=np.rint(phase-ph);u=abs(phase-ph-n)*P*24
  for k,full,_ in trial(t,np.c_[im,disp],t,ph):
   raw=full[:49]
   correction=full[49:] @ slope
   inner=(n==k)&(u<1.25)
   delta=disp[inner].mean(0)
   row=dict(sector=s,ccd=ccd,kind=kind,cycle=k,dx=shift[0],dy=shift[1],px=delta[0],py=delta[1])
   for label,ps in matrices(delta).items():
    img=raw-correction if label.startswith("motion") else raw
    X=np.c_[ps,plane];pinv=np.linalg.pinv(X)
    coeff=pinv @ img
    residual=img-X @ coeff
    for i,key in enumerate(['485','489','484']):row[label+'_'+key]=coeff[i]
    # Exact linear leave-one-pixel-out error. Shift came from out-of-eclipse measurements.
    leverage=np.sum(X*pinv.T,axis=1)
    row[label+'_cv']=np.mean((residual/(1-leverage))**2)
    for i,key in enumerate(['485','489']):
     fit=np.c_[ps[:,i],plane]
     q=np.linalg.lstsq(fit,img,rcond=None)[0]
     if q[0]<0:q=np.r_[0,np.linalg.lstsq(plane,img,rcond=None)[0]]
     row[label+'_rss'+key]=sum((img-fit @ q)**2)
   rows.append(row)
 return rows
if __name__=='__main__':
 rows=[]
 for f in sorted(data.glob('*/*300013489*tp.fits'),key=lambda f:(f.parent.name!='tess',f.name)):
  if len(sys.argv)>1 and int(f.name.split('-')[1][1:]) not in map(int,sys.argv[1:]):continue
  r=run(f);rows.extend(r)
  print(r[0]['sector'],np.round([r[0]['dx'],r[0]['dy']]+[np.mean([q[k+'_485'] for q in r if q['kind']=='pri']) for k in ['gauss','prf','tracked']],3))
 save('pilot.csv' if len(sys.argv)>1 else 'events.csv',rows)
