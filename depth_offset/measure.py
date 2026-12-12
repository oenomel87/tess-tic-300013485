from common import *
def sector(path):
 with fits.open(path) as h, fits.open(next(data.glob('*/'+path.name.replace('_tp.fits','_lc.fits')))) as l:
  s=h[0].header['SECTOR'];ccd=h[0].header['CCD']
  b=l[1].data;a=h[1].data
  m=(b['QUALITY']==0)&np.isfinite(b['TIME']+b['PDCSAP_FLUX']+b['SAP_FLUX'])
  t=b['TIME'][m].astype(float)
  ix=np.searchsorted(a['CADENCENO'],b['CADENCENO'][m])
  assert np.array_equal(a['CADENCENO'][ix],b['CADENCENO'][m])
  im=a['FLUX'][ix].astype(float)
  point=np.c_[a['POS_CORR1'][ix],a['POS_CORR2'][ix]].astype(float)
  hdr=h[2].header;w=WCS(hdr,naxis=2)
  center=position(w,2000+(np.median(t)+5455)/365.25)[0]
  x,y=center
  ap=(h[2].data&2)>0
  pdc=b['PDCSAP_FLUX'][m].astype(float);sap=b['SAP_FLUX'][m].astype(float)
  model=response(s,ccd,hdr['CRVAL1P']+x,hdr['CRVAL2P']+y)
 yy,xx=np.indices(im.shape[1:])
 region=np.maximum(abs(xx-round(x)),abs(yy-round(y)))<=3
 xx=xx[region].astype(float);yy=yy[region].astype(float)
 assert not ap[~region].any()
 ap=ap[region]
 im=im[:,region]
 plane=np.stack([np.ones_like(xx),xx-x,yy-y],axis=1)
 Q=np.eye(49)-plane@np.linalg.pinv(plane)
 phase=(t-T)/P
 clear=np.minimum(abs(phase-np.rint(phase)),abs(phase-.5165-np.rint(phase-.5165)))*P*24>4
 mid=np.nanmedian(point[clear],axis=0)
 drift=np.where(np.isfinite(point),point,mid)-mid
 r=next(r for r in obs if int(r['sector'])==s)
 shift=np.array([float(r['dx']),float(r['dy'])])
 # CD in degrees per pixel, with RA projected onto tangent plane.
 cd=w.pixel_scale_matrix*3600
 def psf(offset,adj,width=None):
  loc=center+offset@np.linalg.inv(cd.T)+adj
  dx=xx-loc[:,0,None];dy=yy-loc[:,1,None]
  if width is None:return map_coordinates(model,[58+9*dy,58+9*dx],order=1,mode='constant')
  def g(d):return .5*(erf((d+.5)/(np.sqrt(2)*width))-erf((d-.5)/(np.sqrt(2)*width)))
  return g(dx)*g(dy)
 # Fixed-sector calibration. No injected direction is passed to the search.
 templates=np.stack([psf(xy,shift),psf(xy,0),psf(xy,0,.55)])@Q
 templates/=np.linalg.norm(templates,axis=-1,keepdims=True)

 outside=clear
 disp=drift
 lag=45
 pair=outside[lag:] & outside[:-lag] & (t[lag:]-t[:-lag]<.08)
 delta_d=(disp[lag:]-disp[:-lag])[pair]
 delta_f=(im[lag:]-im[:-lag])[pair]
 slope=np.linalg.lstsq(delta_d,delta_f,rcond=None)[0]
 for _ in range(2):
  err=np.sqrt(np.mean((delta_f-delta_d@slope)**2,axis=1))
  keep=err<np.percentile(err,98)
  slope=np.linalg.lstsq(delta_d[keep],delta_f[keep],rcond=None)[0]

 def windows(ph):
  x=(t-T)/P-ph
  ret=[]
  for k,v,_ in trial(t,np.c_[im,disp],sap,ph):
   hour=(x-k)*P*24
   a=abs(hour)<6;u=hour[a];inner=abs(u)<1.25;side=abs(u)>2.6
   def dep(z):
    base=np.polyval(np.polyfit(u[side],z[a][side],1),u[inner])
    return 100*(1-z[a][inner]/base).mean()
   ret.append((v[:49],v[49:],dep(pdc),dep(sap)))
  return [np.array(b) for b in zip(*ret)]
 masks=np.c_[xx-x,yy-y]@cd.T
 maskcenter=masks[ap].mean(0)
 direction=cd[:,0]/np.linalg.norm(cd[:,0])
 r=dict(sector=s,ccd=ccd,orientation=np.degrees(np.arctan2(*direction[::-1])),mask_e=maskcenter[0],mask_n=maskcenter[1],jitter_pix=np.sqrt((disp**2).sum(1).mean()))
 pri,sec=[windows(ph) for ph in [0,.5165]]
 for name,ev in [('pri',pri),('sec',sec)]:
  imgs,dr,d1,d2=ev
  r[name+'_n']=len(imgs);r[name+'_pdc']=d1.mean();r[name+'_sap']=d2.mean()
  r[name+'_motion_e'],r[name+'_motion_n']=dr.mean(0)@cd.T
  r[name+'_motion_rms']=np.sqrt((dr**2).sum(1).mean())
 ref=pri[0].mean(0)
 def find(a):
  return locate((templates@a))
 def xypos(ev,fix=False):
  z=ev[0].mean(0)
  if fix:z=z-ev[1].mean(0)@slope
  return find(z)
 for fix in [False,True]:
  p=xypos(pri,fix);b=xypos(sec,fix)
  for j,label in enumerate(methods):
   key=('corr_' if fix else '')+label
   r[key+'_e'],r[key+'_n']=b[j]-p[j];r[key+'_dist']=norm(b[j]-p[j]);r[key+'_edge']=int(max(abs(b[j]))>=16)
 r['corr_sec_sap']=100*(sec[0].mean(0)-sec[1].mean(0)@slope)[ap].sum()/np.median(sap)
 # Injection: scale the observed primary map and the corresponding measured aperture losses identically.
 controls=[windows(ph) for ph in phases]
 patterns=[ref,6.2*psf(np.zeros((1,2)),shift)[0]]
 tests=[]
 for name,pattern in zip(['empirical','prf'],patterns):
  depth=pri[2].mean() if name=='empirical' else 100*pattern[ap].sum()/np.median(sap)*pri[2].mean()/pri[3].mean()
  for ratio in [.16,.22,.29]:
   for block,c in enumerate(controls):
    injected=c[0].mean(0)+ratio*pattern
    delta=find(injected)-find(pattern)
    d=dict(sector=s,source=name,ratio=ratio,block=block,pdc=c[2].mean()+ratio*depth,sap=c[3].mean()+ratio*100*pattern[ap].sum()/np.median(sap))
    for j,label in enumerate(methods):
     d[label+'_e'],d[label+'_n']=delta[j];d[label+'_dist']=norm(delta[j])
    tests.append(d)
 # All balanced half splits of the secondary events.
 import itertools
 splits=[]
 for indices in itertools.combinations(range(len(sec[0])),len(sec[0])//2):
  a=np.isin(np.arange(len(sec[0])),indices)
  if not a.any():continue
  loc=find(sec[0][~a].mean(0))[0]-find(ref)[0]
  splits.append([sec[2][a].mean(),loc[0],norm(loc),sec[2][~a].mean()])
 return r,tests,splits,templates[0]@np.stack([ref,sec[0].mean(0)],axis=1)
if __name__=='__main__':
 runs=sorted([sector(f) for f in data.glob('*/*300013489*tp.fits')],key=lambda q:q[0]['sector'])
 rows=[q[0] for q in runs];assert len(rows)==33
 scores=np.stack([q[3] for q in runs])
 sectors=col(rows,'sector')
 groups=[]
 for name,mask in [('S1-13',sectors<=13),('S27-39',(sectors>=27)&(sectors<=39)),('S87-96',sectors>=87),('all',sectors>0)]:
  primary,secondary=locate(scores[mask].mean(0).T)
  east,north=secondary-primary
  groups.append(dict(group=name,n=mask.sum(),east=east,north=north,distance=norm(secondary-primary)))
 write('stacked.csv',groups)
 write('sectors.csv',rows)
 write('injections.csv',[r for q in runs for r in q[1]])
 print('splits',list(map(lambda r:len(r[2]),runs)))
 np.savez(here/'splits.npz',**{str(i):np.array(q[2]) for i,q in enumerate(runs)})
