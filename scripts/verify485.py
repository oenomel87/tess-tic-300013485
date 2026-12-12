"""Independent reduction of local native 2-min measurements. No external catalog calls."""
from pathlib import Path
import numpy as np
import csv
from astropy.io import fits
from astropy.wcs import WCS
root=Path(__file__).resolve().parents[1]
out=root/'output/validation'
out.mkdir(parents=True,exist_ok=True)
P,T=5.21453,1326.3510995677675
def save(name,rows):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def season(s):return 0 if s<14 else 1 if s<40 else 2
def curves():
    paths=sorted((root/'data').glob('*/tess*-s????-0000000300013489-*_lc.fits'))
    assert len(paths)==33
    # Preserve the original reduction order (follow-up files, then discovery sector).
    paths.sort(key=lambda path: "-s0001-" in path.name)
    rows=[]
    for path in paths:
        with fits.open(path) as h:
            a=h[1].data
            s=h[0].header['SECTOR']
            t,y,v=[a[k].astype(float) for k in ('TIME','PDCSAP_FLUX','SAP_FLUX')]
            m=(a['QUALITY']==0)&np.isfinite(t+y+v)
            t=t[m]
            flux=np.array([100*(q[m]/np.median(q[m])-1) for q in (y,v)])
            for ph in [0,.517]:
                j=np.rint((t-T)/P-ph)
                x=(t-T-P*(j+ph))*24
                for k in np.unique(j):
                    mask=(j==k)&(abs(x)<5.5)
                    u=x[mask];f=flux[:,mask]
                    if min(sum(u<-3),sum(u>3))<42 or sum(abs(u)<1.5)<64: continue
                    side=abs(u)>3
                    trend=np.polyfit(u[side],f[:,side].T,1)
                    resid=trend[0,:,None]*u+trend[1,:,None]-f
                    # Retain eclipses, clip extreme isolated glitches in either direction.
                    sigma=1.4826*np.median(abs(resid[:,side]),axis=1)
                    resid=np.clip(resid,-7*sigma[:,None],7*sigma[:,None])
                    rows.append((s,ph,int(k),u,resid))
    return rows
def maximum(grid,scores):
    i=np.clip(np.argmax(scores,axis=-1),1,len(grid)-2)
    z=np.take_along_axis(scores,i[...,None]+np.arange(-1,2),axis=-1)
    dd=z[...,0]-2*z[...,1]+z[...,2]
    return grid[i]+(grid[1]-grid[0])*np.clip(.5*(z[...,0]-z[...,2])/np.where(dd==0,1,dd),-1,1)
def compute(rows,method=0,channel=0):
    rng=np.random.default_rng(485)
    # Cross-correlate the same symmetric profile for all cycles; no free event phases.
    grid=np.arange(-1.4,1.401,.02)
    shifts=[];cycles=[];scores=[];depth=[];events=[]
    for s,ph,k,u,r in rows:
        xx=abs(u[None,:]-grid[:,None])
        prof=np.exp(-.5*(xx/.88)**2) if method==0 else np.clip((1.9-xx)/1.65,0,1)
        score=np.sum(prof*r[channel],axis=1)/np.sqrt(np.sum(prof**2,axis=1))
        lag=float(maximum(grid,score))
        events.append(dict(sector=s,cycle=k,phase=ph,lag_min=round(lag*60,3),depth_pct=round(r[channel,abs(u)<1.25].mean(),6)))
        shifts.append(lag);cycles.append(k+ph);scores.append(score);depth.append(r[channel,abs(u)<1.25].mean())
    if not method and not channel:save('native_events.csv',events)
    S=np.array([r[0] for r in rows])
    A=np.array([r[1] for r in rows])
    C=np.array(cycles);scores=np.array(scores);depth=np.array(depth)
    G=np.array([season(s) for s in S])
    results={}
    for ph in (0,.517):
        for g in range(3):
            idx=(A==ph)&(G==g)
            ns=np.unique(S[idx])
            w=rng.multinomial(len(ns),np.ones(len(ns))/len(ns),size=2000)
            w=np.vstack([np.ones(len(ns)),w])[:,np.searchsorted(ns,S[idx])]
            lag=maximum(grid,w@scores[idx])
            amp=w@depth[idx]/np.sum(w,axis=1)
            results[ph,g]=(C[idx].mean(),lag,amp)
            print(ph,g,idx.sum(),'lag(min)',np.round(np.r_[lag[0],np.percentile(lag[1:],[2.5,97.5])]*60,2),'depth%',np.round(np.r_[amp[0],np.percentile(amp[1:],[2.5,97.5])],4))
    # Regress the three season centers vs cycle number.
    X=np.array([[1,results[0,g][0]] for g in range(3)])
    b=np.linalg.pinv(X)@np.array([results[0,g][1] for g in range(3)])
    period=P+b[1]/24
    epoch=T+b[0]/24
    print('period',period[0],np.percentile(period[1:],[2.5,97.5]),'epoch',epoch[0],np.percentile(epoch[1:],[2.5,97.5]))
    shift=[]
    for g in range(3):
        sh=.017*P*24+results[.517,g][1]-results[0,g][1]-b[1]*(results[.517,g][0]-results[0,g][0])
        shift.append(sh)
        print('sec offset h',sh[0],np.percentile(sh[1:],[2.5,97.5]))
    diff=(shift[-1]-shift[0])*60
    print('change',diff[0],np.percentile(diff[1:],[2.5,97.5]))
    return results,shift,period,epoch
if __name__=='__main__':
    r=curves()
    for m,ch in [(0,0),(1,0),(0,1)]:
        print('PROFILE',m,ch)
        compute(r,m,ch)
