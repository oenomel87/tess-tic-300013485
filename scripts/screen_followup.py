from verify485 import root, np, fits, csv
def smoothed(y,n):
    return np.median(np.lib.stride_tricks.sliding_window_view(np.pad(y,n,mode='reflect'),2*n+1),axis=1)
def depth(t,y,p,d,t0):
    j=np.rint((t-t0)/p).astype(int)
    x=(t-t0-j*p)/d
    out=[]
    for k in np.unique(j[abs(x)<.5]):
        a,b=x[j==k],y[j==k]
        l,c,r=[b[(a>=u)&(a<v)] for u,v in ((-1.45,-.65),(-.5,.5),(.65,1.45))]
        if min(len(l),len(c),len(r))>=.45*d*144:
            out.append((k,(np.mean(l)+np.mean(r))/2-np.mean(c)))
    return np.array(out).reshape((-1,2))
def read(tic):
    paths=sorted((root/'data/tess').glob(f'*-{tic:016d}-*_lc.fits'))
    arrays={}
    for path in paths:
        with fits.open(path) as h:
            a=h[1].data
            t,y,v=[a[k].astype(float) for k in ('TIME','PDCSAP_FLUX','SAP_FLUX')]
            m=(a['QUALITY']==0)&np.isfinite(t+y+v)
            t=t[m]
            k=((t-t[0])*144).astype(int)
            n=np.bincount(k)
            t,y,v=[np.bincount(k,z)[n>=3]/n[n>=3] for z in [t,y[m],v[m]]]
            y,v=[(z/np.median(z)-1)*100 for z in (y,v)]
            seg=[]
            for ix in np.split(np.arange(len(t)),np.where(np.diff(t)>.1)[0]+1):
                if len(ix)>=50:seg.append([t[ix],y[ix]-smoothed(y[ix],60),v[ix]-smoothed(v[ix],60)])
            arrays[h[0].header['SECTOR']]=np.hstack(seg)
    return arrays
def series(a,upper,lower=0):return np.hstack([v for s,v in a.items() if lower<s<=upper])
