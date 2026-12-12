"""Difference photometry for the 5.21453-day source beside TIC 300013489."""
from screen_followup import *
from astropy.wcs import WCS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=root/'output'
P,T,D=5.21453,1326.3510995677675,2.5/24
F=10**((20.44-16.3059)/2.5)
phases=[0,.517]
def save(file,rows):
    with (out/file).open('w') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def describe(q):
    q=np.array(q)
    return np.round([len(q),q.mean(),np.std(q,ddof=1)/np.sqrt(len(q)),np.median(q)],4)
def extract():
    records=[];grids=[]
    for path in sorted((root/'data/tess').glob('*tp.fits')):
        with fits.open(path) as h:
            a=h[1].data
            s=h[0].header['SECTOR']
            m=(a['QUALITY']==0)&np.isfinite(a['TIME'])
            t=a['TIME'][m];y=a['FLUX'][m].astype(float)
            w=WCS(h[2].header,naxis=2)
            (gx,gy),(tx,ty)=w.all_world2pix([[107.02180261,-67.65977882],[107.00911724,-67.6637644]],0)
            yy,xx=np.indices(y.shape[1:])
            rr=np.maximum(abs(xx-round(gx)),abs(yy-round(gy)))
            offsets=np.stack(((xx-gx),(yy-gy)),axis=-1)@w.pixel_scale_matrix.T*3600
            for ph in phases:
                j=np.rint((t-T)/P-ph)
                u=(t-T-(j+ph)*P)*24
                for k in np.unique(j):
                    idx=(j==k)&(abs(u)<4.5)
                    b=u[idx];z=y[idx]
                    left=(b< -2.25);right=b>2.25
                    if min(sum(left),sum(right))<35 or sum(abs(b)<1.25)<40:continue
                    l,r=z[left].mean(0),z[right].mean(0)
                    frac=((b-b[left].mean())/(b[right].mean()-b[left].mean()))[:,None,None]
                    dy=l+(r-l)*frac-z
                    dy-=np.nanmedian(dy[:,rr>3],axis=1)[:,None,None]
                    diff=dy[abs(b)<1.25].mean(0)
                    grids.append((s,ph,k,offsets,diff))
                    row=dict(sector=s,phase=ph,cycle=int(k),btjd=T+(k+ph)*P)
                    for half in [1,2,3]:
                        f=dy[:,rr<=half].sum(1)
                        row['avg'+str(2*half+1)]=f[abs(b)<1.25].mean()
                        row['mid'+str(2*half+1)]=f[abs(b)<.5].mean() if sum(abs(b)<.5)>10 else None
                    records.append(row)
    save('pixels.csv',records)
    print('TIC reference',F)
    for ph in phases:
        rows=[r for r in records if r['phase']==ph]
        for col in ['avg3','avg5','avg7','mid3','mid5','mid7']:
            print(ph,col,describe([r[col]*100/F for r in rows if r[col] is not None]))
        for s in sorted(set(r['sector'] for r in rows)):
            print(s,describe([r['avg5']*100/F for r in rows if r['sector']==s]))
    return grids
if __name__=='__main__':extract()
