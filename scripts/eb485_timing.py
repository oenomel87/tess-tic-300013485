from eb485 import *
from astropy.time import Time
from astropy import coordinates as coord,units as units
from astropy.utils import iers
iers.conf.auto_download=False
def btjd(mjd):
    # Geocentric light time. Topocentric correction is below 0.03 seconds.
    t=Time(np.array(mjd),format='mjd',scale='utc')
    star=coord.SkyCoord(107.021803,-67.659779,unit='deg')
    earth=coord.get_body_barycentric('earth',t.tdb)
    return t.tdb.jd-2457000+earth.dot(star.cartesian).to_value(units.au)/173.144632674
def timing(rows,b):
    grid=np.arange(-55,55.1,1)
    z=[]
    for s,ph,n,x,y in rows:
        if ph!=0:continue
        time=x/24+T-T0+n*(P-P0)
        shapes=model(b,time[None,:]-grid[:,None]/1440)
        score=(shapes@y[0])/np.sqrt(np.sum(shapes**2,axis=1))
        lag=float(maximum(grid,score))
        z.append(dict(sector=s,cycle=n,btjd=T0+n*P0+lag/1440,OC_min=lag))
    save('oc.csv',z)
    n=np.array([r['cycle'] for r in z]);lag=np.array([r['OC_min'] for r in z]);s=np.array([r['sector'] for r in z])
    u=(n-n.min())/np.ptp(n)
    rng=np.random.default_rng(485)
    sec=np.unique(s)
    results=[]
    for i in range(3001):
        take=np.arange(len(u)) if i==0 else np.concatenate([np.where(s==v)[0] for v in rng.choice(sec,len(sec))])
        results.append(np.polyfit(u[take],lag[take],2)[0]/4)
    coef=np.polyfit(n,lag,1)
    print('linear corrected',T0+coef[1]/1440,P0+coef[0]/1440,'oc rms',np.std(lag-np.polyval(coef,n)), 'edge',sum(abs(lag)>53))
    print('curvature min',results[0],np.percentile(results[1:],[2.5,97.5]))
    return n,lag,s
