"""Conditional two uniform discs, Keplerian separation, no spots or reflection."""
from verify485 import *
from scipy.optimize import least_squares
P0=5.214519630505921; T0=1326.3493161418673
def model(b,days):
    # k=R2/R1, r=R1/a, j=J2/J1, c=cos i, h=e cos w, g=e sin w
    k,r,j,c,h,g,dt=b
    e=np.hypot(h,g)
    w=np.arctan2(g,h)
    f0=np.pi/2-w
    E0=np.arctan2(np.sqrt(1-e*e)*np.sin(f0),e+np.cos(f0))
    M=E0-e*np.sin(E0)+2*np.pi*(days-dt/24)/P0
    E=M.copy()
    for _ in range(6):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    a=np.cos(E)-e;v=np.sqrt(1-e*e)*np.sin(E)
    x=a*np.cos(w)-v*np.sin(w);y=a*np.sin(w)+v*np.cos(w)
    z=np.hypot(x,c*y)/r
    z=np.clip(z,abs(k-1)+1.e-9,k+1-1.e-9)
    u=(z*z+1-k*k)/(2*z)
    area=np.arccos(np.clip(u,-1,1))+k*k*np.arccos(np.clip((z-u)/k,-1,1))-z*np.sqrt(np.maximum(0,1-u*u))
    return np.where(y>0,1,j)*area/(np.pi*(1+j*k*k))
def profiles(rows,channel=0):
    obs=[]
    for s,ph,k,u,f in rows:
        x=u+(T-T0+(ph+k)*(P-P0))*24
        for b in np.unique(np.floor(x*4).astype(int)):
            mask=(x>=b/4)&(x<(b+1)/4)
            if mask.sum()>=4 and -16<=b<16:
                obs.append((season(s),ph,(b+.5)/4,f[channel,mask].mean()))
    q=np.asarray(obs)
    curveset=[]
    for group in range(3):
        for ph in [0,.517]:
            for t in np.arange(-3.875,4,.25):
                z=q[(q[:,0]==group)&(q[:,1]==ph)&(q[:,2]==t),3]
                curveset.append((group,ph,t,z.mean(),np.std(z,ddof=1)/np.sqrt(len(z))))
    return np.array(curveset).T
def fit(data,groups=(0,1,2),prior=.178,fixed=None,circular=False):
    group,ph,x,y,sig=data
    mask=np.isin(group,groups)
    days=ph*P0+x/24
    start=np.array([.58,.077,.22,.065,.025,0.,0.])
    lower=[.18,.025,.005,0.,-.08,-.5,-.5]
    upper=[1.5,.23,1.5,.35,.08,.5,.5]
    if fixed is not None:start[0]=fixed
    if circular:start[4:6]=0
    free=[i for i in range(7) if not ((i==0 and fixed is not None) or (i in (4,5) and circular))]
    def fun(v,full=False):
        b=start.copy();b[free]=v
        pred=model(b,days)
        # For each season allow the same dilution for both eclipses.
        for k in range(3):
            m=group==k
            pred[m]*=np.sum(pred[m]*y[m]/sig[m]**2)/max(np.sum((pred[m]/sig[m])**2),1.e-10)
        err=(pred-y)/sig
        if full:return b,pred,err
        if prior is None:return err[mask]
        return np.r_[err[mask],(model(b,np.linspace(-.5,.5,25)/24).mean()-prior)/.02]
    result=least_squares(fun,start[free],bounds=(np.array(lower)[free],np.array(upper)[free]),max_nfev=200)
    b,pred,err=fun(result.x,True)
    return b,pred,err,2*result.cost
if __name__=='__main__':
    rows=curves()
    data=profiles(rows)
    for opt in [{},{'circular':True},{'prior':None},{'prior':.153},{'prior':.186},{'groups':(0,1)},{'groups':(0,1),'circular':True}]+[{'fixed':i} for i in [.4,.5,.6,.7,.85,1.,1.2]]:
        b,pred,err,cost=fit(data,**opt)
        print(opt,b.round(5),round(cost,1),round(sum(err[-64:]**2),1))
    print('SAP',fit(profiles(rows,1))[0])
