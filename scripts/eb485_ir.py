from eb485_timing import *
def ir():
    data=[]
    for table in ['wise','neo']:
        for line in (root/'data'/(table+'.tbl')).read_text().splitlines():
            p=line.split()
            if not p or not p[0].startswith('107.'):continue
            if int(p[9])<=0 or p[10][0]!='0' or p[12][0]!='0' or p[13]!='1' or p[6]=='null' or float(p[14])>2:continue
            data.append([float(p[4]),float(p[5]),float(p[6]),float(p[14])])
    mjd,mag,err,dist=np.array(sorted(data)).T
    t=btjd(mjd)
    phase=((t-T0)/P0)%1
    a=(phase-np.rint(phase))*P0*24
    b=(phase-.5164)*P0*24
    visits=np.cumsum(np.r_[0,np.diff(t)>15])
    delta=np.full_like(mag,np.nan)
    for j in np.unique(visits):
        m=visits==j
        base=m&(abs(a)>3)&(abs(b)>3)
        if base.sum()>=10:delta[m]=mag[m]-np.median(mag[base])
    good=np.isfinite(delta)
    print('kept',len(t),sum(good),len(np.unique(visits[good])),np.min(t),np.max(t))
    save('ir_check.csv',[dict(mjd=x,btjd=u,w1=v,error=e,dist_arcsec=r,visit=g,primary_h=f,secondary_h=l,dmag=dd) for x,u,v,e,r,g,f,l,dd in zip(mjd,t,mag,err,dist,visits,a,b,delta)])
    return a[good],b[good],delta[good],visits[good],dist[good]
if __name__=='__main__':
    a,b,y,s,r=ir()
    for x in (a,b):
        for h in [1,1.25,1.75]:
            m=abs(x)<h
            print(h,sum(m),len(np.unique(s[m])),np.mean(y[m]),np.median(y[m]),np.std(y[m])/np.sqrt(sum(m)),np.median(r[m]))
        print('samples',np.round(np.c_[x,y,s][abs(x)<1.25],3).T)
def control(a,b,y,s,half=1.25):
    # Use the same visit-wide baseline at every trial phase, including the real one.
    q=np.array([float(r['w1']) for r in csv.DictReader(open(out/'ir_check.csv')) if r['dmag']!='nan'])
    q=np.clip(q-np.array([np.median(q[s==i]) for i in s]),-.30,.30)
    rng=np.random.default_rng(485)
    trials=[]
    for _ in range(100):
        offset=rng.uniform(0,P0*24,size=(100,int(s.max())+1))[:,s]
        if not trials:offset[0]=0
        stats=[]
        for x in (a,b):
            m=abs((x+offset+12*P0)%(24*P0)-12*P0)<half
            stats.append(np.sum(m*q,axis=1)/np.maximum(m.sum(1),1))
        trials.extend(np.c_[stats[0],stats[1],np.mean(stats,axis=0)])
    t=np.array(trials)
    print('IR',half,t[0],(t[1:]>=t[0]).sum(axis=0),len(t)-1)
    return t
