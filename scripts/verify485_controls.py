from verify485 import *
from screen_followup import read
from neighbor485 import extract
def shuffle():
    # Remove primary ±6h, then slide a 2.5h box against local shoulders through remaining phases.
    # In trials shift the full phase curve of each sector coherently, then maximize over locations.
    a=read(300013489)
    grid=np.arange(.085,.916,.002)
    rng=np.random.default_rng(485)
    matrices=[]
    for s,(t,y,v) in a.items():
        phase=((t-T)/P)%1
        idx=np.argsort(phase);q=phase[idx]
        u=np.r_[0,np.cumsum(y[idx])]
        means=[]
        for l,r in [(-1.45,-.65),(-.5,.5),(.65,1.45)]:
            i,j=[np.searchsorted(q,grid+xx*2.5/(24*P)) for xx in (l,r)]
            means.append(np.divide(u[j]-u[i],j-i,out=np.full(len(grid),np.nan),where=(j-i)>=12))
        z=(means[0]+means[2])/2-means[1]
        matrices.append(z)
    A=np.stack(matrices)
    def average(b):
        return np.nanmean(b,axis=-2)
    obs=average(A)
    k=obs.argmax()
    print('secondary',grid[k],obs[k],np.isfinite(A[:,k]).sum(),sum(A[:,k]>0))
    null=[]
    for _ in range(100):
        shifts=rng.integers(0,len(grid),size=(100,len(A),1))
        null.extend(average(A[np.arange(len(A))[None,:,None],(shifts+np.arange(len(grid)))%len(grid)]).max(axis=1))
    null=np.array(null)
    print('null',sum(null>=obs[k]),len(null),np.percentile(null,[50,95,99,100]))
    save('phase_scan.csv',[dict(phase=x,mean_pct=y) for x,y in zip(grid,obs)])
    np.savetxt(out/'control_maxima.csv',null,delimiter=',',header='max_pct',comments='')
    return grid,obs,null
def pixels():
    grids=extract()
    rows=[]
    for s,ph,j,xy,diff in grids:
        # Matched point-like weights on the native pixel grid for each hypothesized source.
        def kernel(x,y,width):
            w=np.exp(-np.sum((xy-[x,y])**2,axis=2)/(2*width**2))
            return w/np.linalg.norm(w)
        row=dict(sector=s,phase=ph,cycle=int(j))
        for w in (11,16,21):
            for pos,x,y in [('485',0,0),('489',-17.35,-14.35)]:
                row[pos+'_'+str(w)]=float(np.nansum(diff*kernel(x,y,w)))
        rows.append(row)
    save('location.csv',rows)
    comp=[]
    for ph in (0,.517):
        for w in (11,16,21):
            selected=[r for r in rows if r['phase']==ph]
            diff=np.array([r['485_'+str(w)]-r['489_'+str(w)] for r in selected])
            sectors=np.array([r['sector'] for r in selected])
            values=np.array([diff[sectors==s].mean() for s in np.unique(sectors)])
            print('spatial',ph,w,sum(diff>0),len(diff),values.round(3),'min omit one',np.min((sum(values)-values)/5))
            if w==16:comp.append(values)
    return np.array(comp)
if __name__=='__main__':
    grid,obs,null=shuffle()
    comp=pixels()
