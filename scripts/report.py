from eb485_ir import *
res,sh,p,t=compute(curves())
def interval(z):
    return [z[0],*np.percentile(z[1:],[2.5,97.5])]
save('timing.csv',[dict(zip(['quantity','estimate','lower95','upper95'],[name,*interval(z)])) for name,z in zip(['period_days','primary_epoch_BTJD','lag_hours_S1_13','lag_hours_S27_39','lag_hours_S87_96'],[p,t,*sh])])
rows=curves()
data=profiles(rows)
b,pred,err,cost=fit(data)
res=[]
for name,kw in [('elliptical',{}),('circular',dict(circular=True)),('early',dict(groups=(0,1))),('early_circle',dict(groups=(0,1),circular=True)),('SAP',{}),('no_prior',dict(prior=None))]+[('k'+str(k),dict(fixed=k)) for k in [.4,.5,.6,.7,.85,1,1.2]]:
    u,v,e,l=fit(profiles(rows,1) if name=='SAP' else data,**kw)
    res.append(dict(model=name,radius_ratio=u[0],r1_over_a=u[1],surface_brightness_ratio=u[2],inclination_deg=np.degrees(np.arccos(u[3])),e_cos_w=u[4],e_sin_w=u[5],eccentricity=np.hypot(*u[4:6]),dt_h=u[6],cost=l,last_season_sum_sq=sum(e[-64:]**2)))
save('model_comparison.csv',res)
print(res[0])
n,lag,s=timing(rows,b)
u=(n-n.min())/np.ptp(n)
print('trim',np.polyfit(u[abs(lag)<53],lag[abs(lag)<53],2)[0]/4)
a,bb,y,visit,dist=ir()
trials=control(a,bb,y,visit)
np.savetxt(out/'ir_controls.csv',trials,delimiter=',',header='primary_mag,secondary_mag,joint_mag',comments='')
