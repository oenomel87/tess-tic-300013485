from neighbor485 import *
grids=extract()
a=read(300013489)
fig,axes=plt.subplots(2,2,figsize=(10,7.6),layout='constrained',gridspec_kw={'height_ratios':[.88,1]})
rows=[]
for col,ph in enumerate(phases):
    ax=axes[0,col]
    for (low,hi,color) in [(0,13,'#44669c'),(13,39,'#008573'),(39,96,'#c46d29')]:
        t,y,v=series(a,hi,low)
        x=((t-T-ph*P+P/2)%P-P/2)*24
        bx=np.arange(-4.875,5,.25)
        avg=[np.mean(y[abs(x-x0)<.125]) for x0 in bx]
        ax.plot(bx,avg,color=color,label=f'S{min(s for s in a if s>low)}–{hi}',lw=1.6)
        for j,depth1 in depth(t,y,P,D,T+ph*P):
            rows.append(dict(phase=ph,cycle=int(j),btjd=T+(ph+j)*P,pdc_pct=depth1))
    ax.set_title(('Primary' if col==0 else 'Secondary')+f'   /   phase {ph:.3f}')
    ax.set_xlabel('Hours from expected center')
    ax.set_ylabel('Blended change (%)')
    ax.axhline(0,lw=.7,color='gray');ax.spines[['top','right']].set_visible(False)
    if not col:ax.legend(fontsize=8)
    ax=axes[1,col]
    # Common east/north grid using bilinear interpolation of each difference image.
    g=np.arange(-55,56,1.)
    x,y=np.meshgrid(g,g)
    stack=[]
    for s,q,j,offsets,img in grids:
        if ph!=q:continue
        m=np.stack((offsets[0,1]-offsets[0,0],offsets[1,0]-offsets[0,0]))
        u,v=np.moveaxis((np.stack([x,y],axis=-1)-offsets[0,0])@np.linalg.inv(m),-1,0)
        i,k=np.floor(u).astype(int),np.floor(v).astype(int)
        o=(i>=0)&(k>=0)&(i+1<img.shape[1])&(k+1<img.shape[0])
        i[~o]=k[~o]=0
        f=np.zeros_like(x)
        for dx in [0,1]:
            for dy in [0,1]:
                f+=img[k+dy,i+dx]*(1-abs(u-i-dx))*(1-abs(v-k-dy))
        f[~o]=np.nan
        stack.append(f)
    image=np.nanmean(stack,axis=0)
    h,w=np.unravel_index(np.nanargmax(image),image.shape)
    print('peak E,N',ph,g[w],g[h])
    ax.imshow(image,extent=(-55.5,55.5,-55.5,55.5),origin='lower',cmap='viridis')
    ax.scatter(0,0,s=180,facecolor='none',edgecolor='white',linewidth=2,label='TIC 300013485')
    ax.scatter(-17.35,-14.35,marker='+',c='#ff8565',s=165,lw=2,label='TIC 300013489')
    ax.set(xlabel='East (arcsec)',ylabel='North (arcsec)',title=f'{len(stack)} difference images')
    if not col:ax.legend(fontsize=8,facecolor='#19233a',labelcolor='white',loc='upper left')
save('events.csv',rows)
fig.suptitle('TIC 300013485    /    5.21453 days    •    separate scales',fontsize=15)
fig.savefig(out/'signal.png',dpi=160)
