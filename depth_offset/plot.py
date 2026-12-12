from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','axes.unicode_minus':False,'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#19344d'})
r=records('sectors.csv')
s=col(r,'sector');x=col(r,'sec_pdc')
fig,axs=plt.subplots(1,2,figsize=(10,4.7))
fig.subplots_adjust(left=.09,right=.97,bottom=.24,top=.77,wspace=.24)
fig.text(.075,.9,'TIC 300013485    |    Secondary depth and position relative to primary',fontsize=17)
for a,k,title in zip(axs,['aligned_e','aligned_dist'],['East offset (arcsec)','Separation (arcsec)']):
 y=col(r,k)
 a.grid(alpha=.18);a.set_axisbelow(True)
 a.axhline(0,color='#8998a5',lw=.9)
 for i,(label,color) in enumerate(zip(['S1–13','S27–39','S87–96'],['#3265ad','#009681','#db6928'])):
  b=np.searchsorted([13,39],s)==i
  a.scatter(x[b],y[b],s=54,c=color,label=label,edgecolors='white',lw=.8)
 a.set_title(title+'    Spearman ρ = %.3f'%rho(x,y),loc='left')
 a.set_xlabel('Secondary depth (%)')
 a.set_xticks(np.arange(-.05,.251,.05))
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,.008))
fig.savefig(here/'depth_offset.png',dpi=180,metadata={'Software':None})
