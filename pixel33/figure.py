from pathlib import Path
import csv,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from fetch import out
def read(name):return list(csv.DictReader(open(out/(name+'.csv'))))
kr=FontProperties(family='DejaVu Sans')
colors=['#136f79','#c85829']
fig=plt.figure(figsize=(10,7.5))
gs=fig.add_gridspec(2,2,height_ratios=[1,1.28],hspace=.56,wspace=.25,left=.17,right=.90,top=.87,bottom=.09)
fig.text(.055,.953,'TIC 300013485   /   Secondary dips in 33 sectors',fontproperties=kr,fontsize=19,color='#183650')
def style(ax,title):
 ax.set_title(title,fontproperties=kr,fontsize=13,loc='left',pad=12,color='#183650')
 ax.spines[['top','right','left']].set_visible(False)
 ax.tick_params(length=0,pad=7,colors='#183650')
 ax.spines['bottom'].set_color('#9eafb5')
for i,key in enumerate(['sap','fit55']):
 ax=fig.add_subplot(gs[0,i])
 style(ax,['TESS aperture','Three-source fit'][i]+'  (electrons/s)')
 ax.axhline(0,color='#cad1d4')
 for color,group,label in zip(colors,['early','late'],['2018–21','2024–25']):
  rows=[r for r in read('profiles') if r['kind']=='sec' and r['group']==group]
  ax.plot([float(r['hour']) for r in rows],[float(r[key]) for r in rows],color=color,label=label,marker='o',ms=4)
 ax.set_xlabel('Hours from secondary center',fontproperties=kr)
 if i==0:ax.legend(frameon=False,fontsize=9)
ax=fig.add_subplot(gs[1,:])
style(ax,'Secondary / primary ratio change with 95% bootstrap intervals')
ax.axvline(0,color='#8598a6')
metrics={r['key']:r for r in read('summary')}
labels=['SAP','3×3','5×5','PSF 0.45','PSF 0.55','PSF 0.65','Template']
for i,key in enumerate(['ratio_sap','ratio_box3','ratio_box5','ratio_fit45','ratio_fit55','ratio_fit65','sec_template']):
 r=metrics[key]
 lo,hi,val=[float(r[k]) for k in ['low','high','change']]
 col=colors[int(i==0)]
 ax.hlines(6-i,lo,hi,color=col,lw=2)
 ax.scatter(val,6-i,c=col,s=45)
 ax.text(1.02,6-i,f'{val:+.3f}',va='center',transform=ax.get_yaxis_transform(),color=col)
ax.set_yticks(range(7),labels[::-1],fontproperties=kr)
ax.set_ylim(-.55,6.55)
fig.savefig(out/'comparison.png',dpi=150,metadata={'Software':None})
