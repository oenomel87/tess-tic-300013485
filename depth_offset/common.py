"""Shared functions for the depth and position comparison."""
from pathlib import Path
import sys, csv
root=Path(__file__).resolve().parents[1]
here=root/'output/depth_offset'
here.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(root/'injection'))
from inject import data,fits,np,position,WCS,response,map_coordinates,erf,trial,P,T,obs,phases
grid=np.arange(-16,17,dtype=float)
xy=np.stack(np.meshgrid(grid,grid),axis=-1).reshape(-1,2)
methods=['aligned','catalog','gaussian']
def locate(a):
 i=a.argmax(axis=1)
 pos=xy[i].copy()
 for dim,k in enumerate([1,len(grid)]):
  ix=np.arange(len(a))
  center=a[ix,i]
  l=a[ix,(i-k)%len(xy)];r=a[ix,(i+k)%len(xy)]
  den=2*center-l-r
  pos[:,dim]+=np.where((abs(pos[:,dim])<16)&(den>0),np.clip(.5*(r-l)/np.maximum(den,1e-15),-.5,.5),0)
 return pos
def norm(x):return np.linalg.norm(x,axis=-1)
from scipy.stats import rankdata
def records(name):
 return list(csv.DictReader(open(here/name)))
def write(name,rows):
 with open(here/name,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n");w.writeheader();w.writerows(rows)
def col(a,k):return np.array([float(r[k]) for r in a])
def corr(x,y):
 a=x-x.mean(-1,keepdims=True);b=y-y.mean(-1,keepdims=True)
 return np.sum(a*b,axis=-1)/np.sqrt(np.sum(a*a,axis=-1)*np.sum(b*b,axis=-1))
def rho(x,y):return corr(rankdata(x,axis=-1),rankdata(y,axis=-1))
