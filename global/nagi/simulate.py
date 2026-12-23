import numpy as np,csv,heapq
from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt
from skimage.graph import route_through_array
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial.distance import cdist
rng=np.random.default_rng(2026)
data=list(csv.DictReader(open('../data/global_profiles.csv')))
a,b=[np.array([float(r['width_over_mean']) for r in data if r['name']==n]) for n in ['Taiwan','Madagascar']]
if np.linalg.norm(a-b)>np.linalg.norm(a-b[::-1]):b=b[::-1]
p=(a+b)/2
L=round(np.sqrt(80000/np.mean([.238765428,.240501249])))
y,x=np.mgrid[-10:L+11,-160:161];t=y/L
w=np.interp(t,np.linspace(0,1,101),p);w[(t<=0)|(t>=1)]=0
w*=80000/w[:,0].sum()
c=25*np.sin(4*t-2)+8*np.sin(12*t)+gf(rng.normal(size=(len(y),1)),2)*6
v=np.abs(x-c)/np.maximum(w,.001);land=np.zeros(v.size,bool);land[np.argsort(v.ravel())[:80000]]=1;land=land.reshape(x.shape)
def noise(s):
 n=gf(rng.normal(size=x.shape),s);return n/n.std()
d=edt(land)
r=x-c-.14*w-7*np.sin(y/32)-noise(14)*4
uplift=np.exp(-(r/26)**2)*(.77+.23*np.sin(y/57))+0.28*np.exp(-((r+41)/14)**2)
z=np.maximum(3,20+8*d+2600*uplift+noise(15)*170+noise(5)*110+noise(1)*38)*np.minimum(d/22,1)**1.3
# Priority flood, each cell drains to an earlier visited cell
q=[(0,i,j) for i,j in zip(*np.where(~land & (edt(~land)<=1.5)))];heapq.heapify(q)
seen=~land;order=[];acc=land.astype(float)*(1+.32*np.tanh(r/15))
while q:
 h,i,j=heapq.heappop(q)
 for u in range(i-1,i+2):
  for v in range(j-1,j+2):
   if seen[u,v]:continue
   seen[u,v]=1;heapq.heappush(q,(max(h+.01,z[u,v]),u,v));order.append((u,v,i,j))
assert len(order)==80000
for u,v,i,j in order[::-1]:acc[i,j]+=acc[u,v]
river=acc>110
slope=np.hypot(*np.gradient(z))
score=2*np.exp(-z/180)+np.exp(-slope/16)+2*np.exp(-edt(~river)/4)+1.2*np.exp(-d/6)+noise(6)*.22
score[~land | river | (d<2)]=-100
score+=.9*np.exp(-((d-14)/7)**2)
cities=[]
for lo,hi in zip([0,.14,.29,.44,.59,.74,.88],[.14,.29,.44,.59,.74,.88,1]):
 mask=(t>=lo)&(t<hi)&(r<0)&(t<.09 if lo==0 else t>.93 if lo==.88 else True)
 if cities:mask &= y>cities[-1][0]+48-10
 cities.append(np.unravel_index(np.argmax(np.where(mask,score,-200)),x.shape))
for i in range(6):
 dist=edt(~np.isin(np.arange(x.size).reshape(x.shape),np.ravel_multi_index(np.array(cities).T,x.shape)))
 cities.append(np.unravel_index(np.argmax(np.where(dist>58,score,-200)),x.shape))
cost=np.where(land,1+slope/35+z/850+.8*river,np.inf)
links=list(zip(range(6),range(1,7)))
links += [(0,10),(10,7),(7,12),(12,9),(9,8),(8,6),(11,5)]
paths=[]
for i,j in links:
 path,_=route_through_array(cost,cities[i],cities[j]);paths.append(np.array(path))
names='汐待 椰子浦 糸瀬 白江 榕原 雨津 北灯 東岬 澄川 水尾 青浜 風見 石庭'.split()
def length(P):return np.linalg.norm(np.diff(P,axis=0),axis=1).sum()
peak=np.unravel_index(z.argmax(),z.shape)
print(L,peak,z.max(),w.max(),np.linalg.norm(a-b),np.linalg.norm(a-b[::-1]))
for n,pt in zip(names,cities):print(n,tuple(map(int,pt)),round(z[pt]),round(d[pt]),round(acc[pt]))
for k,P in enumerate(paths):
 J=tuple(P.T);print(links[k],round(length(P),2),round(z[J].max()),'near sea',sum(d[J]<=3),'river',[(j,round(acc[tuple(P[j])])) for j in np.where(river[J])[0][:12]])
import matplotlib.pyplot as plt,matplotlib.patheffects as pe
from matplotlib.colors import LightSource,LinearSegmentedColormap
from matplotlib.collections import LineCollection
plt.rcParams['font.family']='Noto Sans CJK JP'
sea='#d6e8ea';ink='#173943';red='#b23324'
cm=LinearSegmentedColormap.from_list('land',[(0,'#f4ebc1'),(.05,'#bdd3a0'),(.22,'#589978'),(.46,'#387663'),(.7,'#ab9371'),(1,'#fff6e9')])
rgb=LightSource(azdeg=310,altdeg=42).shade(z,cm,vert_exag=.004,blend_mode='soft',dy=-1)
rgb[~land]=[.84,.91,.92,1]
def draw(ax,stage):
 ax.imshow(rgb,origin='lower');ax.axis('off')
 if stage>=1:
  seg=[[(j,u),(v,i)] for u,j,i,v in order if river[u,j]]
  ax.add_collection(LineCollection(seg,colors='#227fa9',linewidths=[.35+.38*np.log10(acc[u,j]/110) for u,j,i,v in order if river[u,j]]))
 if stage>=3:
  for k,P in reversed(list(enumerate(paths))):
   ax.plot(P[:,1],P[:,0],color=red if k<6 else ink,lw=2 if k<6 else 1.2,path_effects=[pe.withStroke(linewidth=3.5,foreground='white')])
 if stage>=2:
  for k,(i,j) in enumerate(cities):
   ax.scatter(j,i,s=32 if k<7 else 18,ec=ink,fc='white',zorder=5)
def label(ax,j,i,s,sz=11,ha='center',col=ink):
 ax.text(j,i,s,ha=ha,va='center',fontsize=sz,color=col,weight='bold',path_effects=[pe.withStroke(linewidth=3,foreground='#f8f7ec')])
fig,ax=plt.subplots(figsize=(8,13),facecolor='#faf7ef')
fig.subplots_adjust(top=.91,bottom=.075,left=.03,right=.97);draw(ax,3)
for k,(i,j) in enumerate(cities):
 west=k<=6 or k==11
 label(ax,j+(-8 if west else 8),i,names[k],12 if k<7 else 10,'right' if west else 'left',red if k<7 else ink)
label(ax,204,458,'天窓岳  3,694 m',10);ax.scatter(204,443,marker='^',c=ink,s=32)
for i,s in enumerate('雨背山脈'):label(ax,183,360-23*i,s,12)
P=paths[3];print('cross',P[71],length(P[:72]));label(ax,P[71,1]+26,P[71,0]-5,'白布川',10)
ax.plot([22,72],[26,26],lw=2,c=ink);label(ax,47,38,'50 km',9)
label(ax,30,553,'↑ 北',12)
fig.text(.5,.948,'凪代島　｜　地形と鉄道',ha='center',fontsize=22,color=ink,weight='bold')
fig.text(.5,.919,'N A G I S H I R O     /     2 0 2 6      •      架空地理図     80,000 km²',ha='center',fontsize=10,color=ink)
fig.text(.5,.045,'赤　特急〈白布〉の経路　　　黒　その他の鉄道　　　青　河川',ha='center',fontsize=11,color=ink)
fig.savefig('Nagishiro.png',dpi=160)
fig,axes=plt.subplots(1,4,figsize=(15,8),facecolor='#faf7ef')
for k,ax in enumerate(axes):
 draw(ax,k);ax.set_title(['隆起と起伏','降水と流路','集落の立地','鉄道の敷設'][k],color=ink,fontsize=16)
fig.tight_layout();fig.savefig('Formation.png',dpi=110)
with open('Express.csv','w') as f:
 writer=csv.writer(f);writer.writerow(['station','km','arrival','departure'])
 km=0;time=428
 def fmt(n):return '%02d:%02d'%divmod(n,60)
 for i,name in enumerate(names[:7]):
  if i:
   l=length(paths[i-1]);km+=l;time+=round(l*60/93)
  arr=fmt(time) if i else '-'
  if i and i<6:time+=5 if i==3 else 2
  writer.writerow([name,round(km,1),arr,fmt(time) if i<6 else '-'])
print('land',land.sum(),'range',np.where(land)[0].ptp() if hasattr(np.array([]),'ptp') else np.ptp(np.where(land)[0]))
