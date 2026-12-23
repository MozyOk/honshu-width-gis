from pathlib import Path
import csv,json,gzip,numpy as np
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA
from sklearn.manifold import MDS
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent
rows=list(csv.reader(open(R/'width.csv')))[1:]
A=np.array([r[2:] for r in rows],float)
X=A[:,3:9];P=A[:,9:];Q=P[:,5:96]
ids=[r[0] for r in rows];names=[r[1] for r in rows]
ref=list(csv.DictReader(open(R.parent/'data/global_island_metrics.csv')))
ix=[ids.index(r['id']) for r in ref]
print(len(ix),sum(A[:,0]>=20))
S=np.clip((X-np.median(X[ix],0))/np.maximum(np.percentile(X[ix],75,axis=0)-np.percentile(X[ix],25,axis=0),1e-8),-4,4)
def scale(d):
 v=d[np.ix_(ix,ix)];return d/np.median(v[np.triu_indices(len(ix),1)])
D=.6*scale(np.minimum(cdist(Q,Q),cdist(Q,Q[:,::-1])))+.4*scale(cdist(S,S))
np.fill_diagonal(D,0)
# Classical scaling on 113 landmarks, extension by inner products.
B=D[np.ix_(ix,ix)]**2;H=np.eye(len(ix))-1/len(ix)
v,U=np.linalg.eigh(-.5*H@B@H)
Z=-.5*(D[:,ix]**2-B.mean(0))@H@U[:,::-1][:,:2]/np.sqrt(v[::-1][:2])
with open(R/'space.csv','w') as f:
 w=csv.writer(f);w.writerow(['id','name','vertices','PCo1','PCo2','nearest_id','distance'])
 for i in range(len(rows)):
  j=np.argsort(D[i])[1];w.writerow([ids[i],names[i],int(A[i,0]),*Z[i],ids[j],D[i,j]])
for n in ['Taiwan','Madagascar','Honshu','Hokkaido','Kyushu','Shikoku']:
 i=names.index(n)
 for pool in [ix,np.where(A[:,0]>=20)[0],range(len(rows))]:
  j=min((j for j in pool if j!=i),key=lambda j:D[i,j]);print(n,len(pool),names[j],round(D[i,j],3),A[j,0])
# Fit log widths on the original high-resolution profiles.
import collections
profiles=collections.defaultdict(list)
for r in csv.DictReader(open(R.parent/'data/global_profiles.csv')):profiles[r['id']].append(float(r['width_over_mean']))
W=np.array(list(profiles.values()))
m=PCA(12,svd_solver='full').fit(np.log(W+.01))
rng=np.random.default_rng(20261224)
samples=np.exp(m.inverse_transform(rng.normal(size=(6,12))*np.sqrt(m.explained_variance_)))
samples/=samples.mean(1,keepdims=True)
print('variance',m.explained_variance_ratio_.sum())
fig,axes=plt.subplots(3,2,figsize=(10,6))
features=[]
for i,(a,y) in enumerate(zip(axes.flat,samples)):
 x=np.linspace(0,1,101);y=y*.09;y[[0,-1]]=0
 ring=np.vstack([np.c_[x,y],np.c_[x[-2::-1],-y[-2::-1]]])
 features.append(dict(id=i+1,xy=ring.tolist()))
 a.fill(*ring.T,color='#26766d');a.set(xlim=(-.02,1.02),ylim=(-.26,.26));a.axis('off');a.set_aspect('equal');a.text(0,.19,'S%02d'%(i+1))
fig.suptitle('Synthetic width profiles  /  113 training islands',fontsize=17)
fig.text(.08,.03,'Symmetric silhouettes on a straight axis. No terrain or physical coastline model.',fontsize=10)
fig.savefig(R/'synthetic.png',dpi=140)
(R/'synthetic.json').write_text(json.dumps(features))
fig,a=plt.subplots(figsize=(10,7));sel=A[:,0]>=20
for mask,c,label in [(~sel,'#bbbec3','<20 vertices'),(sel,'#17796f','20+ vertices')]:
 a.scatter(*Z[mask].T,s=12,color=c,alpha=.6,label=f'{label}   ({mask.sum()})')
for n in ['Honshu','Taiwan','Hokkaido','Madagascar','Sulawesi']:
 x,y=Z[names.index(n)];a.scatter(x,y,c='#943c12',s=22);a.annotate(n,(x,y),xytext=(6,5 if n!='Madagascar' else -14),textcoords='offset points')
a.set(xlabel='Landmark PCoA 1',ylabel='Landmark PCoA 2',title='Island shape space   /   1,401 outlines, 113 landmarks');a.legend();fig.savefig(R/'space.png',dpi=150)
(R/'width.csv.gz').write_bytes(gzip.compress((R/'width.csv').read_bytes(),mtime=0))
