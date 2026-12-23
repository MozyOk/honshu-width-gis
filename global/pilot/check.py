from pathlib import Path
import sys,json,gzip,csv,numpy as np
from shapely.geometry import shape,Point
sys.path.insert(0,str(Path('../src').resolve()))
from analyze import robust_calc
f=next(f for f in json.load(gzip.open('all.gz'))['features'] if f['properties']['fid']==577)
pt=Point(131+29/60+36/3600,-7-30/60-28/3600)
print(shape(f['geometry']).contains(pt))
ring10=np.array(json.load(open('yamdena.json')))
print(len(ring10))
import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(9,4))
for label,ring,props in [('Yamdena 1:10M',ring10,f['properties']),('Yamdena 1:50M',np.array(f['geometry']['coordinates'][0]),f['properties'])]+[(a['properties']['name'],np.array(a['geometry']['coordinates'][0]),a['properties']) for a in json.load(gzip.open('../data/sensitivity_10m_coasts.geojson.gz'))['features'] if a['properties']['name'] in ['Taiwan','Madagascar']]:
 m,w,*_=robust_calc(ring,props,350)
 if label.startswith('Yamdena 1:10'):
  ref=w
 if np.linalg.norm(w[::-1]-ref)<np.linalg.norm(w-ref):w=w[::-1]
 print(label,np.mean((ref[5:96]-w[5:96])**2)**.5)
 ax.plot(w,label=label,linewidth=2)
ax.legend();ax.set(xlabel='Relative position (%)',ylabel='Width / mean width',title='Width profiles at D/350   |   1:10M unless specified');fig.tight_layout();fig.savefig('profiles.png',dpi=150)
