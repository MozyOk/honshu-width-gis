#!/usr/bin/python3
"""Honshu width: GSI Global Map Japan prefecture polygons, mainland-only, AEQD."""
from osgeo import ogr
import json,gzip,argparse
import numpy as np
from scipy.ndimage import distance_transform_edt,gaussian_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from matplotlib.path import Path
from pyproj import CRS,Transformer,Geod
from scipy.integrate import trapezoid
from scipy.optimize import minimize
import csv
from pathlib import Path as FP
ROOT=FP(__file__).resolve().parent.parent
crs=CRS.from_proj4('+proj=aeqd +lat_0=37 +lon_0=136.5 +datum=WGS84 +units=m +no_defs')
fw=Transformer.from_crs(4326,crs,always_xy=True); inv=Transformer.from_crs(crs,4326,always_xy=True); geod=Geod(ellps='WGS84')
m=ogr.Geometry(ogr.wkbMultiPolygon)
with gzip.open(ROOT/'data/prefectures.geojson.gz','rt',encoding='utf-8') as f:
 features=json.load(f)['features']
for j in features:
 g=ogr.CreateGeometryFromJson(json.dumps(j['geometry'])).MakeValid()
 for k in ([g] if g.GetGeometryName()=='POLYGON' else g):
  if k.GetGeometryName()=='POLYGON':m.AddGeometry(k)
u=m.UnionCascaded()
if u.GetGeometryName()=='MULTIPOLYGON':u=max(u,key=lambda g:g.GetArea())
ring=np.array(u.GetGeometryRef(0).GetPoints())[:,:2]; xy=np.array(fw.transform(*ring.T)).T/1000
poly=Path(xy)
# output coastline, holes ignored for maritime width
json.dump({'type':'Feature','properties':{'source':'https://github.com/amay077/JapanPrefGeoJson','original':'GSI Global Map Japan','method':'largest prefecture components dissolved, exterior ring only'},'geometry':{'type':'Polygon','coordinates':[ring.tolist()]}},open(ROOT/'data/honshu_coast.geojson','w'))
print('geodesic area km2',abs(geod.polygon_area_perimeter(*ring.T)[0])/1e6)
def calculate(step=1.0,smooth=15.0):
 xx=np.arange(np.floor(xy[:,0].min())-5,np.ceil(xy[:,0].max())+6,step)
 yy=np.arange(np.floor(xy[:,1].min())-5,np.ceil(xy[:,1].max())+6,step)
 # raster by scanline, exact ring intersection
 mask=np.zeros((len(yy),len(xx)),bool)
 a=xy[:-1]; b=xy[1:]
 for i,y in enumerate(yy):
  idx=(a[:,1]>y)!=(b[:,1]>y)
  xs=np.sort(a[idx,0]+(y-a[idx,1])*(b[idx,0]-a[idx,0])/(b[idx,1]-a[idx,1]))
  mask[i]=(np.searchsorted(xs,xx,side='right')%2)==1
 dt=distance_transform_edt(mask)*step
 # most interior shortest weighted path, endpoints set explicitly
 ids=np.full(mask.shape,-1,dtype=np.int32); ids[mask]=np.arange(mask.sum())
 rr,cc=np.where(mask); pt=np.array([xx[cc],yy[rr]]).T
 def node(lon,lat):
  p=np.array(fw.transform(lon,lat))/1000
  return int(np.argmin(np.sum((pt-p)**2,axis=1)))
 start=node(130.96,34.04); end=node(140.75,40.77)
 cost=1/(dt+8)**1.4
 edges=[]; targets=[]; weights=[]
 for dr,dc in [(0,1),(1,0),(1,1),(1,-1)]:
  ar=rr+dr; ac=cc+dc; ok=(ar>=0)&(ar<len(yy))&(ac>=0)&(ac<len(xx))
  p=np.where(ok)[0]; p=p[mask[ar[p],ac[p]]]
  t=ids[ar[p],ac[p]]
  w=step*np.hypot(dr,dc)*(cost[rr[p],cc[p]]+cost[ar[p],ac[p]])/2
  edges.extend([p,t]);targets.extend([t,p]);weights.extend([w,w])
 graph=coo_matrix((np.concatenate(weights),(np.concatenate(edges),np.concatenate(targets))),shape=(len(pt),len(pt))).tocsr()
 dist,prev=dijkstra(graph,indices=start,return_predecessors=True)
 assert np.isfinite(dist[end])
 path=[end]
 while path[-1]!=start:path.append(prev[path[-1]])
 raw=pt[path[::-1]]
 arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(raw,axis=0),axis=1))]
 ss=np.linspace(0,arc[-1],int(arc[-1])+1)
 p=np.column_stack([np.interp(ss,arc,raw[:,j]) for j in range(2)])
 p=np.column_stack([gaussian_filter1d(p[:,j],smooth,mode='nearest') for j in range(2)])
 # reparametrise smoothed path at ~1 km
 s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
 s2=np.linspace(0,s[-1],int(s[-1])+1)
 p=np.column_stack([np.interp(s2,s,p[:,j]) for j in range(2)])
 d=np.gradient(p,axis=0);d/=np.linalg.norm(d,axis=1)[:,None];n=np.column_stack([-d[:,1],d[:,0]])
 seg=b-a
 def cross(x,y):return x[...,0]*y[...,1]-x[...,1]*y[...,0]
 left=[];right=[];rad=[]
 for q,v in zip(p,n):
  den=cross(v,seg); ok=np.abs(den)>1e-12
  u=cross(a[ok]-q,v)/den[ok]; t=cross(a[ok]-q,seg[ok])/den[ok]
  tt=t[(u>=-1e-9)&(u<=1+1e-9)]; neg=tt[tt<0];pos=tt[tt>0]
  assert len(neg) and len(pos) and poly.contains_point(q)
  left.append(q+v*pos.min());right.append(q+v*neg.max())
  f=np.clip(np.sum((q-a)*seg,axis=1)/np.maximum(np.sum(seg*seg,axis=1),1e-15),0,1)
  rad.append(np.linalg.norm(q-a-f[:,None]*seg,axis=1).min())
 left=np.array(left);right=np.array(right)
 lon,lat=inv.transform(*(p*1000).T); llon,llat=inv.transform(*(left*1000).T); rlon,rlat=inv.transform(*(right*1000).T)
 _,_,w=geod.inv(llon,llat,rlon,rlat); _,_,wl=geod.inv(lon,lat,llon,llat); _,_,wr=geod.inv(lon,lat,rlon,rlat)
 w=w/1000;wl=wl/1000;wr=wr/1000
 s=np.r_[0,np.cumsum(geod.inv(lon[:-1],lat[:-1],lon[1:],lat[1:])[2]/1000)]
 return dict(p=p,left=left,right=right,s=s,w=w,wl=wl,wr=wr,rad=np.array(rad),lon=lon,lat=lat,llon=llon,llat=llat,rlon=rlon,rlat=rlat,dt=dt,xx=xx,yy=yy)
def max_inscribed_circle(v):
 # Approximate global search by distance transform, then refine the grid peak.
 a,b=xy[:-1],xy[1:]; seg=b-a; denom=np.maximum(np.sum(seg*seg,axis=1),1e-15)
 def radius(q):
  f=np.clip(np.sum((q-a)*seg,axis=1)/denom,0,1)
  return float(np.min(np.linalg.norm(q-a-f[:,None]*seg,axis=1)))
 i,j=np.unravel_index(v['dt'].argmax(),v['dt'].shape)
 q0=np.array([v['xx'][j],v['yy'][i]])
 res=minimize(lambda q:-radius(q),q0,method='Nelder-Mead',options={'xatol':1e-6,'fatol':1e-9})
 lon,lat=inv.transform(*(res.x*1000))
 return {'radius_km_projected':radius(res.x),'lon':float(lon),'lat':float(lat),'converged':bool(res.success)}
if __name__=='__main__':
 parser=argparse.ArgumentParser()
 parser.add_argument('--sensitivity',action='store_true',help='repeat for tested grid/smoothing values')
 args=parser.parse_args()
 v=calculate(1,15)
 for key in ['w','rad']:
  for subset in [np.arange(len(v['s'])),np.where((v['s']>=20)&(v['s']<=v['s'][-1]-20))[0]]:
   for f in [np.argmin,np.argmax]:
    i=subset[f(v[key][subset])]
    print(key,i, {k:round(float(v[k][i]),4) for k in ['s','w','rad','lon','lat','llon','llat','rlon','rlat']})
 print('length',v['s'][-1], 'area profile',trapezoid(v['w'],v['s']))
 circle=max_inscribed_circle(v)
 print('maximum inscribed circle (approx.)',circle)
 np.savez(ROOT/'calc.npz',**v,xy=xy,circle=np.array([circle['lon'],circle['lat'],circle['radius_km_projected']]))
 if args.sensitivity:
  for step,smooth in [(2,15),(1,10),(1,20)]:
   q=calculate(step,smooth); inside=(q['s']>=20)&(q['s']<=q['s'][-1]-20)
   print('sensitivity',step,smooth,float(q['w'].max()),float(q['w'][inside].min()))
