#!/usr/bin/env python3
"""Cross-island width study. Adapted from the original honshu src/analyze.py.
Run from any directory; all primary inputs are included in data/island_coasts.geojson.
"""
from pathlib import Path
import argparse, csv, json, gzip
import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.integrate import trapezoid, cumulative_trapezoid
from matplotlib.path import Path as MplPath
from pyproj import CRS, Transformer, Geod

ROOT = Path(__file__).resolve().parents[1]
G = Geod(ellps='WGS84')
# Coordinates (longitude, latitude) are geographic seeds, snapped to land grid.
# Orientation: southwest/south toward northeast/north.
ISLANDS = {
    'honshu':   dict(label='本州',   start=(130.96,34.04), end=(140.75,40.77), projection=(136.5,37), names=('下関','青森')),
    'hokkaido': dict(label='北海道', start=(140.20,41.40), end=(141.93,45.52), projection=(142.8,43.5), names=('白神岬付近','宗谷岬付近')),
    'kyushu':   dict(label='九州',   start=(130.66,31.00), end=(130.95,33.96), projection=(130.8,32.5), names=('佐多岬付近','門司付近')),
    'shikoku':  dict(label='四国',   start=(133.02,32.72), end=(134.64,34.24), projection=(133.4,33.6), names=('足摺岬付近','鳴門付近')),
    'taiwan':   dict(label='台湾',   start=(120.85,21.90), end=(121.54,25.29), projection=(121.0,23.6), names=('鵝鑾鼻付近','富貴角付近')),
}
ALTERNATIVES = {
    'hokkaido': dict(end=(145.40,43.28), name='根室半島基部付近'),
    'kyushu': dict(start=(130.59,31.17), name='長崎鼻付近'),
    'shikoku': dict(end=(134.75,33.83), name='蒲生田岬付近'),
}
FIELDS = ['island','source','distance_km','position_pct','center_lat','center_lon','left_lat','left_lon','right_lat','right_lon','left_km','right_km','width_km','width_over_mean','width_over_length_pct','width_over_max_pct','cumulative_width_share_pct','clearance_radius_km_projected']

def calculate(ring, cfg, step=1., smooth=15.):
    crs=CRS.from_proj4(f"+proj=aeqd +lat_0={cfg['projection'][1]} +lon_0={cfg['projection'][0]} +datum=WGS84 +units=m +no_defs")
    fw=Transformer.from_crs(4326,crs,always_xy=True)
    inv=Transformer.from_crs(crs,4326,always_xy=True)
    xy=np.array(fw.transform(*ring.T)).T/1000
    poly=MplPath(xy)
    xx=np.arange(np.floor(xy[:,0].min())-5,np.ceil(xy[:,0].max())+6,step)
    yy=np.arange(np.floor(xy[:,1].min())-5,np.ceil(xy[:,1].max())+6,step)
    a,b=xy[:-1],xy[1:]
    mask=np.zeros((len(yy),len(xx)),bool)
    for i,y in enumerate(yy):
        idx=(a[:,1]>y)!=(b[:,1]>y)
        xs=np.sort(a[idx,0]+(y-a[idx,1])*(b[idx,0]-a[idx,0])/(b[idx,1]-a[idx,1]))
        mask[i]=(np.searchsorted(xs,xx,side='right')%2)==1
    dt=distance_transform_edt(mask)*step
    ids=np.full(mask.shape,-1,dtype=np.int32); ids[mask]=np.arange(mask.sum())
    rr,cc=np.where(mask); pt=np.array([xx[cc],yy[rr]]).T
    def node(seed):
        q=np.array(fw.transform(*seed))/1000
        return int(np.argmin(np.sum((pt-q)**2,axis=1)))
    start,end=node(cfg['start']),node(cfg['end'])
    cost=1/(dt+8)**1.4
    edges=[];targets=[];weights=[]
    for dr,dc in [(0,1),(1,0),(1,1),(1,-1)]:
        ar=rr+dr;ac=cc+dc;ok=(ar>=0)&(ar<len(yy))&(ac>=0)&(ac<len(xx))
        p=np.where(ok)[0];p=p[mask[ar[p],ac[p]]]
        t=ids[ar[p],ac[p]]
        w=step*np.hypot(dr,dc)*(cost[rr[p],cc[p]]+cost[ar[p],ac[p]])/2
        edges.extend([p,t]);targets.extend([t,p]);weights.extend([w,w])
    graph=coo_matrix((np.concatenate(weights),(np.concatenate(edges),np.concatenate(targets))),shape=(len(pt),len(pt))).tocsr()
    dist,prev=dijkstra(graph,indices=start,return_predecessors=True)
    if not np.isfinite(dist[end]): raise ValueError('Disconnected grid / endpoints')
    path=[end]
    while path[-1]!=start:path.append(prev[path[-1]])
    raw=pt[path[::-1]]
    arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(raw,axis=0),axis=1))]
    ss=np.linspace(0,arc[-1],int(arc[-1])+1)
    p=np.column_stack([np.interp(ss,arc,raw[:,j]) for j in range(2)])
    p=np.column_stack([gaussian_filter1d(p[:,j],smooth,mode='nearest') for j in range(2)])
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
    s2=np.linspace(0,s[-1],int(s[-1])+1)
    p=np.column_stack([np.interp(s2,s,p[:,j]) for j in range(2)])
    d=np.gradient(p,axis=0);d/=np.linalg.norm(d,axis=1)[:,None]
    n=np.column_stack([-d[:,1],d[:,0]])
    seg=b-a
    def cross(x,y):return x[...,0]*y[...,1]-x[...,1]*y[...,0]
    left=[];right=[];rad=[]
    for i,(q,v) in enumerate(zip(p,n)):
        den=cross(v,seg);ok=np.abs(den)>1e-12
        u=cross(a[ok]-q,v)/den[ok];t=cross(a[ok]-q,seg[ok])/den[ok]
        tt=t[(u>=-1e-9)&(u<=1+1e-9)];neg=tt[tt<0];pos=tt[tt>0]
        if not(len(neg) and len(pos) and poly.contains_point(q)):
            raise ValueError(f'Smoothed centerline outside land or no crossing at {i}')
        left.append(q+v*pos.min());right.append(q+v*neg.max())
        f=np.clip(np.sum((q-a)*seg,axis=1)/np.maximum(np.sum(seg*seg,axis=1),1e-15),0,1)
        rad.append(np.linalg.norm(q-a-f[:,None]*seg,axis=1).min())
    left=np.array(left);right=np.array(right)
    lon,lat=inv.transform(*(p*1000).T)
    llon,llat=inv.transform(*(left*1000).T)
    rlon,rlat=inv.transform(*(right*1000).T)
    w=G.inv(llon,llat,rlon,rlat)[2]/1000
    wl=G.inv(lon,lat,llon,llat)[2]/1000;wr=G.inv(lon,lat,rlon,rlat)[2]/1000
    s=np.r_[0,np.cumsum(G.inv(lon[:-1],lat[:-1],lon[1:],lat[1:])[2]/1000)]
    cum=cumulative_trapezoid(w,s,initial=0)
    assert np.all(np.diff(s)>0) and np.all(w>0) and np.isfinite(w).all()
    assert np.max(np.abs(w-wl-wr)) < .1 # km, projection effects expected to be much smaller
    return dict(p=p,left=left,right=right,xy=xy,s=s,w=w,wl=wl,wr=wr,rad=np.array(rad),
                lon=lon,lat=lat,llon=llon,llat=llat,rlon=rlon,rlat=rlat,cum=cum)

def metrics(v,ring):
    s,w=v['s'],v['w'];L=s[-1];total=v['cum'][-1];avg=total/L;u=s/L
    jmax=int(w.argmax());jmin=int(w.argmin())
    idx=np.flatnonzero((u>=.05)&(u<=.95));jtrim=int(idx[np.argmin(w[idx])])
    idx20=np.flatnonzero((s>=20)&(s<=L-20));j20=int(idx20[np.argmin(w[idx20])])
    q=np.r_[.1,u[(u>.1)&(u<.9)],.9]
    z=np.interp(q,u,w);submean=trapezoid(z,q)/.8
    cv80=float(np.sqrt(trapezoid((z-submean)**2,q)/.8)/submean)
    def point(j):
        return dict(width_km=float(w[j]),position_pct=float(u[j]*100),distance_km=float(s[j]),
                    center=[float(v['lon'][j]),float(v['lat'][j])],
                    left=[float(v['llon'][j]),float(v['llat'][j])],right=[float(v['rlon'][j]),float(v['rlat'][j])])
    return dict(length_km=float(L),samples=len(s),land_area_km2=abs(G.polygon_area_perimeter(*ring.T)[0])/1e6,
                mean_width_km=float(avg),width_integral_km2=float(total),
                mean_width_over_length_pct=float(avg/L*100),cv_width=float(np.sqrt(trapezoid((w-avg)**2,s)/L)/avg),
                cv_width_central80=cv80,max_over_mean=float(w[jmax]/avg),
                max=point(jmax),min=point(jmin),min_trim5=point(jtrim),min_trim20km=point(j20))

def records(key,source,v):
    L=v['s'][-1];avg=v['cum'][-1]/L;peak=v['w'].max()
    values=[v['s'],v['s']/L*100,v['lat'],v['lon'],v['llat'],v['llon'],v['rlat'],v['rlon'],
            v['wl'],v['wr'],v['w'],v['w']/avg,v['w']/L*100,v['w']/peak*100,v['cum']/v['cum'][-1]*100,v['rad']]
    for row in zip(*values):yield [key,source]+[round(float(i),6) for i in row]

def feature(key,kind,coords,**props):
    return dict(type='Feature',properties=dict(island=key,kind=kind,**props),geometry=dict(type='LineString',coordinates=coords))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--sensitivity',action='store_true')
    args=parser.parse_args()
    coast=ROOT/'data/island_coasts.geojson'
    fs=json.loads(coast.read_text() if coast.exists() else gzip.decompress(coast.with_suffix('.geojson.gz').read_bytes()))['features']
    rings={(f['properties']['island'],f['properties']['source']):np.asarray(f['geometry']['coordinates'][0]) for f in fs}
    summary={};transects=[];norm=[];sens=[];source_rows=[]
    with (ROOT/'data/island_widths.csv').open('w',newline='') as out:
        writer=csv.writer(out);writer.writerow(FIELDS)
        for key,cfg in ISLANDS.items():
            ring=rings[key,'natural_earth_10m']
            v=calculate(ring,cfg);m=metrics(v,ring);summary[key]=m
            print(key,'primary',m['samples'],round(m['length_km'],2),round(m['max']['width_km'],2),round(m['min_trim5']['width_km'],2),flush=True)
            writer.writerows(records(key,'natural_earth_10m',v))
            transects.append(feature(key,'centerline',np.column_stack([v['lon'],v['lat']]).tolist()))
            for i in range(len(v['s'])):
                transects.append(feature(key,'cross_section',[[float(v['llon'][i]),float(v['llat'][i])],[float(v['rlon'][i]),float(v['rlat'][i])]],
                    position_pct=round(float(v['s'][i]/v['s'][-1]*100),6),width_km=round(float(v['w'][i]),6)))
            for x in np.linspace(0,100,101):
                w,wl,wr,cum=np.array([np.interp(x/100*v['s'][-1],v['s'],v[t]) for t in ('w','wl','wr','cum')])
                norm.append([key,x,w,w/m['mean_width_km'],w/m['length_km']*100,w/m['max']['width_km']*100,wl/m['mean_width_km'],wr/m['mean_width_km'],cum/v['cum'][-1]*100])
            if (key,'gsi_global_map') in rings:
                vv=calculate(rings[key,'gsi_global_map'],cfg);mm=metrics(vv,rings[key,'gsi_global_map']);source_rows.append((key,mm))
                writer.writerows(records(key,'gsi_global_map',vv))
                print(key,'GSI',mm['samples'],round(mm['length_km'],2),round(mm['max']['width_km'],2),flush=True)
            if args.sensitivity:
                cases=[('grid2',cfg,2,15),('smooth10',cfg,1,10),('smooth20',cfg,1,20)]
                if key in ALTERNATIVES: cases.append(('alternate_endpoint',dict(cfg,**{k:v for k,v in ALTERNATIVES[key].items() if k in ('start','end')}),1,15))
                for name,c,step,smooth in cases:
                    try:
                        mm=metrics(calculate(ring,c,step,smooth),ring)
                        sens.append(dict(island=key,case=name,grid_km=step,sigma_samples=smooth,**mm))
                    except ValueError as e:
                        sens.append(dict(island=key,case=name,error=str(e)))
    with (ROOT/'data/island_normalized_101.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['island','position_pct','width_km','width_over_mean','width_over_length_pct','width_over_max_pct','left_over_mean','right_over_mean','cumulative_width_share_pct'])
        wr.writerows([[x[0]]+[round(float(v),6) for v in x[1:]] for x in norm])
    (ROOT/'data/island_summary.json').write_text(json.dumps(dict(primary=summary,source_comparison=dict(source_rows),sensitivity=sens),ensure_ascii=False,indent=2))
    (ROOT/'data/island_transects.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=transects),separators=(',',':')))
if __name__=='__main__':main()
