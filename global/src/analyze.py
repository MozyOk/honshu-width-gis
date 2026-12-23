#!/usr/bin/env python3
"""World island morphometry: diameter-based automated centerlines, distance-weighted
Dijkstra and normal cross-sections, with dimensionless grid & smoothing.
The input is geographic exterior rings (Natural Earth 50m for primary census).
"""
from pathlib import Path
import argparse,csv,gzip,json,math
import numpy as np
from matplotlib.path import Path as MplPath
from pyproj import CRS,Transformer,Geod
from scipy.ndimage import distance_transform_edt,gaussian_filter1d,label
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import ConvexHull,distance
from scipy.integrate import trapezoid,cumulative_trapezoid
from scipy.cluster.hierarchy import linkage,fcluster
ROOT=Path(__file__).resolve().parents[1]
G=Geod(ellps='WGS84')
PROF=np.linspace(0,1,101)
FEATURES=['log_relative_mean_width','width_cv','compactness','solidity','log_tortuosity','lateral_asymmetry']
def projection(ring, props):
    crs=CRS.from_proj4(f"+proj=aeqd +lat_0={props['projection_lat']} +lon_0={props['projection_lon']} +datum=WGS84 +units=m +no_defs")
    return Transformer.from_crs(4326,crs,always_xy=True),Transformer.from_crs(crs,4326,always_xy=True)
def calculate(ring,props,resolution=350,axis='diameter',smooth_fraction=.011,offset_fraction=.006):
    fw,inv=projection(ring,props)
    xy=np.array(fw.transform(*ring.T)).T/1000
    # Outer ring in projected units; exact plane crossing, WGS84 geodesic width.
    a,b=xy[:-1],xy[1:];poly=MplPath(xy)
    hull=ConvexHull(a);h=a[hull.vertices]
    d=distance.squareform(distance.pdist(h));i,j=np.unravel_index(d.argmax(),d.shape);D=float(d[i,j])
    if axis=='diameter':seeds=h[[i,j]]
    elif axis=='pca':
        # Area-weighted axis approximated by uniform raster points (after mask).
        seeds=None
    else:raise ValueError(axis)
    step=D/resolution
    xx=np.arange(np.floor(xy[:,0].min()/step)*step-5*step,np.ceil(xy[:,0].max()/step)*step+6*step,step)
    yy=np.arange(np.floor(xy[:,1].min()/step)*step-5*step,np.ceil(xy[:,1].max()/step)*step+6*step,step)
    mask=np.zeros((len(yy),len(xx)),bool)
    for k,y in enumerate(yy):
        idx=(a[:,1]>y)!=(b[:,1]>y)
        xs=np.sort(a[idx,0]+(y-a[idx,1])*(b[idx,0]-a[idx,0])/(b[idx,1]-a[idx,1]))
        mask[k]=(np.searchsorted(xs,xx,side='right')%2)==1
    dt=distance_transform_edt(mask)*step
    # 8-neighbor land graph, original clearance-weighted cost, now scale-adjusted.
    ids=np.full(mask.shape,-1,dtype=np.int32);ids[mask]=np.arange(mask.sum())
    rr,cc=np.where(mask);pt=np.column_stack([xx[cc],yy[rr]])
    if seeds is None:
        q=pt-pt.mean(0);_,_,vh=np.linalg.svd(q,full_matrices=False);u=vh[0]
        ext=a@u;seeds=a[[int(ext.argmin()),int(ext.argmax())]]
    # Canonical initial order only for deterministic path; clustering is reversal invariant.
    seeds=np.array(sorted(seeds.tolist()))
    def node(q):return int(np.argmin(np.sum((pt-q)**2,axis=1)))
    start,end=node(seeds[0]),node(seeds[1])
    cost=(dt+offset_fraction*D)**(-1.4)
    nei=[];tar=[];wei=[]
    for dr,dc in [(0,1),(1,0),(1,1),(1,-1)]:
        ar=rr+dr;ac=cc+dc;ok=(ar>=0)&(ar<len(yy))&(ac>=0)&(ac<len(xx))
        P=np.flatnonzero(ok);P=P[mask[ar[P],ac[P]]]
        # Unlike original graph, forbid diagonal corner cutting across water.
        if dr and dc:
            P=P[mask[rr[P],ac[P]] & mask[ar[P],cc[P]]]
        T=ids[ar[P],ac[P]]
        w=step*np.hypot(dr,dc)*(cost[rr[P],cc[P]]+cost[ar[P],ac[P]])/2
        nei.extend([P,T]);tar.extend([T,P]);wei.extend([w,w])
    graph=coo_matrix((np.concatenate(wei),(np.concatenate(nei),np.concatenate(tar))),shape=(len(pt),len(pt))).tocsr()
    dist,prev=dijkstra(graph,indices=start,return_predecessors=True)
    if not np.isfinite(dist[end]):raise ValueError('disconnected land raster')
    path=[end]
    while path[-1]!=start:path.append(prev[path[-1]])
    raw=pt[path[::-1]]
    arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(raw,axis=0),axis=1))]
    # Regular sampling before Gaussian smoothing. Relative sigma matches order
    # of original 15 km / 1331 km.
    ss=np.linspace(0,arc[-1],max(3,int(arc[-1]/step)+1))
    q=np.column_stack([np.interp(ss,arc,raw[:,j]) for j in range(2)])
    sigma=smooth_fraction*arc[-1]/(ss[1]-ss[0])
    # Reduce Gaussian scale if smoothing leaves island. Every adjustment recorded.
    accepted=None
    for factor in (1,.5,.25,.125,0):
        p=np.column_stack([gaussian_filter1d(q[:,j],sigma*factor,mode='nearest') for j in range(2)]) if factor else q.copy()
        s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
        s2=np.linspace(0,s[-1],max(3,int(s[-1]/step)+1))
        p=np.column_stack([np.interp(s2,s,p[:,j]) for j in range(2)])
        if poly.contains_points(p).all():
            accepted=(p,factor);break
    if accepted is None:raise ValueError('smoothed path leaves land')
    p,factor=accepted
    tangent=np.gradient(p,axis=0);tangent/=np.linalg.norm(tangent,axis=1)[:,None];normal=np.column_stack([-tangent[:,1],tangent[:,0]])
    seg=b-a
    def cross(x,y):return x[...,0]*y[...,1]-x[...,1]*y[...,0]
    left=[];right=[]
    for q,v in zip(p,normal):
        den=cross(v,seg);ok=np.abs(den)>1e-12
        u=cross(a[ok]-q,v)/den[ok];t=cross(a[ok]-q,seg[ok])/den[ok]
        tt=t[(u>=-1e-9)&(u<=1+1e-9)]
        neg=tt[tt<0];pos=tt[tt>0]
        if not len(neg) or not len(pos):raise ValueError('missing crossing')
        left.append(q+v*pos.min());right.append(q+v*neg.max())
    left,right=np.array(left),np.array(right)
    lon,lat=inv.transform(*(p*1000).T);llon,llat=inv.transform(*(left*1000).T);rlon,rlat=inv.transform(*(right*1000).T)
    s=np.r_[0,np.cumsum(G.inv(lon[:-1],lat[:-1],lon[1:],lat[1:])[2]/1000)]
    w=G.inv(llon,llat,rlon,rlat)[2]/1000
    wl=G.inv(lon,lat,llon,llat)[2]/1000;wr=G.inv(lon,lat,rlon,rlat)[2]/1000
    assert np.all(np.isfinite(w)) and np.all(w>0) and np.all(np.diff(s)>0)
    L=float(s[-1]);mean=float(trapezoid(w,s)/L);cv=float(np.sqrt(trapezoid((w-mean)**2,s)/L)/mean)
    A,per=G.polygon_area_perimeter(*ring.T);A=abs(A)/1e6;per=per/1000
    planar_area=abs(np.sum(cross(a,b))*.5)
    chord=float(G.inv(lon[0],lat[0],lon[-1],lat[-1])[2]/1000)
    asym=float(trapezoid(np.abs(wl-wr),s)/trapezoid(wl+wr,s))
    # Orient for visualization to put the narrower half first; distance is
    # reversal invariant regardless of this arbitrary display convention.
    u=s/L;profile=np.interp(PROF,u,w/mean);leftprof=np.interp(PROF,u,wl/mean);rightprof=np.interp(PROF,u,wr/mean)
    if np.mean(profile[:50])>np.mean(profile[51:]):
        profile=profile[::-1];leftprof,rightprof=rightprof[::-1],leftprof[::-1]
        s=L-s[::-1];w=w[::-1];wl,wr=wr[::-1],wl[::-1]
        lon,lat=lon[::-1],lat[::-1];llon,llat,rlon,rlat=rlon[::-1],rlat[::-1],llon[::-1],llat[::-1]
    cum=cumulative_trapezoid(w,s,initial=0);u=s/L
    idx=np.flatnonzero((u>=.05)&(u<=.95));imax=int(w.argmax());imin=int(idx[w[idx].argmin()])
    metrics=dict(length_km=L,grid_step_km=step,resolution=resolution,smooth_factor=factor,smooth_sigma_km=float(sigma*factor*(ss[1]-ss[0])),
                 projected_diameter_km=D,mean_width_km=mean,max_width_km=float(w[imax]),max_position_pct=float(u[imax]*100),
                 min_width_inner5_km=float(w[imin]),min_position_pct=float(u[imin]*100),mean_width_over_length=mean/L,
                 log_relative_mean_width=math.log(mean/L),width_cv=cv,compactness=4*math.pi*A/per**2,
                 solidity=min(1.,planar_area/hull.volume),tortuosity=L/chord,log_tortuosity=math.log(L/chord),
                 lateral_asymmetry=asym,area_km2=A,perimeter_km=per,samples=len(w),
                 start_lon=float(lon[0]),start_lat=float(lat[0]),end_lon=float(lon[-1]),end_lat=float(lat[-1]))
    return metrics,profile,leftprof,rightprof,dict(s=s,w=w,wl=wl,wr=wr,lon=lon,lat=lat,llon=llon,llat=llat,rlon=rlon,rlat=rlat,cum=cum)
def robust_calc(ring,props,res=350,axis='diameter',smooth_fraction=.011):
    errors=[]
    for resolution in (res,res*2,res*3,res*4):
        try:return calculate(ring,props,resolution,axis,smooth_fraction)
        except (ValueError,AssertionError) as e:errors.append(str(e))
    raise ValueError('; '.join(errors))
def pairwise_profiles(P):
    d1=distance.cdist(P,P,'euclidean')/np.sqrt(P.shape[1])
    d2=distance.cdist(P,P[:,::-1],'euclidean')/np.sqrt(P.shape[1])
    return np.minimum(d1,d2)
def medscale(d):
    z=d[np.triu_indices_from(d,1)];return max(np.median(z[z>0]),1e-9)
def cluster(metrics,P,k=None):
    # Normalize distance blocks by their own typical separation, then combine.
    scal=np.array([[m[f] for f in FEATURES] for m in metrics])
    med=np.median(scal,axis=0);iqr=np.percentile(scal,75,axis=0)-np.percentile(scal,25,axis=0)
    x=np.clip((scal-med)/np.maximum(iqr,1e-8),-4,4)
    ds=distance.squareform(distance.pdist(x,'euclidean'))/np.sqrt(x.shape[1])
    dp=pairwise_profiles(P[:,5:96])
    D=.6*dp/medscale(dp)+.4*ds/medscale(ds)
    np.fill_diagonal(D,0);D=(D+D.T)/2
    z=linkage(distance.squareform(D),method='average')
    def silhouette(lab):
        scores=[]
        for i,l in enumerate(lab):
            same=np.flatnonzero(lab==l);same=same[same!=i]
            if not len(same):scores.append(0);continue
            a=np.mean(D[i,same]);b=min(np.mean(D[i,lab==other]) for other in np.unique(lab) if other!=l)
            scores.append((b-a)/max(a,b,1e-10))
        return float(np.mean(scores))
    # A partitioning-around-medoids model is more interpretable than cutting
    # average linkage at a few singleton outliers. Retain linkage for audit.
    def pam(k):
        # BUILD initialization + deterministic SWAP local optimization.
        medoids=[int(D.sum(1).argmin())]
        nearest=D[:,medoids[0]].copy()
        while len(medoids)<k:
            gain=np.maximum(nearest[:,None]-D,0).sum(0)
            gain[medoids]=-np.inf
            j=int(gain.argmax());medoids.append(j);nearest=np.minimum(nearest,D[:,j])
        for _ in range(100):
            cost=D[:,medoids].min(1).sum()
            best=(cost,None)
            non=[j for j in range(len(D)) if j not in medoids]
            for i in range(k):
                rest=medoids[:i]+medoids[i+1:]
                near=D[:,rest].min(1)
                cs=np.minimum(near[:,None],D[:,non]).sum(0)
                j=int(cs.argmin())
                if cs[j]<best[0]-1e-10:best=(cs[j],(i,non[j]))
            if best[1] is None:break
            i,j=best[1];medoids[i]=j
        lab=D[:,medoids].argmin(1)+1
        return lab,medoids
    cuts=[];partitions={}
    for n in range(3,9):
        lab,med=pam(n);partitions[n]=(lab,med)
        hc=fcluster(z,n,criterion='maxclust')
        cuts.append(dict(k=n,silhouette=silhouette(lab),min_size=int(min(np.bincount(lab)[1:])),
                         hierarchical_silhouette=silhouette(hc),hierarchical_min_size=int(min(np.bincount(hc)[1:]))))
    cand=[c for c in cuts if c['min_size']>=3] or cuts
    best=max(cand,key=lambda c:c['silhouette']);chosen=best['k'] if k is None else k
    raw,medoids=partitions[chosen]
    # stable labels 1..k ordered by median relative mean width, not discovery order
    order=sorted(np.unique(raw),key=lambda l:np.median([m['mean_width_over_length'] for m,t in zip(metrics,raw) if t==l]))
    lab=np.array([order.index(t)+1 for t in raw])
    # PCoA on combined dissimilarity. Negative eigenvalues are a known limitation.
    C=np.eye(len(D))-np.ones_like(D)/len(D);B=-.5*C@(D**2)@C
    eig,V=np.linalg.eigh(B);idx=np.argsort(eig)[::-1];eig=eig[idx];V=V[:,idx]
    coords=V[:,:2]*np.sqrt(np.maximum(eig[:2],0))
    return lab,D,z,coords,cuts,dict(selected_k=len(order),method='PAM BUILD+SWAP',silhouette=silhouette(lab),eigenvalues=eig.tolist(),positive_variation_2d=float(eig[:2].sum()/eig[eig>0].sum()),negative_eigen_mass=float(-eig[eig<0].sum()/eig[eig>0].sum()),features=FEATURES,profile_weight=.6,scalar_weight=.4)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--resolution',type=int,default=350);ap.add_argument('--axis',choices=['diameter','pca'],default='diameter');ap.add_argument('--suffix',default='');ap.add_argument('--k',type=int);ap.add_argument('--input',default='major_island_coasts.geojson.gz');args=ap.parse_args()
    suffix=args.suffix;f=json.loads(gzip.decompress((ROOT/'data'/args.input).read_bytes()))['features']
    rows=[];P=[];LP=[];RP=[];errors=[];coords_rows=[]
    with gzip.GzipFile(filename=str(ROOT/'data'/f'global_transects{suffix}.csv.gz'),mode='wb',mtime=0) as gz:
        import io
        out=io.TextIOWrapper(gz,encoding='utf8',newline='')
        wr=csv.writer(out);wr.writerow(['id','name','position_pct','distance_km','center_lon','center_lat','left_lon','left_lat','right_lon','right_lat','width_km','left_km','right_km','cumulative_width_pct'])
        for i,feature in enumerate(f):
            props=feature['properties'];ring=np.array(feature['geometry']['coordinates'][0],float)
            try:m,p,lp,rp,v=robust_calc(ring,props,args.resolution,args.axis)
            except (ValueError,AssertionError) as e:
                errors.append(dict(id=props['id'],name=props['name'],error=str(e)));print('FAIL',props['name'],str(e),flush=True);continue
            rows.append(dict(props,**m) if not ('area_km2' in props) else {**props,**m})
            P.append(p);LP.append(lp);RP.append(rp)
            for j in range(len(v['s'])):
                wr.writerow([props['id'],props['name']]+[round(float(x),6) for x in (v['s'][j]/v['s'][-1]*100,v['s'][j],v['lon'][j],v['lat'][j],v['llon'][j],v['llat'][j],v['rlon'][j],v['rlat'][j],v['w'][j],v['wl'][j],v['wr'][j],v['cum'][j]/v['cum'][-1]*100)])
            if i%10==0:print(i+1,props['name'],m['samples'],m['smooth_factor'],flush=True)
        out.flush();out.detach()
    P=np.array(P)
    if len(rows)<9: raise ValueError('not enough islands for clustering')
    lab,D,z,coords,cuts,cluster_stats=cluster(rows,P,args.k)
    for m,l,xy in zip(rows,lab,coords):
        m.update(cluster=int(l),pcoa1=float(xy[0]),pcoa2=float(xy[1]))
    with open(ROOT/'data'/f'global_island_metrics{suffix}.csv','w',newline='') as out:
        wr=csv.DictWriter(out,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    with open(ROOT/'data'/f'global_profiles{suffix}.csv','w',newline='') as out:
        wr=csv.writer(out);wr.writerow(['id','name','cluster','position_pct','width_over_mean','left_over_mean','right_over_mean'])
        for m,p,lp,rp in zip(rows,P,LP,RP):
            for x,a,b,c in zip(PROF,p,lp,rp):wr.writerow([m['id'],m['name'],m['cluster'],round(x*100),round(a,6),round(b,6),round(c,6)])
    np.savez_compressed(ROOT/'data'/f'global_distance{suffix}.npz',distance=D,linkage=z,coords=coords,ids=[m['id'] for m in rows])
    report=dict(input_count=len(f),analyzed=len(rows),failed=errors,total_transects=sum(m['samples'] for m in rows),axis=args.axis,grid_resolution=args.resolution,cluster=cluster_stats,cuts=cuts,groups=[])
    for l in np.unique(lab):
        inds=np.flatnonzero(lab==l);sub=D[np.ix_(inds,inds)];medoid=int(inds[sub.sum(1).argmin()])
        report['groups'].append(dict(cluster=int(l),n=len(inds),medoid=rows[medoid]['name'],median_relative_mean_width=float(np.median([rows[n]['mean_width_over_length'] for n in inds])),
            median_cv=float(np.median([rows[n]['width_cv'] for n in inds])),median_compactness=float(np.median([rows[n]['compactness'] for n in inds])),
            members=[rows[n]['name'] for n in inds]))
    (ROOT/'data'/f'global_summary{suffix}.json').write_text(json.dumps(report,indent=2,ensure_ascii=False))
    print(json.dumps({k:v for k,v in report.items() if k not in ['groups','cluster']},ensure_ascii=False),flush=True)
if __name__=='__main__':main()
