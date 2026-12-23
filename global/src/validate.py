#!/usr/bin/env python3
"""Compare axis, raster resolution and source resolution; freeze primary medoids
and scaling to test whether 10m remeasured islands retain their primary labels.
"""
from pathlib import Path
import csv,json,itertools,gzip
import numpy as np
from scipy.spatial import distance
from scipy.special import comb
from analyze import FEATURES,pairwise_profiles,medscale
R=Path(__file__).resolve().parents[1]
def inputs(suffix=''):
    rows=list(csv.DictReader(open(R/'data'/f'global_island_metrics{suffix}.csv')))
    path=R/'data'/f'global_profiles{suffix}.csv'
    with (open(path) if path.exists() else gzip.open(str(path)+'.gz','rt')) as f:pr=list(csv.DictReader(f))
    p={m['id']:[] for m in rows}
    for x in pr:p[x['id']].append(float(x['width_over_mean']))
    return rows,np.array([p[m['id']] for m in rows])
def ari(a,b):
    a=np.array(a);b=np.array(b);tab=np.array([[np.sum((a==x)&(b==y)) for y in np.unique(b)]for x in np.unique(a)])
    ab=comb(tab,2).sum();aa=comb(tab.sum(1),2).sum();bb=comb(tab.sum(0),2).sum()
    n=comb(len(a),2);e=aa*bb/n;return float((ab-e)/(.5*(aa+bb)-e))
def agreement(a,b):
    A=np.array(a);B=np.array(b);labels=np.unique(A)
    return max(float(np.mean(A==np.array([dict(zip(np.unique(B),p))[x] for x in B]))) for p in itertools.permutations(labels))
base,P=inputs()
D=np.load(R/'data/global_distance.npz')['distance'];idx={m['id']:i for i,m in enumerate(base)};lab=np.array([int(m['cluster']) for m in base])
medoid=[int(ix[D[np.ix_(ix,ix)].sum(1).argmin()])for l in np.unique(lab) for ix in [np.flatnonzero(lab==l)]]
S=np.array([[float(m[f]) for f in FEATURES] for m in base]);median=np.median(S,axis=0);iqr=np.percentile(S,75,axis=0)-np.percentile(S,25,axis=0)
def norm(s):return np.clip((s-median)/np.maximum(iqr,1e-8),-4,4)
X=norm(S);scaleS=medscale(distance.squareform(distance.pdist(X,'euclidean'))/np.sqrt(X.shape[1]));scaleP=medscale(pairwise_profiles(P[:,5:96]))
reports={};detail=[]
for suffix in ('_pca','_grid250','_10m'):
    rows,Q=inputs(suffix);ids=[idx[m['id']] for m in rows];p=P[ids,5:96];q=Q[:,5:96]
    dpr=np.minimum(np.sqrt(np.mean((p-q)**2,axis=1)),np.sqrt(np.mean((p-q[:,::-1])**2,axis=1)))
    sr=norm(np.array([[float(m[f]) for f in FEATURES] for m in rows]))
    dp=np.minimum(distance.cdist(q,P[medoid,5:96]),distance.cdist(q,P[medoid,5:96][:,::-1]))/np.sqrt(q.shape[1])
    ds=distance.cdist(sr,X[medoid])/np.sqrt(X.shape[1])
    assigned=(.6*dp/scaleP+.4*ds/scaleS).argmin(1)+1
    true=lab[ids];v1=np.array([float(base[i]['max_width_km']) for i in ids]);v2=np.array([float(m['max_width_km']) for m in rows])
    vdiff=(v2-v1)/v1*100
    rec=dict(n=len(rows),frozen_medoid_agreement=float(np.mean(assigned==true)),median_profile_rmse=float(np.median(dpr)),median_absolute_max_width_diff_pct=float(np.median(np.abs(vdiff))),p90_absolute_max_width_diff_pct=float(np.percentile(np.abs(vdiff),90)))
    if suffix!='_10m':
        a=[int(base[i]['cluster']) for i in ids];b=[int(m['cluster']) for m in rows]
        rec.update(refitted_ari=ari(a,b),refitted_label_agreement=agreement(a,b))
    reports[suffix]=rec
    for i,m,a,b,d,e in zip(ids,rows,true,assigned,dpr,vdiff):
        detail.append(dict(case=suffix,id=m['id'],name=m['name'],primary_cluster=int(a),frozen_cluster=int(b),profile_rmse=float(d),primary_max_km=float(base[i]['max_width_km']),test_max_km=float(m['max_width_km']),max_diff_pct=float(e)))
print(json.dumps(reports,indent=2))
with open(R/'data/validation.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=detail[0].keys());w.writeheader();w.writerows(detail)
(R/'data/validation.json').write_text(json.dumps(reports,indent=2))
# Similarity lookup for every island. All IDs disambiguated.
with open(R/'data/nearest_islands.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['id','name','rank','neighbor_id','neighbor_name','distance'])
    for i,m in enumerate(base):
        js=[int(j) for j in np.argsort(D[i],kind='stable') if j!=i][:5]
        for rank,j in enumerate(js,1):w.writerow([m['id'],m['name'],rank,base[j]['id'],base[j]['name'],round(float(D[i,j]),6)])

# Compare 10m remeasurements directly, using primary-frozen scaling (37 islands).
rows,Q=inputs('_10m')
sr=norm(np.array([[float(m[f]) for f in FEATURES] for m in rows]))
d10=.6*pairwise_profiles(Q[:,5:96])/scaleP+.4*distance.squareform(distance.pdist(sr))/np.sqrt(sr.shape[1])/scaleS
with open(R/'data/nearest_islands_10m.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['id','name','rank','neighbor_id','neighbor_name','distance'])
    for i,m in enumerate(rows):
        js=[int(j) for j in np.argsort(d10[i],kind='stable') if j!=i][:5]
        for rank,j in enumerate(js,1):w.writerow([m['id'],m['name'],rank,rows[j]['id'],rows[j]['name'],round(float(d10[i,j]),6)])
