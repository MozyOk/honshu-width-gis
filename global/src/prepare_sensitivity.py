#!/usr/bin/env python3
"""Extract known complete island components from 10m country files, match them
to the 50m census using overlap and area checks; never merge political fragments."""
from pathlib import Path
import gzip,json
import numpy as np
from osgeo import ogr
from pyproj import Geod
from prepare import makepoly
R=Path(__file__).resolve().parents[1];G=Geod(ellps='WGS84')
TARGETS={'JPN':[109,108,111,110],'TWN':[112],'GRL':[1343,131],'ISL':[138],'MDG':[115],'LKA':[114],'GBR':[135],'CUB':[125],
         'NZL':[97,96],'PHL':[99,98,17,19,16,15,20,18],'IDN':[103,101,102,9,24,26,28,31,27,25,30],
         'AUS':[89,457],'ITA':[130,128]}
raw=json.loads(gzip.decompress((R/'data/major_island_coasts.geojson.gz').read_bytes()))['features']
base={f['properties']['fid']:f for f in raw};result=[];issues=[]
for code,fids in TARGETS.items():
    q=json.load(open(R/'raw'/f'{code}.geojson'))['geometry']
    ps=q['coordinates'] if q['type']=='MultiPolygon' else [q['coordinates']]
    shapes=[]
    for p in ps:
        ring=np.asarray(p[0],float);area=abs(G.polygon_area_perimeter(*ring.T)[0])/1e6
        if area>3500:shapes.append((makepoly(ring),ring,area))
    for fid in fids:
        f=base[fid];props=f['properties'];area=props['area_km2'];ref=makepoly(f['geometry']['coordinates'][0])
        candidates=[]
        for geom,ring,a in shapes:
            if .70<a/area<1.30 and geom.Intersects(ref):
                inter=geom.Intersection(ref)
                if inter is not None:
                    score=inter.GetArea()/ref.Union(geom).GetArea()
                    candidates.append((score,ring,a))
        if not candidates:
            issues.append((props['name'],'no match'));continue
        score,ring,a=max(candidates,key=lambda x:x[0])
        if score<.65:
            issues.append((props['name'],round(score,3)));continue
        result.append(dict(type='Feature',properties={**props,'area_km2':a,'source_10m':code,'overlap_jaccard_lonlat':score},geometry=dict(type='Polygon',coordinates=[ring.tolist()])))
        print(props['name'],code,round(a/area,3),round(score,3))
result.sort(key=lambda f:f['properties']['area_rank'])
# Keep schema of primary metrics consistent for all sensitivity rows.
(R/'data/sensitivity_10m_coasts.geojson.gz').write_bytes(gzip.compress(json.dumps(dict(type='FeatureCollection',features=result),separators=(',',':'),ensure_ascii=False).encode(),mtime=0))
print('selected',len(result),'unmatched',issues)
