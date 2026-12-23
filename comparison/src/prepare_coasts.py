#!/usr/bin/env python3
"""Prepare exterior-ring input from the sourced country GeoJSON and GSI inputs.
The final extracted rings are included; this script is only needed for replacement inputs.
"""
import json,gzip
from pathlib import Path
from osgeo import ogr
from pyproj import Geod
R=Path(__file__).resolve().parents[1]
G=Geod(ellps='WGS84')
def area(p):
    return abs(G.polygon_area_perimeter(*zip(*p[0]))[0])
def rings(f):
    g=f['geometry']
    return g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
def feat(key,src,ring):
    return dict(type='Feature',properties=dict(island=key,source=src),geometry=dict(type='Polygon',coordinates=[ring]))
def dissolve(files):
    multi=ogr.Geometry(ogr.wkbMultiPolygon)
    for f in files:
        g=ogr.CreateGeometryFromJson(json.dumps(f['geometry'])).MakeValid()
        for p in ([g] if g.GetGeometryName()=='POLYGON' else g):
            if p.GetGeometryName()=='POLYGON':multi.AddGeometry(p)
    u=multi.UnionCascaded()
    if u.GetGeometryName()=='MULTIPOLYGON':u=max(u,key=lambda p:p.GetArea())
    return [list(p[:2]) for p in u.GetGeometryRef(0).GetPoints()]
j=json.load(open(R/'raw/JPN.geojson')); t=json.load(open(R/'raw/TWN.geojson'))
jp=sorted(rings(j),key=area,reverse=True)
fs=[feat(k,'natural_earth_10m',p[0]) for k,p in zip(['honshu','hokkaido','kyushu','shikoku'],jp[:4])]
fs.append(feat('taiwan','natural_earth_10m',max(rings(t),key=area)[0]))
# Primary source independently matched by bounding boxes/area.
# Original GSI Honshu polygon, exact released boundary, and other GSI island exterior rings.
gsi=R.parent/'data/honshu_coast.geojson'
if not gsi.exists():gsi=R.parent/'public-honshu/data/honshu_coast.geojson'
if gsi.exists():fs.append(feat('honshu','gsi_global_map',json.load(open(gsi))['geometry']['coordinates'][0]))
for key,codes in [('hokkaido',[1]),('shikoku',list(range(36,40))),('kyushu',list(range(40,47)))]:
    ps=[R/'raw'/f'gsi_{c:02d}.json' for c in codes]
    if all(x.exists() for x in ps):fs.append(feat(key,'gsi_global_map',dissolve([json.load(open(x)) for x in ps])))
(R/'data/island_coasts.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=fs),separators=(',',':')))
