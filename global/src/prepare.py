#!/usr/bin/env python3
"""Natural Earth v5.1.1 50m land components; major islands >=5000 km².
Prepares selected outlines for reproducible computation. Some names are curated
from geographic position; unnamed features retain source IDs.
"""
from pathlib import Path
import json, gzip
import numpy as np
from osgeo import ogr
from pyproj import Geod
ROOT=Path(__file__).resolve().parents[1]
G=Geod(ellps='WGS84')
# Natural Earth 50m shapefile feature IDs; verified by area and location.
# Antarctica and mainland continental components (including the Chukotka piece) excluded.
EXCLUDE={1380,1199,1378,6,137}
NAMES={
1343:'Greenland',100:'New Guinea',104:'Borneo',115:'Madagascar',1197:'Baffin Island',103:'Sumatra',109:'Honshu',1227:'Victoria Island',135:'Great Britain',1198:'Ellesmere Island',101:'Sulawesi',97:'South Island (NZ)',102:'Java',96:'North Island (NZ)',1281:'Newfoundland',125:'Cuba',99:'Luzon',138:'Iceland',98:'Mindanao',136:'Ireland',108:'Hokkaido',107:'Sakhalin',133:'Hispaniola',1228:'Banks Island',114:'Sri Lanka',89:'Tasmania',1220:'Devon Island',124:'Isla Grande de Tierra del Fuego',123:'Alexander Island',105:'Severny Island',121:'Berkner Island',1214:'Southampton Island',1219:'Axel Heiberg Island',1224:'Melville Island',127:'Spitsbergen',134:'Marajó',111:'Kyushu',87:'New Britain',112:'Taiwan',113:'Hainan',1213:'Prince of Wales Island (Canada)',106:'Yuzhny Island',132:'Vancouver Island',88:'Timor',130:'Sicily',1225:'Somerset Island',128:'Sardinia',93:'Kotelny Island',110:'Shikoku',9:'Halmahera',24:'Seram',8:'Grande Terre (New Caledonia)',1217:'Bathurst Island',1223:'Prince Patrick Island',126:'Nordaustlandet',91:'Bolshevik Island',26:'Flores',28:'Sumbawa',1226:'King William Island',17:'Negros',19:'Samar',31:'Bangka',57:'Thurston Island',16:'Panay',15:'Palawan',1218:'Ellef Ringnes Island',92:'October Revolution Island',1216:'Bylot Island',23:'Yos Sudarso Island',72:'Jamaica',7:'Viti Levu',27:'Sumba',802:'Hawaii Island',68:'Cape Breton Island',20:'Mindoro',90:'Komsomolets Island',1215:'Prince Charles Island',45:'Cyprus',74:'Kodiak Island',73:'Puerto Rico',21:'Bougainville',129:'Corsica',131:'Disko Island',63:'Chiloé Island',43:'Crete',25:'Buru',67:'Anticosti Island',119:'Roosevelt Island',77:'Prince of Wales Island (Alaska)',47:'Zealand (Denmark)',122:'Ross Island region (NE polygon)',33:'Edgeøya',22:'New Ireland',1209:'Cornwallis Island',18:'Leyte',10:'Grande Terre (Kerguelen)',65:'Wellington Island',61:'East Falkland',83:'Graham Island',95:'New Siberia Island',120:'Charcot Island',0:'Vanua Levu',457:'Melville Island (Australia)',85:'Prince Edward Island',1203:'Coats Island',30:'Bali',81:'Chichagof Island',14:'Guadalcanal',51:'Siple Island',1221:'Amund Ringnes Island',94:'Bolshoy Lyakhovsky Island',50:'Carney Island',60:'Wrangel Island',
}
# Avoid dubious assignments for Antarctic polygons where the underlying ice outline
# and names vary by data source. Keep source identifier and map coordinates.
for i in [122,120,119,51,50,121]: NAMES.pop(i,None)
# Labels are not used for any feature engineering or clustering.
def ring(poly):return np.asarray(poly.GetGeometryRef(0).GetPoints(),float)[:,:2]
def area(r):return abs(G.polygon_area_perimeter(*r.T)[0])/1e6
def makepoly(r):
    q=ogr.Geometry(ogr.wkbLinearRing)
    for x,y in r:q.AddPoint_2D(float(x),float(y))
    p=ogr.Geometry(ogr.wkbPolygon);p.AddGeometry(q);return p
def wrap(x):return (x+180)%360-180
def main():
    source=ROOT/'raw/ne_50m_land.shp'
    if not source.exists():source='/vsizip/'+str(ROOT/'data/ne_50m_land.zip')+'/ne_50m_land.shp'
    ds=ogr.Open(str(source));lyr=ds.GetLayer()
    parts={}
    for f in lyr:
        geom=f.GetGeometryRef()
        for j,p in enumerate([geom] if geom.GetGeometryName()=='POLYGON' else geom):
            parts[(f.GetFID(),j)]=ring(p)
    # Wrangel is split at the antimeridian in Natural Earth; merge its two halves
    # in a continuous longitude domain. The main Fiji polygon has no seam segment.
    a=parts[(60,0)].copy();a[:,0]+=360
    b=parts.pop((1379,0))
    merged=makepoly(a).Union(makepoly(b))
    assert merged.GetGeometryName()=='POLYGON',merged.GetGeometryName()
    parts[(60,0)]=ring(merged)
    feats=[];selection=[]
    for (fid,j),r in parts.items():
        a=area(r)
        if fid in EXCLUDE or a<5000:continue
        # Near poles / antimeridian: lon/lat spherical-vector mean of vertices.
        unit=np.deg2rad(r[:-1]);x=np.column_stack([np.cos(unit[:,1])*np.cos(unit[:,0]),np.cos(unit[:,1])*np.sin(unit[:,0]),np.sin(unit[:,1])]).mean(0)
        lon,lat=np.rad2deg([np.arctan2(x[1],x[0]),np.arctan2(x[2],np.hypot(x[0],x[1]))])
        name=NAMES.get(fid,f'NE50 land {fid}')
        props=dict(id=f'ne50-{fid}-{j}',fid=fid,part=j,name=name,area_km2=a,projection_lon=float(lon),projection_lat=float(lat),label_status='geographic_label' if fid in NAMES else 'unverified_name')
        feats.append(dict(type='Feature',properties=props,geometry=dict(type='Polygon',coordinates=[r.tolist()])))
    feats.sort(key=lambda f:-f['properties']['area_km2'])
    for rank,f in enumerate(feats,1):f['properties']['area_rank']=rank
    content=json.dumps(dict(type='FeatureCollection',features=feats),ensure_ascii=False,separators=(',',':')).encode()
    (ROOT/'data/major_island_coasts.geojson.gz').write_bytes(gzip.compress(content,mtime=0))
    print(len(feats),'major islands; names assigned',sum(f['properties']['label_status']=='geographic_label' for f in feats))
    print('unlabelled',[(f['properties']['id'],round(f['properties']['area_km2'])) for f in feats if f['properties']['label_status']=='unverified_name'])
if __name__=='__main__':main()
