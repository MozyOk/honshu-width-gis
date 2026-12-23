#!/usr/bin/env python3
"""Produce world map, morphology-space projection, shape atlas and pairwise profiles."""
from pathlib import Path
import csv,json,gzip,textwrap
import numpy as np
from osgeo import ogr
from pyproj import CRS,Transformer
from scipy.spatial import ConvexHull,distance
from scipy.cluster.hierarchy import dendrogram
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.collections import PolyCollection
from analyze import projection
R=Path(__file__).resolve().parents[1]
font_path=Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
if font_path.exists():fontManager.addfont(str(font_path))
BG='#FAFAF7';INK='#173740';MUT='#577078';GRID='#DDE6E4';SEA='#EAF2F3'
COL={1:'#236E87',2:'#C05E34',3:'#43845F'}
TYP={1:'細長い傾向',2:'幅の変動・張り出しが大きい傾向',3:'比較的まとまった形状'}
plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':10,'figure.facecolor':BG,'axes.facecolor':BG,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#BBC9C8','text.color':INK,'axes.labelcolor':INK,'xtick.color':MUT,'ytick.color':MUT,'savefig.facecolor':BG,'axes.unicode_minus':False})
rows=list(csv.DictReader(open(R/'data/global_island_metrics.csv')));byid={r['id']:r for r in rows};byname={r['name']:r for r in rows}
data=json.loads(gzip.decompress((R/'data/major_island_coasts.geojson.gz').read_bytes()))['features'];coasts={f['properties']['id']:f for f in data}
summary=json.load(open(R/'data/global_summary.json'));gs=summary['groups'];clust={m['id']:int(m['cluster']) for m in rows}
prof={m['id']:[] for m in rows}
for x in csv.DictReader(open(R/'data/global_profiles.csv')):prof[x['id']].append(float(x['width_over_mean']))
prof={k:np.array(v) for k,v in prof.items()};P=np.array([prof[m['id']] for m in rows])
npz=np.load(R/'data/global_distance.npz');D=npz['distance'];coords=npz['coords']
def header(fig,title,subtitle):
    fig.text(.06,.965,title,fontsize=24,weight='bold',va='top');fig.text(.06,.917,subtitle,fontsize=11,color=MUT,va='top')
def footer(fig,txt):fig.text(.06,.018,txt,size=9,color=MUT)
# Map: Equal Earth with source coast (land background) and colored island centers.
fig,ax=plt.subplots(figsize=(13.5,7.4),dpi=160)
fig.subplots_adjust(left=.055,right=.965,bottom=.115,top=.82)
header(fig,'世界の島の形態地図','113島 ／ 面積5,000 km²以上 ／ 3クラスタの探索的分類')
tr=Transformer.from_crs(4326,CRS.from_proj4('+proj=eqearth +datum=WGS84 +units=m'),always_xy=True)
def pr(x,y):return np.array(tr.transform(x,y)).T/1e6
ax.set_facecolor(SEA)
source=R/'raw/ne_50m_land.shp'
if not source.exists():source='/vsizip/'+str(R/'data/ne_50m_land.zip')+'/ne_50m_land.shp'
ds=ogr.Open(str(source))
polys=[]
for f in ds.GetLayer():
    geom=f.GetGeometryRef()
    for p in ([geom] if geom.GetGeometryName()=='POLYGON' else geom):
        q=np.array(p.GetGeometryRef(0).GetPoints())[:,:2]
        polys.append(pr(*q.T))
ax.add_collection(PolyCollection(polys,facecolor='#DDE5E2',edgecolor='#A9BCB8',linewidth=.28,zorder=1))
for x in np.arange(-180,181,60):
    y=np.linspace(-85,85,200);q=pr(np.full_like(y,x),y);ax.plot(*q.T,color='#D0DCDD',lw=.4,zorder=0)
for y in np.arange(-60,61,30):
    x=np.linspace(-180,180,300);q=pr(x,np.full_like(x,y));ax.plot(*q.T,color='#D0DCDD',lw=.4,zorder=0)
for k in (1,2,3):
    rr=[m for m in rows if int(m['cluster'])==k]
    q=pr([float(m['projection_lon']) for m in rr],[float(m['projection_lat']) for m in rr])
    sizes=[18+10*np.clip(np.log10(float(m['area_km2']))-3.7,0,3) for m in rr]
    ax.scatter(*q.T,s=sizes,c=COL[k],ec='white',lw=.55,alpha=.88,zorder=3,label=f'{TYP[k]}（{len(rr)}島）')
# annotate only geographically dispersed examples; atlas provides full inventory.
for name,off in {'Greenland':(-10,12),'Madagascar':(8,-12),'Honshu':(6,10),'Sulawesi':(8,-13),'Cuba':(-12,-12),'Iceland':(5,6),'South Island (NZ)':(-7,-12),'Great Britain':(8,-12),'Borneo':(9,8),'New Guinea':(8,-12),'Sri Lanka':(-9,-14)}.items():
    m=byname[name];x,y=pr(float(m['projection_lon']),float(m['projection_lat']))
    ax.annotate(name,(x,y),xytext=off,textcoords='offset points',fontsize=8,ha='right' if off[0]<0 else 'left',va='center',color=INK,arrowprops=dict(arrowstyle='-',lw=.5,color=MUT),zorder=4)
ax.set_xlim(-17.6,17.6);ax.set_ylim(-8.8,8.7);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
for sp in ax.spines.values():sp.set_visible(False)
fig.legend(loc='upper left',bbox_to_anchor=(.06,.877),ncol=3,frameon=False,fontsize=10,handletextpad=.5,columnspacing=1.5,handles=[Line2D([0],[0],marker='o',ls='',color=COL[g['cluster']],label=f"{TYP[g['cluster']]} ({g['n']})") for g in gs])
footer(fig,'Natural Earth 1:50m 陸地外周（v5.1.1リポジトリタグ）を加工。点は投影中心の近似位置、クラスタは形態距離に基づく。')
fig.savefig(R/'figures/world_island_clusters.png');plt.close(fig)
# Morphology space and group-average quantile bands
fig=plt.figure(figsize=(13,9.2),dpi=170)
gr=fig.add_gridspec(3,2,width_ratios=[1.25,1],left=.08,right=.96,bottom=.09,top=.83,wspace=.25,hspace=.35)
header(fig,'島の形態空間と幅の特徴','大きさ・位置を除いた形状の比較：幅プロファイルと6つの形態特徴量')
ax=fig.add_subplot(gr[:,0])
for g in gs:
    k=g['cluster'];ix=[i for i,m in enumerate(rows) if int(m['cluster'])==k]
    ax.scatter(coords[ix,0],coords[ix,1],s=31,color=COL[k],alpha=.72,ec=BG,lw=.3,label=f'{k}  {g["n"]}島')
    med=next(i for i,m in enumerate(rows) if m['name']==g['medoid']);ax.scatter(*coords[med],marker='*',s=190,color=COL[k],ec=INK,lw=.7,zorder=5)
for name in ['Honshu','Hokkaido','Taiwan','Sulawesi','Halmahera','Madagascar','Kyushu','Greenland','Crete']:
    i=next(i for i,m in enumerate(rows) if m['name']==name)
    ax.annotate(name,coords[i],xytext=(5,5),textcoords='offset points',fontsize=8.5,arrowprops=dict(arrowstyle='-',color=MUT,lw=.5))
ax.set_xlabel('主座標 1');ax.set_ylabel('主座標 2');ax.set_title('形態距離の2次元投影（PCoA）',loc='left',weight='bold',pad=8);ax.grid(color=GRID,lw=.7);ax.set_axisbelow(True);ax.legend(frameon=False,loc='upper left')
ax.text(.02,.02,f"2軸の正固有値寄与率 {summary['cluster']['positive_variation_2d']*100:.1f}%\n★ 各クラスタのメドイド",transform=ax.transAxes,fontsize=9,color=MUT,bbox=dict(facecolor=BG,edgecolor='none',alpha=.9))
for i,g in enumerate(gs):
    k=g['cluster'];b=fig.add_subplot(gr[i,1]);ix=[j for j,m in enumerate(rows) if int(m['cluster'])==k];v=P[ix]
    lo,mid,hi=np.percentile(v,[25,50,75],axis=0);x=np.linspace(0,100,101)
    b.fill_between(x,lo,hi,color=COL[k],alpha=.22,label='25–75%')
    b.plot(x,mid,color=COL[k],lw=2.5,label='中央値')
    b.plot(x,prof[byname[g['medoid']]['id']],color=COL[k],ls='--',lw=1.2,label=g['medoid'])
    b.axhline(1,color='#8DA2A3',ls=':',lw=.8);b.set_xlim(0,100);b.set_ylim(0,3.3)
    b.set_yticks([0,1,2,3]);b.set_ylabel('平均幅比');b.grid(axis='y',color=GRID,lw=.65)
    b.set_title(f"{k}  {TYP[k]}  ({g['n']}島)",loc='left',weight='bold',color=COL[k],fontsize=10.5)
    b.legend(loc='upper left',frameon=False,fontsize=8,ncol=2,handlelength=1.6,columnspacing=.8)
    if i<2:b.tick_params(labelbottom=False)
    else:b.set_xlabel('中心線の相対位置 (%)')
footer(fig,'メドイドはクラスタ内距離和が最小の実在島。向きは幅の狭い側を先頭に表示。距離計算は反転不変。Silhouette = %.3f（分類の分離は弱い）。'%summary['cluster']['silhouette'])
fig.savefig(R/'figures/island_morphology_space.png');plt.close(fig)
# Shape atlas, normalized scale and rotation; each outline preserves aspect ratio.
def normalized_shape(m):
    f=coasts[m['id']];q=np.array(f['geometry']['coordinates'][0],float);tr,_=projection(q,f['properties']);xy=np.array(tr.transform(*q.T)).T/1000
    h=xy[:-1][ConvexHull(xy[:-1]).vertices];dd=distance.squareform(distance.pdist(h));i,j=np.unravel_index(dd.argmax(),dd.shape)
    v=h[j]-h[i];L=np.linalg.norm(v);v/=L;rot=np.column_stack([v,[-v[1],v[0]]]);z=(xy-(h[i]+h[j])/2)@rot/L
    # normalized shape may be reflected 180° for graphics; no clustering consequence
    return z
cols=8;nrows=sum(int(np.ceil(g['n']/cols)) for g in gs)
fig=plt.figure(figsize=(16,2.4+nrows*1.55),dpi=160)
fig.text(.045,.988,'世界113島の形態図鑑',size=23,weight='bold',va='top')
fig.text(.045,.963,'同じ最大径・向きに正規化した外周形状 ／ 面積順 ／ 色はクラスタ',size=11,color=MUT,va='top')
outer=fig.add_gridspec(3,1,height_ratios=[int(np.ceil(g['n']/cols))+.45 for g in gs],left=.045,right=.97,top=.93,bottom=.045,hspace=.16)
for gi,g in enumerate(gs):
    k=g['cluster'];rs=[m for m in rows if int(m['cluster'])==k]
    sub=outer[gi].subgridspec(int(np.ceil(len(rs)/cols))+1,cols,height_ratios=[.35]+[1]*int(np.ceil(len(rs)/cols)),hspace=.35,wspace=.10)
    a=fig.add_subplot(sub[0,:]);a.axis('off');a.text(0,.7,f'{k}  {TYP[k]}  —  {len(rs)} islands',fontsize=12,weight='bold',color=COL[k])
    for i,m in enumerate(rs):
        a=fig.add_subplot(sub[1+i//cols,i%cols]);z=normalized_shape(m)
        a.fill(*z.T,color=COL[k],alpha=.82,ec=INK,lw=.3);a.set_aspect('equal');a.set_xlim(-.58,.58);a.set_ylim(-.53,.53);a.axis('off')
        a.text(.5,-.025,'\n'.join(textwrap.wrap(m['name'],22)),transform=a.transAxes,fontsize=7.5,ha='center',va='top',linespacing=1.0)
fig.text(.045,.012,'Natural Earth 1:50m ／ 最大径を基準に回転・拡大縮小。NE50 land 番号は島名を未検証のポリゴン。',fontsize=9,color=MUT)
fig.savefig(R/'figures/global_island_shape_atlas.png');plt.close(fig)
# Direct profiles and outline pairs of closest islands (5 reference islands)
targets=['Honshu','Hokkaido','Kyushu','Shikoku','Taiwan']
fig=plt.figure(figsize=(12.5,10.4),dpi=170)
gs2=fig.add_gridspec(5,3,width_ratios=[1,1,2.2],left=.075,right=.96,bottom=.10,top=.85,hspace=.34,wspace=.20)
header(fig,'日本・台湾の島に似ている世界の島','形態距離の最近傍 ／ 外周の最大径を共通の長さに合わせて表示')
for i,name in enumerate(targets):
    m=byname[name];idx=rows.index(m);j=int(np.argsort(D[idx])[1]);n=rows[j]
    # explicitly align by minimizing profile distance; shapes display major axis only
    p=prof[m['id']];q=prof[n['id']];flip=np.mean((p[5:96]-q[5:96][::-1])**2)<np.mean((p[5:96]-q[5:96])**2)
    if flip:q=q[::-1]
    for col,rr,ink in [(0,m,'#265C78'),(1,n,'#D08A47')]:
        a=fig.add_subplot(gs2[i,col]);z=normalized_shape(rr)
        a.fill(*z.T,color=ink,ec=INK,lw=.45,alpha=.87);a.set_aspect('equal');a.set_xlim(-.58,.58);a.set_ylim(-.50,.50);a.axis('off')
        a.set_title(rr['name'],size=10,color=ink,weight='bold',pad=2)
    a=fig.add_subplot(gs2[i,2]);u=np.linspace(0,100,101)
    a.plot(u,p,color='#265C78',lw=1.7,label=m['name']);a.plot(u,q,color='#D08A47',lw=1.7,label=n['name'])
    a.axhline(1,color=MUT,ls=':',lw=.7);a.set_xlim(0,100);a.set_ylim(0,max(2.3,np.max([p,q])+.15));a.grid(axis='y',color=GRID,lw=.6);a.set_ylabel('平均幅比')
    a.set_title(f'形態距離 {D[idx,j]:.3f}',loc='left',fontsize=9,weight='bold')
    if i<4:a.tick_params(labelbottom=False)
    else:a.set_xlabel('中心線相対位置 (%)')
footer(fig,'距離は幅プロファイルと形態特徴量の混合指標。外周図は形状イメージ（向きは中心線プロファイルの向きと厳密には一致しない）。')
fig.savefig(R/'figures/closest_island_pairs.png');plt.close(fig)
