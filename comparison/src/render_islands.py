#!/usr/bin/env python3
from pathlib import Path
import json, csv, gzip, io
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib import font_manager
from matplotlib.patches import Patch
from pyproj import Transformer, CRS
from compare_islands import ISLANDS

ROOT=Path(__file__).resolve().parents[1]
font_manager.fontManager.addfont('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
BG='#FAFAF7';INK='#183B43';MUTED='#576F74';GRID='#DDE5E3';SEA='#EAF2F4'
plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.unicode_minus':False,'figure.facecolor':BG,'axes.facecolor':BG,'text.color':INK,'axes.labelcolor':INK,'xtick.color':MUTED,'ytick.color':MUTED,'axes.edgecolor':'#AABDBB','savefig.facecolor':BG})
COLORS=dict(honshu='#174D67',hokkaido='#BB5A33',kyushu='#2B7F6E',shikoku='#7955A1',taiwan='#C58C13')
labels={k:v['label'] for k,v in ISLANDS.items()}
summary=json.load(open(ROOT/'data/island_summary.json'))['primary']
csvpath=ROOT/'data/island_widths.csv'
rows=list(csv.DictReader(io.StringIO(csvpath.read_text() if csvpath.exists() else gzip.decompress(csvpath.with_suffix('.csv.gz').read_bytes()).decode())))
data={}
for k in ISLANDS:
    z=[r for r in rows if r['island']==k and r['source']=='natural_earth_10m']
    data[k]={t:np.array([float(r[t]) for r in z]) for t in z[0] if t not in ('island','source')}
def title(fig,heading,sub):
    fig.text(.07,.966,heading,size=25,weight='bold',va='top')
    fig.text(.07,.919,sub,size=12,color=MUTED,va='top')
def foot(fig,txt):
    fig.text(.07,.018,txt,size=9,color=MUTED)
def base(ax):
    ax.set_xlim(0,100);ax.set_xticks(np.arange(0,101,10));ax.set_axisbelow(True)
    ax.grid(color=GRID,lw=.7,axis='both')
    for v in (5,95):ax.axvline(v,color='#AABDBB',ls=':',lw=.9)
# 1. Comparison: exact width, width normalized by mean, width normalized by length.
fig,axs=plt.subplots(3,1,figsize=(12,11),dpi=180,sharex=True)
fig.subplots_adjust(left=.10,right=.96,top=.83,bottom=.09,hspace=.30)
title(fig,'5つの島の「太さ」を比較する','本州・北海道・九州・四国・台湾 ／ 中心線の相対距離を 0–100% に統一')
handles=[]
for k,d in data.items():
    a=d['position_pct'];c=COLORS[k]
    l,=axs[0].plot(a,d['width_km'],color=c,lw=1.7,label=labels[k]);handles.append(l)
    axs[1].plot(a,d['width_over_mean'],color=c,lw=1.55)
    axs[2].plot(a,d['width_over_length_pct'],color=c,lw=1.55)
fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.07,.887),frameon=False,ncol=5,columnspacing=2.3,handlelength=2.5,fontsize=11)
for ax in axs:base(ax)
axs[0].set_ylim(0,400);axs[0].set_ylabel('幅 (km)');axs[0].set_title('A   実際の断面幅 — 距離だけを正規化',loc='left',weight='bold',pad=8)
axs[1].set_ylim(0,3.4);axs[1].set_ylabel('島の平均幅に対する倍率');axs[1].set_title('B   形状比較 — 各島の平均幅 = 1.0',loc='left',weight='bold',pad=8)
axs[1].axhline(1,color='#53686D',lw=1,ls='--')
axs[2].set_ylim(0,75);axs[2].set_ylabel('中心線長に対する幅 (%)');axs[2].set_title('C   相対的な太さ — 各島の中心線長で幅も正規化',loc='left',weight='bold',pad=8)
axs[2].set_xlabel('中心線上の相対位置 (%)  ｜  南・南西側 → 北・北東側')
foot(fig,'出典：Natural Earth 1:10m（AshKyd/geojson-regions 経由）を加工。約1 km間隔の計算点を描画。点線は両端5%の境界。')
fig.savefig(ROOT/'figures/island_width_comparison.png');plt.close(fig)
# 2. Unfolded ribbon + cumulative normalized width integral.
fig=plt.figure(figsize=(12,10.5),dpi=180)
gs=fig.add_gridspec(5,2,width_ratios=[2.25,1],left=.15,right=.96,bottom=.14,top=.84,wspace=.30,hspace=.12)
title(fig,'島を一本の帯に展開する','左右幅を各島の平均幅で割り、同じ縮尺の形状として比較する')
fig.text(.15,.864,'左右に広がる幅（各島の平均幅 = 1）',weight='bold',fontsize=11)
fig.text(.728,.864,'累積幅積分（%）',weight='bold',fontsize=11)
for i,(k,d) in enumerate(data.items()):
    ax=fig.add_subplot(gs[i,0]);bx=fig.add_subplot(gs[i,1])
    pos=d['position_pct'];avg=summary[k]['mean_width_km'];c=COLORS[k]
    ax.fill_between(pos,0,d['left_km']/avg,color=c,alpha=.88)
    ax.fill_between(pos,0,-d['right_km']/avg,color=c,alpha=.38)
    ax.axhline(0,color=INK,lw=.65)
    ax.set_xlim(0,100);ax.set_ylim(-2.5,2.5)
    ax.set_yticks([-2,0,2]);ax.set_xticks([0,25,50,75,100])
    ax.grid(axis='x',color=GRID,lw=.6);ax.set_axisbelow(True)
    ax.text(-.045,.5,labels[k],transform=ax.transAxes,ha='right',va='center',weight='bold',color=c,size=13)
    ax.text(.995,.90,f"平均幅 {avg:.1f} km",transform=ax.transAxes,ha='right',va='top',fontsize=9,color=MUTED,bbox=dict(facecolor=BG,edgecolor='none',alpha=.9,pad=1.5))
    bx.plot(pos,d['cumulative_width_share_pct'],color=c,lw=2)
    bx.plot([0,100],[0,100],color='#96ABAA',ls='--',lw=.8)
    bx.fill_between(pos,0,d['cumulative_width_share_pct'],color=c,alpha=.12)
    bx.set_xlim(0,100);bx.set_ylim(0,100);bx.set_xticks([0,25,50,75,100]);bx.set_yticks([0,50,100])
    bx.grid(color=GRID,lw=.65);bx.set_axisbelow(True)
    if i<4:ax.tick_params(labelbottom=False);bx.tick_params(labelbottom=False)
    else:ax.set_xlabel('中心線上の相対位置 (%)');bx.set_xlabel('相対位置 (%)')
fig.legend(handles=[Patch(facecolor='#3A7383',label='中心線進行方向の左'),Patch(facecolor='#B4CCD3',label='右')],loc='lower left',bbox_to_anchor=(.14,.057),ncol=2,frameon=False,fontsize=9)
foot(fig,'Natural Earth 1:10m ／ 累積幅積分は全積分値に対する割合（実面積の割合ではない）。色の濃淡は各島の左・右を表す。')
fig.savefig(ROOT/'figures/island_width_ribbons.png');plt.close(fig)
# 3. GIS atlas: separate scales for shape visibility, common color for physical width.
coastpath=ROOT/'data/island_coasts.geojson'
coastjson=json.loads(coastpath.read_text() if coastpath.exists() else gzip.decompress(coastpath.with_suffix('.geojson.gz').read_bytes()))
coasts={f['properties']['island']:np.asarray(f['geometry']['coordinates'][0]) for f in coastjson['features'] if f['properties']['source']=='natural_earth_10m'}
fig=plt.figure(figsize=(13.4,10.8),dpi=180)
gs=fig.add_gridspec(2,3,left=.055,right=.965,bottom=.11,top=.86,hspace=.25,wspace=.14)
title(fig,'海岸から海岸へ ― 5島のGIS断面地図','同じ色尺度で断面の実幅を表示 ／ 各図の地理縮尺は個別（スケールバー参照）')
norm=Normalize(0,375); cmap='viridis'
for i in range(6):
    ax=fig.add_subplot(gs[i//3,i%3])
    if i==5:
        ax.axis('off')
        lines=['測定方法','中心線の進行方向に対して垂直な線を引き、','その点から最初に交差する左右の海岸を採用。','幅は両端のWGS84測地距離。','', '赤：最大幅の断面','橙：両端5%を除く最小断面','黒：平滑化中心線','', '各島の本島外周のみ。','半島・湾の形状により断面は大きく変化。']
        ax.text(.06,.88,lines[0],transform=ax.transAxes,fontsize=15,weight='bold',va='top')
        ax.text(.06,.77,'\n'.join(lines[1:]),transform=ax.transAxes,fontsize=10.5,va='top',linespacing=1.5)
        continue
    k=list(ISLANDS)[i];d=data[k];m=summary[k];cfg=ISLANDS[k]
    lon0,lat0=cfg['projection'];crs=CRS.from_proj4(f'+proj=aeqd +lat_0={lat0} +lon_0={lon0} +datum=WGS84 +units=m')
    tr=Transformer.from_crs(4326,crs,always_xy=True)
    def project(lon,lat):return np.array(tr.transform(lon,lat)).T/1000
    xy=project(*coasts[k].T);p=project(d['center_lon'],d['center_lat']);left=project(d['left_lon'],d['left_lat']);right=project(d['right_lon'],d['right_lat'])
    ax.set_facecolor(SEA);ax.fill(*xy.T,fc='#FDFCF6',ec='#789293',lw=.75,zorder=1)
    every=max(1,int(len(p)/48));segs=np.stack([left[::every],right[::every]],axis=1)
    lc=LineCollection(segs,cmap=cmap,norm=norm,linewidths=1.0,alpha=.68,zorder=2);lc.set_array(d['width_km'][::every]);ax.add_collection(lc)
    ax.plot(*p.T,color=INK,lw=1.15,zorder=3)
    for tag,col in [('max','#B63232'),('min_trim5','#E79433')]:
        j=int(np.argmin(np.abs(d['position_pct']-m[tag]['position_pct'])))
        ax.plot([left[j,0],right[j,0]],[left[j,1],right[j,1]],lw=2.2,color=col,zorder=4)
        ax.scatter([left[j,0],right[j,0]],[left[j,1],right[j,1]],color=col,s=11,zorder=5)
    ax.scatter(p[[0,-1],0],p[[0,-1],1],s=13,c=INK,zorder=6)
    rang=np.ptp(xy,axis=0);margin=max(rang)*.13
    ax.set_xlim(xy[:,0].min()-margin,xy[:,0].max()+margin);ax.set_ylim(xy[:,1].min()-margin,xy[:,1].max()+margin)
    ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
    ax.set_title(f'{labels[k]}   最大 {m["max"]["width_km"]:.1f} km',loc='left',fontsize=13,weight='bold',color=COLORS[k],pad=6)
    ax.text(.02,.98,f'中心線 {m["length_km"]:.0f} km\n平均幅 {m["mean_width_km"]:.1f} km',transform=ax.transAxes,va='top',fontsize=9,bbox=dict(facecolor=BG,edgecolor='none',alpha=.90,pad=2))
    scale=100 if max(rang)>410 else 50
    x0,y0=xy[:,0].min()-margin*.6,xy[:,1].min()-margin*.52
    ax.plot([x0,x0+scale],[y0,y0],lw=2,color=INK);ax.text(x0+scale/2,y0+margin*.11,f'{scale} km',ha='center',fontsize=8)
    ax.text(.96,.98,'N ↑',transform=ax.transAxes,ha='right',va='top',fontsize=9)
cax=fig.add_axes([.30,.068,.40,.017]);cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),cax=cax,orientation='horizontal');cb.set_label('断面幅 (km)')
foot(fig,'Natural Earth 1:10m ／ AEQD 投影（島ごとに中心を設定）。全断面のうち地図は約48本ずつ表示。')
fig.savefig(ROOT/'figures/island_transect_maps.png');plt.close(fig)
