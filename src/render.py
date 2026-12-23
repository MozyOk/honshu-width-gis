#!/usr/bin/python3
from pathlib import Path
import json,csv,zipfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.patches import Circle
from scipy.integrate import cumulative_trapezoid
from pyproj import CRS,Transformer
R=Path(__file__).resolve().parent.parent
v=np.load(R/'calc.npz');s=v['s'];w=v['w'];p=v['p'];xy=v['xy'];L=v['left'];Q=v['right']
crs=CRS.from_proj4('+proj=aeqd +lat_0=37 +lon_0=136.5 +datum=WGS84 +units=m +no_defs')
fw=Transformer.from_crs(4326,crs,always_xy=True)
font='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
from matplotlib import font_manager
font_manager.fontManager.addfont(font)
plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.unicode_minus':False,'figure.facecolor':'#F8F8F4','axes.facecolor':'#F8F8F4','text.color':'#142C32','axes.labelcolor':'#142C32','xtick.color':'#50676B','ytick.color':'#50676B','axes.edgecolor':'#B4C0BF','savefig.facecolor':'#F8F8F4'})
ink='#153C47';sea='#E2EEF0';land='#F8F7EF';teal='#286A75';orange='#C36528';blue='#4C83AD';grey='#627C80'
maxi=int(w.argmax());mini=int(w.argmin());inner=np.where((s>=20)&(s<=s[-1]-20))[0];imin=int(inner[w[inner].argmin()])
reg=[(0,'下関'),(220,'中国'),(428,'舞鶴断面'),(533,'敦賀断面'),(621,'最大'),(757,'佐久付近'),(950,'南東北'),(1150,'北東北'),(1331,'青森')]
cum=cumulative_trapezoid(w,s,initial=0)
with open(R/'data/honshu_width.csv','w',encoding='utf-8-sig',newline='') as f:
 writer=csv.writer(f);writer.writerow(['distance_km','center_lat','center_lon','left_lat','left_lon','right_lat','right_lon','left_km','right_km','width_km','clearance_radius_km_projected','cumulative_width_integral_km2'])
 for i in range(len(s)):writer.writerow([round(float(v[k][i]),6) for k in ['s','lat','lon','llat','llon','rlat','rlon','wl','wr','w','rad']]+[round(float(cum[i]),3)])
fs=[{'type':'Feature','properties':{'kind':'centerline'},'geometry':{'type':'LineString','coordinates':np.column_stack([v['lon'],v['lat']]).tolist()}}]
for i in range(len(s)):
 fs.append({'type':'Feature','properties':{'kind':'cross_section','distance_km':round(float(s[i]),3),'width_km':round(float(w[i]),3),'tag':{maxi:'max',mini:'min_all',imin:'min_interior',428:'maizuru',533:'tsuruga'}.get(i,'')},'geometry':{'type':'LineString','coordinates':[[float(v['llon'][i]),float(v['llat'][i])],[float(v['rlon'][i]),float(v['rlat'][i])]]}})
json.dump({'type':'FeatureCollection','features':fs},open(R/'data/honshu_transects.geojson','w'),ensure_ascii=False)
# map
fig,ax=plt.subplots(figsize=(10,9),dpi=175);fig.subplots_adjust(left=.055,right=.96,bottom=.12,top=.88)
ax.set_facecolor(sea);ax.fill(*xy.T,color=land,ec='#748D8E',lw=.7,zorder=1)
segs=np.stack([L[::12],Q[::12]],axis=1)
lc=LineCollection(segs,cmap='viridis',norm=Normalize(0,310),linewidths=.8,alpha=.7,zorder=2);lc.set_array(w[::12]);ax.add_collection(lc)
ax.plot(*p.T,color=ink,lw=1.1,zorder=3)
for i,c in [(mini,orange),(imin,orange),(428,blue),(533,blue),(maxi,'#A63D40')]:
 ax.plot([L[i,0],Q[i,0]],[L[i,1],Q[i,1]],lw=2.6,color=c,zorder=5);ax.scatter([L[i,0],Q[i,0]],[L[i,1],Q[i,1]],s=13,color=c,zorder=6)
def label(i,txt,offset,c):
 ax.annotate(txt,p[i],xytext=offset,textcoords='offset points',fontsize=10,color=c,weight='bold',arrowprops={'arrowstyle':'-','color':c,'lw':1},bbox={'boxstyle':'round,pad=.3','facecolor':'#FAFAF6','edgecolor':'none','alpha':.95},zorder=7)
label(maxi,'最大 303.5 km\n能登 − 遠州灘',(40,50),'#A63D40')
label(imin,'内陸区間 最小 37.8 km\n山口県',(-58,54),orange)
label(mini,'全標本 最小 15.9 km\n下関側',(-8,-43),orange)
label(428,'舞鶴 − 大阪湾 83.3 km',(-34,52),blue)
label(533,'敦賀 − 伊勢湾 92.5 km',(15,-50),blue)
x,y=np.array(fw.transform(*v['circle'][:2]))/1000
ax.scatter(x,y,color='#153C47',marker='*',s=85,zorder=8)
ax.annotate('最大内接円の中心\n佐久市付近',(x,y),xytext=(50,-34),textcoords='offset points',fontsize=9,arrowprops={'arrowstyle':'-','color':ink},zorder=8,bbox={'facecolor':'#FAFAF6','edgecolor':'none','alpha':.95})
ax.text(-555,220,'日本海',color='#749CA6',fontsize=15);ax.text(285,-380,'太平洋',color='#749CA6',fontsize=15)
ax.text(p[-1,0]+14,p[-1,1]+13,'青森',weight='bold')
ax.set_aspect('equal');ax.set_xlim(xy[:,0].min()-100,xy[:,0].max()+100);ax.set_ylim(xy[:,1].min()-95,xy[:,1].max()+45)
ax.set_xticks([]);ax.set_yticks([])
for sp in ax.spines.values():sp.set_visible(False)
# scale bar
x0=xy[:,0].min()-60;y0=xy[:,1].min()-57;ax.plot([x0,x0+100],[y0,y0],color=ink,lw=2);ax.text(x0+50,y0+10,'100 km',ha='center',fontsize=9)
cb=fig.colorbar(lc,ax=ax,fraction=.034,pad=.02,shrink=.68);cb.set_label('断面幅 (km)')
fig.text(.055,.953,'本州の幅を測る｜GIS断面地図',fontsize=23,weight='bold');fig.text(.057,.916,'下関から青森へ・約1 kmごとの断面計算（地図は約12 km間隔で表示）',fontsize=12,color=grey)
fig.text(.055,.056,'出典：国土地理院「地球地図日本」を加工（JapanPrefGeoJson経由）｜AEQD投影・WGS84測地距離',fontsize=9,color=grey)
fig.text(.055,.03,'幅は平滑化中心線に垂直な、本島外周までの連続した陸地断面。端部20 kmを除く値も併記。',fontsize=9,color=grey)
fig.savefig(R/'figures/honshu_width_map.png');plt.close(fig)
# river-like width graph, and true accumulated integral
fig,(a,b,c)=plt.subplots(3,1,figsize=(13,10),dpi=175,sharex=True,gridspec_kw={'height_ratios':[1.05,1.2,.8]})
fig.subplots_adjust(left=.09,right=.97,bottom=.12,top=.83,hspace=.35)
fig.text(.09,.953,'本州の太さを展開する',fontsize=24,weight='bold');fig.text(.09,.916,'中心線の距離を横軸にして、断面・左右の厚み・累積断面積を比較',fontsize=12,color=grey)
fig.text(.09,.884,f'中心線 {s[-1]:,.0f} km   ／   {len(s):,}断面   ／   最大 {w[maxi]:.1f} km   ／   内陸区間最小 {w[imin]:.1f} km',fontsize=11,color=teal,weight='bold')
for ax in (a,b,c):
 ax.set_xlim(0,s[-1]);ax.grid(axis='y',color='#DCE4E1',lw=.7);ax.set_axisbelow(True)
 ax.axvspan(0,20,color='#B4C0BF',alpha=.26);ax.axvspan(s[-1]-20,s[-1],color='#B4C0BF',alpha=.26)
a.fill_between(s,0,w,color='#A7C7CB',alpha=.6);a.plot(s,w,color=teal,lw=1.5);a.set_ylabel('全幅 (km)');a.set_ylim(0,350);a.set_title('01  海岸から海岸までの断面幅',loc='left',weight='bold')
for i,txt,col,delta in [(mini,'15.9',orange,(5,-5)),(imin,'37.8',orange,(13,12)),(428,'83.3',blue,(-20,22)),(533,'92.5',blue,(8,16)),(maxi,'303.5','#A63D40',(8,6))]:
 a.scatter(s[i],w[i],s=23,color=col,zorder=5);a.annotate(txt,(s[i],w[i]),xytext=delta,textcoords='offset points',fontsize=9,color=col,weight='bold',arrowprops={'arrowstyle':'-','color':col,'lw':.75})
b.fill_between(s,0,v['wl'],color='#367C89',label='左側（概ね日本海側）');b.fill_between(s,0,-v['wr'],color='#B9CFE0',label='右側（概ね太平洋・瀬戸内海側）');b.axhline(0,color=ink,lw=1);b.set_ylabel('中心線からの距離 (km)');b.legend(loc='lower right',frameon=False,ncol=2,fontsize=9);b.set_title('02  本州を一本の帯に展開（左右の幅の積み上げ）',loc='left',weight='bold');b.set_ylim(-190,200)
c.fill_between(s,0,cum/10000,color='#D5E4DF');c.plot(s,cum/10000,color=ink,lw=2);c.set_ylabel('累積 (万 km²)');c.set_title('03  断面幅 × 中心線距離の累積積分（実面積とは異なる）',loc='left',weight='bold');c.set_ylim(0,24);c.annotate(f'{cum[-1]/10000:.2f} 万 km²',(s[-1],cum[-1]/10000),xytext=(-5,10),textcoords='offset points',ha='right',color=ink,weight='bold')
c.set_xticks([0,200,400,600,800,1000,1200,s[-1]],['下関\n0','200','400','600','800','1000','1200','青森\n1,331'])
c.set_xlabel('中心線に沿う距離 (km)')
fig.text(.09,.023,'出典：国土地理院「地球地図日本」を加工｜端部20 kmは灰色。曲がった中心線の法線なので左右の対応は局所的。',fontsize=9,color=grey)
fig.savefig(R/'figures/honshu_width_profile.png');plt.close(fig)
