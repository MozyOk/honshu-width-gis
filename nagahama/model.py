"""Run from this directory with Python 3.10+. No network required."""
import csv,math
from pathlib import Path
def read(name):
 with open(name,encoding='utf8') as f:return list(csv.DictReader(f))
od=read('od.csv')
def market(partners=('愛知県','三重県')):
 return sum(float(r['in_t'])+float(r['out_t']) for r in od if r['partner'] in partners and r['item'] in ('金属機械工業品','林産品','軽工業品'))
# survey labels before 2005, then previous fiscal year; Mt, or prefecture in tonnes
nat={1975:2510,1980:3070,1985:3060,1990:3610,1995:3560,2000:3300,2004:3060}
level={y:v/3060*34211374 for y,v in nat.items()}
level.update({2009:29864674.844,2014:28359775.324,2020:28536262.54,2024:28536262.54*2226/2320,2026:28536262.54*2226/2320})
def interp(d,y):
 a=max(i for i in d if i<=y);b=min(i for i in d if i>=y)
 return d[a] if a==b else d[a]+(d[b]-d[a])*(y-a)/(b-a)
def shocks(ip):
 nodes={i:ip[i] for i in level if i in ip}
 return {y:round(ip[y]/interp(nodes,y),6) if y<=2020 else 1 for y in range(1975,2027)}
if Path('ip.csv').exists():
 sh=shocks({int(r['year']):float(r['ip']) for r in read('ip.csv')})
 Path('cycle.csv').write_text('year,cycle\n'+''.join(f'{y},{x}\n' for y,x in sh.items()))
cycle={int(r['year']):float(r['cycle']) for r in read('cycle.csv')}
def run(pool,share=.068,rate=.30,fixed=36e6,margin=1000,base=market(),delay=1992,road=.8):
 rows=[]
 for y in range(1975,2027):
  local=base*share*interp(level,y)/level[2020]*cycle[y]
  accessible=local*(.65 if y<1984 else .75 if y<1988 else .85 if y<1992 else .95 if y<1997 else 1)
  r=(rate if pool and y>=delay else .08)*(road if y>=1980 else 1)*(1.1 if y>=2024 else 1)
  q=accessible*r*{1994:.80,2000:.97,2002:.90}.get(y,1)
  history=[i[2] for i in rows[-2:]]+[q]
  active=sum(history)/len(history)*margin>=fixed
  tons=q if active else 0
  rows.append([y,local,q,tons,math.ceil(tons/800),tons*margin-fixed if active else 0])
 return rows
if __name__=='__main__':
 print('base',market())
 a,b=run(True),run(False)
 with open('years.csv','w') as f:
  w=csv.writer(f);w.writerow('year local_proxy_t pooled_offer_t pooled_t calls pooled_net_yen separate_offer_t separate_t actual_canal_t'.split())
  for x,z in zip(a,b):w.writerow([round(t) for t in x]+[round(z[2]),round(z[3]),0])
 for x in a:
  if x[0] in (1975,1980,1990,1992,1993,1994,1995,1997,2000,2002,2007,2009,2010,2020,2023,2024,2026):print(*map(round,x))
 print('threshold',36e3/a[-1][2]*.30,'sum',sum(i[3] for i in a),'bmax',max(i[2] for i in b))
 with open('sensitivity.csv','w') as f:
  w=csv.writer(f);w.writerow(['share','rate','annual_fixed_yen','years_active','tons2026'])
  for s in [.04,.068,.095]:
   for r in [.08,.2,.3,.4]:
    for c in [24e6,36e6,48e6]:
     t=run(True,s,r,c);w.writerow([s,r,int(c),sum(i[3]>0 for i in t),round(t[-1][3])])
 assert len(a)==52 and run(True,rate=.08)==b
