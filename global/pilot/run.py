from pathlib import Path
import sys,csv,gzip,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R.parent/'src'))
from analyze import robust_calc,FEATURES
def one(f):
 p=f['properties']
 try:
  m,w,*_=robust_calc(np.array(f['geometry']['coordinates'][0]),p,100)
  return [p['id'],p['name'],len(f['geometry']['coordinates'][0])-1,m['area_km2'],m['resolution'],*[m[k] for k in FEATURES],*w]
 except Exception as e:return [p['id'],str(e)]
if __name__=='__main__':
 fs=json.load(gzip.open(R/'all.gz'))['features']
 with ProcessPoolExecutor(4) as pool,open(R/'width.csv','w') as out,open(R/'fail.csv','w') as bad:
  writer=csv.writer(out);writer.writerow(['id','name','vertices','area','resolution',*FEATURES,*range(101)])
  for row in pool.map(one,fs,chunksize=5):
   if len(row)==2:csv.writer(bad).writerow(row)
   else:writer.writerow([round(x,6) if isinstance(x,float) else x for x in row])
