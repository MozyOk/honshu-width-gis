"""Optional rebuild of OD input with openpyxl."""
from urllib.request import urlopen
from io import BytesIO
import openpyxl, csv, hashlib,sys
raw=open(sys.argv[1],'rb').read() if len(sys.argv)>1 else urlopen('https://www.e-stat.go.jp/stat-search/file-download?statInfId=000040040997&fileKind=0').read()
assert hashlib.sha256(raw).hexdigest()=='d29ab1f380c5c9b1af419d291e8fd5ff8a2aaacbad61bc1e29e7c55b91a50814'
with open('od.csv','w',encoding='utf8') as f:
 w=csv.writer(f)
 w.writerow(['item','partner','out_t','in_t'])
 for s in openpyxl.load_workbook(BytesIO(raw),data_only=True):
  a=list(s.values)
  assert a[27][0]==a[1][25]=='滋賀県'
  for i in [15,16,17,18,23,24]:
   assert a[i+2][0]==a[1][i]
   w.writerow([s.title,a[1][i],a[27][i],a[i+2][25]])
