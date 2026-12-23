#!/usr/bin/env python3
"""Package raw transects in independent CSV gzip shards, plus alternate profiles."""
from pathlib import Path
import gzip,itertools
R=Path(__file__).resolve().parents[1]/'data'
p=R/'transects';p.mkdir(exist_ok=True)
for path in p.glob('part-*.csv.gz'):path.unlink()
n=0
with gzip.open(R/'global_transects.csv.gz','rt',newline='') as f:
    header=f.readline()
    for i in itertools.count(1):
        lines=list(itertools.islice(f,7500))
        if not lines:break
        (p/f'part-{i:02}.csv.gz').write_bytes(gzip.compress((header+''.join(lines)).encode(),mtime=0))
        n+=len(lines)
print('Packaged transects:',n)
for s in ['_pca','_grid250','_10m']:
    path=R/f'global_profiles{s}.csv'
    if path.exists():(R/(path.name+'.gz')).write_bytes(gzip.compress(path.read_bytes(),mtime=0))
