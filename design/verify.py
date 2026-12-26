# Run from repository root with original qualification ZIPs under data/
from pathlib import Path
import zipfile,hashlib,ast,csv,gzip,io,re,itertools,collections,math
def table(name,cols):
 f=open('design/'+name+'.csv','w',newline='',encoding='utf8')
 w=csv.writer(f);w.writerow(cols.split());return w
w=table('sources','archive member bytes sha256 static_check')
a=table('archives','file bytes sha256 entries')
seen=set()
for f in sorted(Path('data').glob('*.zip')):
 z=zipfile.ZipFile(f)
 h=hashlib.sha256(f.read_bytes()).hexdigest()
 a.writerow([f.name,f.stat().st_size,h,len(z.namelist())])
 for n in z.namelist():
  if not n.lower().endswith(('.r','.py','.stan','.cpp','.rmd','.ipynb','.jl','.c','.rscript')):continue
  b=z.read(n);s='present'
  if n.endswith('.py'):
   try:ast.parse(b);s='parsed'
   except Exception as e:s=str(e)
  d=hashlib.sha256(b).hexdigest();seen.add(d);w.writerow([f.name,n,len(b),d,s])
 if '_v30_' in f.name:
  assert h=='0a66f8e6ebc0895a6d964c80f270c40006f5b9d09a6ee9b8caa86e0dd0c95b5f'
  rows=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=z.open('results/frozen_scores.csv.gz')))))
print(len(seen),len(rows))
w=table('checks','dataset split target n gain iid_low iid_high union_low union_high')
for ds,split,truth in [('eye','participant',.0741),('eye','crossed',.0291),('eye','block',-.1522),('movie','crossed',.0456)]:
 r=[x for x in rows if x['dataset']==ds and x['regime'].startswith(split)]
 counts=collections.Counter(x['person'] for x in r)
 for target in ['row','person']:
  weights=[1/len(r) if target=='row' else 1/(len(counts)*counts[x['person']]) for x in r]
  gain=[float(x['gain1']) for x in r];m=sum(t*y for t,y in zip(weights,gain))
  bins=collections.Counter();v=0
  for x,t,y in zip(r,weights,gain):
   u=t*(y-m);v+=u*u
   ids=['p'+x['person']]+sorted('i'+x[k] for k in ('item1','item2') if x[k]!='-1')
   for j in range(1,len(ids)+1):
    for key in itertools.combinations(ids,j):bins[key]+=u
  vu=sum((-1)**(len(k)+1)*u*u for k,u in bins.items())
  ci=lambda v:[m+i*1.95996398454*math.sqrt(v) for i in [-1,1]] if v>=0 else ['invalid']*2
  w.writerow([ds,split,target,len(r),m,*ci(v),*ci(vu)])
  if target=='row':assert abs(m-truth)<.000051,(m,truth)
