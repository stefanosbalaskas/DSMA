"""Run in the pooled validation directory. Save every decision and its denominator."""
import sys,glob,platform
import pandas as pd
import numpy as np
import scipy
from scipy import stats
print(platform.python_version(),np.__version__,pd.__version__,scipy.__version__)
def read(p):
    return pd.concat([pd.read_csv(x) for x in sorted(glob.glob(p+'*.csv'))],ignore_index=True)
def check(a,b): np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-7)
def summary(d,by,cols,out):
    rows=[]
    for key,g in d.groupby(by):
        row=dict(zip(by,key if isinstance(key,tuple) else (key,)))
        for k in cols:
            v=g[k].dropna().astype(float)
            row[k]=v.mean()
            row[k+'_n']=len(v)
            row[k+'_se']=v.sem()
        rows.append(row)
    pd.DataFrame(rows).to_csv(out+'.csv',index=False)
d=read("screen")
assert len(d)==d.seed.nunique()==5400 and d.groupby(['task','mode','n']).size().eq(150).all()
def mat(p): return d[[p+str(i) for i in [1,2,3]]].to_numpy()
cv=mat("cv")
assert np.isfinite(cv).all()
ok=(mat("ks")<=.15)&(mat("tail")<=.5)&(mat("pass")>=.5)
best=np.where(ok,cv,np.inf).min(axis=1)
for k,h in [('strict',.02),('default',.05),('wide',.10)]:
    check(d[k],np.where((mat("valid")<79.2).any(1),-1,(ok&(cv<=best[:,None]+h))@[1,2,4]))
check(d.aic,2**mat("ll").argmax(axis=1))
rep=[]
for path in sorted(glob.glob("x[0-9]*.csv")):
    seed=int(path[1:-4])
    r=d.loc[d.seed==seed].iloc[0]
    x=pd.read_csv(path).x.to_numpy()
    y=pd.read_csv("y%d.csv"%seed).y.to_numpy()
    for i,f in enumerate([stats.norm,stats.lognorm,stats.gamma],1):
        m=f(*f.fit(x,**({} if i==1 else {"floc":0})))
        for key,z in dict(ll=m.logpdf(x).sum(),ks=stats.kstest(x,m.cdf).statistic,
          loss=-m.logpdf(y).mean(),tail=max(abs(np.quantile(x,[.05,.95])-m.ppf([.05,.95])))/x.std(ddof=1)).items():
            ref=r[key+str(i)]
            check(ref,z)
            rep.append([seed,i,key,ref,z,z-ref])
assert len(rep)==936
pd.DataFrame(rep,columns=['seed','family','metric','R','Python','difference']).to_csv("refits.csv",index=False)
print("CHECK30 5400 x 4 screens and AIC checks, 936 refit metrics")
bits=np.array([1,2,4])
def mask(code): return (np.maximum(np.asarray(code),0)[:,None]&bits)>0
size=mask(d.default).sum(1)
d["CVset"]=((cv<=cv.min(1)[:,None]+.05)@bits)
d["matched"]=((cv.argsort(axis=1,kind="stable").argsort(axis=1)<size[:,None])@bits)
assert np.all(mask(d.matched).sum(1)==size)
target=np.where(d.task<=3,2**(d.task-1),0)
frames=[]
for method in ['default','strict','wide','aic','CVset','matched']:
    s=d[['seed','task','name','mode','n']].copy()
    s['method']=method
    b=d[method].to_numpy()
    keep=mask(b)
    size=keep.sum(1)
    hit=(np.maximum(b,0)&target)>0
    s["inside"]=target>0
    s["retained"]=np.where(target>0,hit,np.nan)
    s["wrong"]=np.where(target>0,~hit&(size==1),np.nan)
    s["empty"]=b==0
    s["unresolved"]=b<0
    s["size"]=size
    s["regret"]=np.where(size>0,(mat("loss")*keep).sum(1)/np.maximum(size,1)-mat("loss").min(1),np.nan)
    for penalty in [.05,.25,.5]:
        s["cost"+str(penalty)]=np.where(target>0,np.where(size==0,.5,(~hit).astype(float)+penalty*(size-1)),np.nan)
    frames.append(s)
f=pd.concat(frames,ignore_index=True)
measures=list(f.columns[7:])
summary(f,["name","mode","n","method"],measures,"selection30")
summary(f,["inside","method"],measures,"pooled30")
pairs=[]
for s in frames[1:]:
    z=s.copy()
    for k in measures:z[k]=frames[0][k].astype(float)-s[k].astype(float)
    pairs.append(z)
summary(pd.concat(pairs),["name","mode","n","method"],measures,"paired30")
for k in ["retained","cost0.25","regret"]:
    for z in pairs:
        g=z[z.inside].groupby(["name","mode","n"])[k]
        print("DELTA30",k,z.method.iloc[0],g.mean().mean(),np.linalg.norm(g.sem())/len(g))
for m,g in f[f.inside].groupby('method'):
    print("RESULT30",m,*[round(g[k].mean(),6) for k in measures])
for name,g in f[f.method=="default"].groupby('name'):
    print("MARGIN30",name,*[round(g[k].mean(),6) for k in measures])
q=read("assignment")
assert len(q)==6000 and (q.m>=q.h).all()
for k in ['maximum','greedy','observed']:q[k]=q[k]-q.full
summary(q,['informative'],['maximum','greedy','observed','m','h'],"bias30")
for t,g in q.groupby('informative'):print('RESULT30 assignment',t,*[round(g[k].mean(),5) for k in ['maximum','greedy','observed','m','h']])
sc=read("scale-")
assert len(sc)==36 and sc.host.nunique()==2
for k,g in sc.groupby(["host","n","B"]):
    if k[2]==199: print("SCALE30",k,g.sec.median(),g.peak_MiB.max(),g.object_bytes.median())
o=read("outer-").sort_values("id")
p=read("pivots-").sort_values("id")
assert len(o)==o.id.nunique()==len(p)==4000
check(o.id,p.id)
for r,z in zip(o.itertuples(),p.to_numpy()[:,1:]):
    if not r.report: continue
    z=z[np.isfinite(z)]
    assert len(z)==r.valid==99-r.failed
    for v,ref in [(0,r.p),(.5,r.powerp)]:
        check((1+sum(abs(z)>=abs((r.estimate+v)/r.se)))/(1+len(z)),ref)
    low,high=r.estimate-r.se*np.quantile(z,[.975,.025])
    assert (low<=0<=high)==r.covered
o["available"]=o.report
o["returned_cover"]=o.report & o.covered.eq(True)
o["reject"]=(o.p<.05).where(o.report)
o["shift"]=(o.powerp<.05).where(o.report)
o["usable"]=o.report & o.nonconverged.eq(False)
o["usable_cover"]=o.usable & o.covered.eq(True)
o["conditional"]=o.covered.where(o.usable)
cols=['fit','available','singular','nonconverged','returned_cover','reject','shift','usable','usable_cover','conditional','failed','boundary']
summary(o,['slope'],cols,"calibration30")
for k,g in o.groupby("slope"):
    assert len(g)==2000
    print("RESULT30 slope",k,*[round(g[c].astype(float).mean(),6) for c in cols])
print('CHECK30',o.report.sum(),'reported experiments',o.valid.sum(),'valid pivots',o.failed.sum(),'invalid')
print('ORDER30',measures,cols)
