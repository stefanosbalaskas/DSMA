"""Run from the directory containing all twelve R outputs."""
import glob,sys,platform
import numpy as np
import pandas as pd
import scipy
from scipy import stats
print(platform.python_version(),scipy.__version__,np.__version__,pd.__version__)
def read(prefix):
    files=sorted(glob.glob(prefix+"[0-9]*.csv"))
    assert len(files)==12
    return pd.concat([pd.read_csv(x) for x in files],ignore_index=True)
d=read("trial")
a=read("contrast")
assert len(d)==d.seed.nunique()==4800 and len(a)==14400 and a.seed.nunique()==4800
assert d.groupby(["design","truth","n"]).size().eq(200).all()
assert a.groupby(["design","delta","n","method"]).size().eq(400).all()
assert d.high.count()==480 and a.lo.le(a.hi).all()
def vals(s):
    return d[[s+str(i) for i in [1,2,3]]].to_numpy()
def check(x,y):
    np.testing.assert_allclose(x,y,atol=1e-7,rtol=1e-8)
loss=vals("loss")
cv=vals("cv")
assert np.isfinite(loss).all() and np.isfinite(cv).all()
check(2**vals("ll").argmax(1),d.AIC)
check(2**cv.argmin(1),d.CV)
def rule(gap=.05,stable=True):
    ok=(vals("ks")<=.15)&(vals("tail")<=.5)
    if stable: ok &= vals("pass")>=.5
    best=np.where(ok,cv,np.inf).min(axis=1)
    bits=(ok & (cv<=best[:,None]+gap))@[1,2,4]
    return np.where((vals("valid")<31.2).any(1),-1,bits)
for m,v in dict(DSMA=rule(),NoStability=rule(stable=False),Exact=rule(0),Wide=rule(.1)).items():
    check(d[m],v)
u=np.linspace(0,2,1001)
s=u*(3+u)**2
curves=[np.array([[0,3]]),np.c_[s,(1+u)**4+2*(1+u)**3+3*(1+u)**2-3],np.c_[s,3+1.5*s]]
rep=[]
for path in sorted(glob.glob("*train.csv")):
    seed=int(path[:-9])
    r=d.loc[d.seed==seed].iloc[0]
    x=pd.read_csv(path).value.to_numpy()
    y=pd.read_csv(str(seed)+"test.csv").value.to_numpy()
    assert len(x)==r.n and len(y)==2048
    pt=np.array([stats.skew(x)**2,stats.kurtosis(x,fisher=False)])
    check(r.CF,2**np.argmin([np.linalg.norm(c-pt,axis=1).min() for c in curves]))
    for j,f in enumerate([stats.norm,stats.lognorm,stats.gamma],1):
        p=f.fit(x,**({} if j==1 else {"floc":0}))
        fit=f(*p)
        for key,z in dict(ll=fit.logpdf(x).sum(),ks=stats.kstest(x,fit.cdf).statistic,
          loss=-fit.logpdf(y).mean(),tail=max(abs(np.quantile(x,[.05,.95])-fit.ppf([.05,.95])))/x.std(ddof=1)).items():
            ref=r[key+str(j)]
            check(ref,z)
            rep.append([seed,j,key,ref,z,z-ref])
assert len(rep)==1152
pd.DataFrame(rep,columns=["seed","family","metric","R","Python","difference"]).to_csv("independent.csv",index=False)
print("CHECK29 4800 trials x 6 decisions, 96 fixtures, 288 refits, 1152 continuous checks")
truth=d.truth.map(dict(norm=1,lnorm=2,gamma=4,mixture=0)).to_numpy()
def summarize(frame,groups,metrics,path):
    out=[]
    for key,g in frame.groupby(groups):
        row=dict(zip(groups,key))
        row["trials"]=len(g)
        for k in metrics:
            x=g[k].dropna().astype(float)
            row[k]=x.mean()
            row[k+"_n"]=len(x)
            row[k+"_se"]=x.sem()
        out.append(row)
    pd.DataFrame(out).to_csv(path+".csv",index=False)
d["CVSet"]=((cv<=cv.min(1)[:,None]+.05)@[1,2,4])
frames=[]
for method in ["CF","AIC","CV","DSMA","Rows","NoStability","Exact","Wide","CVSet"]:
    b=d[method].astype(int).to_numpy()
    mask=(np.maximum(b,0)[:,None]&[1,2,4])>0
    size=mask.sum(1)
    hit=(np.maximum(b,0)&truth)>0
    z=d[["seed","design","truth","n"]].copy()
    z["method"]=method
    z["retained"]=np.where(truth>0,hit,np.nan)
    z["exact"]=np.where(truth>0,hit&(size==1),np.nan)
    z["wrong_single"]=np.where(truth>0,~hit&(size==1),np.nan)
    z["empty"]=b==0
    z["unresolved"]=b<0
    z["multiple"]=size>1
    z["size"]=size
    z["regret"]=np.where(size>0,(loss*mask).sum(1)/np.maximum(size,1)-loss.min(1),np.nan)
    z["change"]=np.where((method=="DSMA")&d.high.notna(),d.high!=b,np.nan)
    frames.append(z)
f=pd.concat(frames,ignore_index=True)
measures=list(f.columns[5:])
keys=["design","truth","n"]
summarize(f,keys+["method"],measures,"selection")
pair=[]
for z in frames:
    diff=z.copy()
    for col in measures: diff[col]=frames[3][col].astype(float)-z[col].astype(float)
    pair.append(diff)
summarize(pd.concat(pair),keys+["method"],measures,"paired")
for lab,group in [("in",f[f.truth!="mixture"]),("out",f[f.truth=="mixture"])]:
    for m,g in group.groupby("method"):
        print("RESULT29",lab,m,*[round(g[k].mean(),5) for k in measures])
for name,g in f[(f.method=="DSMA")].groupby("truth"):
    print("RESULT29 truth",name,*[round(g[k].mean(),5) for k in measures])
a["coverage"]=(a.lo<=a.delta)&(a.hi>=a.delta)
a["positive"]=a.lo>0
a["exclude_zero"]=(a.lo>0)|(a.hi<0)
a["width"]=a.hi-a.lo
m=["coverage","positive","exclude_zero","width"]
summarize(a,["design","n","delta","method"],m,"intervals")
base=a[a.method=="Design"].set_index("seed")
for name,g in a.groupby(["design","delta","method"]):
    print("RESULT29 effect",*name,*[round(g[k].mean(),5) for k in m])
for k in m: a[k]=a.seed.map(base[k]).astype(float)-a[k].astype(float)
summarize(a,["design","n","delta","method"],m,"paired_intervals")
for k in ["CF","AIC","CV","CVSet","Rows","NoStability"]:
    for met in ["retained","wrong_single","regret"]:
        g=f[f.truth!="mixture"].pivot(index=["design","truth","n","seed"],columns="method",values=met)
        dif=(g.DSMA-g[k]).dropna()
        gr=dif.groupby(level=[0,1,2])
        print("DELTA29",k,met,len(dif),gr.mean().mean(),np.linalg.norm(gr.sem())/len(gr))
print("RESULT29 complete",measures)
