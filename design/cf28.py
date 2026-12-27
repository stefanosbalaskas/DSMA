import csv, itertools, math
import numpy as np
from scipy import stats, optimize
def rows(s):
    with open(s+".csv") as f: return list(csv.DictReader(f))
def vec(s,k): return np.array([float(r[k]) for r in rows(s)])
checks=[]
def verify(test,v,ref,tol=1e-8):
    err=abs(float(v)-ref)
    assert np.isfinite(err) and err<tol,(test,v,ref,err)
    checks.append((test,v,ref,err,tol))
x,y=vec("x","x"),vec("y","y")
for r in rows("lmom"):
    trim=int(r["trim"])
    L=[]
    for j in range(1,5):
        sets=np.array(list(itertools.combinations(sorted(x),j+2*trim)))
        w=[(-1)**k*math.comb(j-1,k) for k in range(j)]
        v=np.mean(sets[:,trim:trim+j]@w[::-1])/j
        L.append(v)
        verify("L"+str(j)+"trim"+str(trim),r["L"+str(j)],v)
    for k in [3,4]: verify("tau"+str(k)+"trim"+str(trim),r["tau"+str(k)],L[k-1]/L[1])
r=rows("distance")[0]
verify("W1",r["wasserstein"],stats.wasserstein_distance(x,y))
verify("energy",r["energy"],stats.energy_distance(x,y))
verify("KS",r["KS"],stats.ks_2samp(x,y).statistic)
for r in rows("quantiles"):
    p=float(r["prob"])
    verify("delta"+str(p),r["difference"],np.quantile(x,p)-np.quantile(y,p))
for r in rows("tails"):
    p=float(r["prob"])
    l,h=np.quantile(x,[1-p,p])
    for key,v in dict(low=l,high=h,below=sum(x<l),above=sum(x>h),lower_mean=x[x<=l].mean(),upper_mean=x[x>=h].mean()).items():
        verify(key+str(p),r[key],v)
r=rows("shape")[0]
q=np.quantile(x,np.arange(1,8)/8)
for key,v in dict(skew=stats.skew(x),skew2=stats.skew(x)**2,kurtosis=stats.kurtosis(x,fisher=False),bowley=(q[5]+q[1]-2*q[3])/(q[5]-q[1]),moors=(q[6]-q[4]+q[2]-q[0])/(q[5]-q[1])).items():
    verify(key,r[key],v)
def dist(z,f):
    m=z.mean()
    if f=="norm": return stats.norm(m,z.std())
    if f=="lnorm": return stats.lognorm(np.log(z).std(),scale=np.exp(np.log(z).mean()))
    if f=="gamma": return stats.gamma(*stats.gamma.fit(z,floc=0))
    if f=="exp": return stats.expon(scale=m)
    if f=="weibull": return stats.weibull_min(*stats.weibull_min.fit(z,floc=0,optimizer=lambda fun,x0,args,disp:optimize.fmin(fun,x0,args=args,disp=0,xtol=1e-11,ftol=1e-10)))
    if f=="pois": return stats.poisson(m)
    if f=="geom": return stats.geom(1/(1+m),loc=-1)
    def loss(a): return -stats.nbinom.logpmf(z,a,a/(a+m)).sum()
    a=optimize.minimize_scalar(loss,bounds=(.001,1000),method="bounded").x
    return stats.nbinom(a,a/(a+m))
for nm in ["faithful","sleep","pen","counts"]:
    d=rows(nm)
    z=vec(nm,"y")
    splits=rows(nm+"-split")
    folds=[]
    seen=np.zeros(len(z))
    for k in sorted(set(r["fold"] for r in splits)):
        tr,te=[np.array([int(r["row"])-1 for r in splits if r["fold"]==k and r[t]=="TRUE"]) for t in ("train","test")]
        assert len(tr) and not set(tr)&set(te)
        for key in ("person","item"):
            if key in d[0]: assert not {d[i][key] for i in tr}&{d[i][key] for i in te}
        folds.append((tr,te))
        seen[te]+=1
    assert np.all(seen==1)
    for r in rows(nm+"-evidence"):
        f=r["family"]
        value=0
        for tr,te in folds:
            fit=dist(z[tr],f)
            value-=(fit.logpmf(z[te]) if nm=="counts" else fit.logpdf(z[te])).sum()
        verify(nm+"-loss-"+f,r["logloss"],value/len(z),1e-5)
    for r in rows(nm+"-shape"):
        name=r["measure"]
        a=np.array([float(b[name]) for b in rows(nm+"-cloud") if b[name]!="NA"])
        verify(nm+name+"valid",r["valid"],len(a))
        for key,p in [("low",.025),("high",.975)]: verify(nm+name+key,r[key],np.quantile(a,p))
    if nm=="sleep":
        X=np.c_[np.ones(len(z)),vec(nm,"day")]
        for r in rows("sleep-effects"):
            f=r["method"]
            def model(tr):
                A,b=X[tr],z[tr]
                beta=np.linalg.lstsq(A,b if f=="norm" else np.log(b),rcond=None)[0]
                if f in ("gamma","inverse"):
                    t=1 if f=="gamma" else 2
                    def eq(v):
                        mu=np.exp(A@v)
                        return A.T@((b-mu)/mu**t)
                    beta=optimize.root(eq,beta).x
                    assert np.max(abs(eq(beta)))<1e-6
                factor=np.mean(b/np.exp(A@beta)) if f=="lnorm" else 1
                return lambda M:M@beta if f=="norm" else np.exp(M@beta)*factor
            calc=model(np.arange(len(z)))
            verify(f+"-effect",r["estimate"],np.diff(calc(np.array([[1,0],[1,5]])))[0],.003)
            draws=vec("effects",f)
            for key,prob in [("low",.025),("high",.975)]:
                verify(f+"-interval-"+key,r[key],np.quantile(draws,prob))
            pred=np.empty(len(z))
            for tr,te in folds: pred[te]=model(tr)(X[te])
            for i,(p,v) in enumerate(zip(vec("predictions",f),pred)): verify(f+str(i),p,v,.003)
            verify(f+"-RMSE",r["rmse"],np.sqrt(np.mean((pred-z)**2)),.003)
with open("verification.csv","w") as f:
    w=csv.writer(f)
    w.writerow(["test","R","Python","difference","tolerance"])
    w.writerows(checks)
assert len(checks)==919
print("CHECK28",len(checks))
