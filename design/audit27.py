import csv,numpy as np
from scipy.optimize import root
def read(n):
    with open(n+".csv") as f: return list(csv.DictReader(f))
checks=[]
def verify(label,r,y,tol=1e-6):
    diff=abs(float(r)-y)
    assert diff<tol,(label,r,y,diff)
    checks.append((label,r,y,diff,tol))
for nm in ("cars","counts"):
    a=np.loadtxt(nm+".csv",delimiter=",",skiprows=1)
    y,X,group=a[:,0],np.c_[np.ones(len(a)),a[:,1:-1]],a[:,-1]
    def fit(ix):
        m,v=X[ix],y[ix]
        if nm=="cars": return np.linalg.lstsq(m,v,rcond=None)[0]
        sol=root(lambda b:m.T@(np.exp(m@b)-v),np.linalg.lstsq(m,np.log(v),rcond=None)[0],tol=1e-11)
        assert np.max(abs(sol.fun))<1e-6
        return sol.x
    b=fit(np.arange(len(y)))
    eta=X@b
    mu=eta if nm=="cars" else np.exp(eta)
    res=y-mu if nm=="cars" else (y-mu)/np.sqrt(mu)
    data=read(nm+"-res")
    assert len(data)==len(y)
    for k,r in enumerate(data):
        verify(nm+"-fit"+str(k),r["fitted"],mu[k],1e-5)
        verify(nm+"-res"+str(k),r["residual"],res[k],1e-5)
    for key,ids in [("rows",np.arange(len(y))+1),("groups",group)]:
        rows=read(nm+"-"+key)
        assert len(rows)==len(set(ids))
        for r in rows:
            est=fit(ids!=int(r["unit"]))[1]
            verify(nm+key+r["unit"],r["estimate"],est)
            verify(nm+key+"delta"+r["unit"],r["change"],est-b[1])
sl=read("sleep")
people=read("people")
assert len(people)==18
for r in people:
    # Balanced common time grid gives the same slope as within-person OLS.
    t,y=np.array([(float(s["Days"]),float(s["Reaction"])) for s in sl if s["Subject"]!=r["unit"]]).T
    assert len(t)==170
    verify("person"+r["unit"],r["estimate"],(t-t.mean())@y/np.sum((t-t.mean())**2))
with open("verification.csv","w") as f:
    w=csv.writer(f)
    w.writerow(["test","R","Python","difference","tolerance"])
    w.writerows(checks)
print("CHECK27",len(checks))
