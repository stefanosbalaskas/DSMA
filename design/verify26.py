import csv, numpy as np,sys
from scipy import stats, optimize, linalg, sparse
from pathlib import Path
def read(name):
    with open(name) as f: return list(csv.DictReader(f))
checks=[]
def verify(label,x,y,tol=1e-8):
    delta=abs(float(x)-y)
    assert np.isfinite(delta) and delta<=tol,(label,x,y,delta,tol)
    checks.append((label,x,y,delta,tol))
if sys.argv[1]=="grid":
    edges=read("edges.csv")
    gain=0
    for g in range(1,81):
        rows=[r for r in edges if int(r["id"])==g]
        a=np.zeros((int(rows[0]["n"]),int(rows[0]["m"])))
        for r in rows: a[int(r["i"])-1,int(r["j"])-1]=1
        n,m=a.shape
        i,j=np.indices((n,m))
        block=np.array([[1,0,1,1],[0,1,1,0],[1,1,0,0],[1,0,0,0]])
        expected={"balanced":np.ones_like(a),"uneven":(i+2*j+3)%5!=0,
            "sparse":((i//4)%((m+3)//4)==j//4)*block[i%4,j%4],
            "severe":(i<2)|(j==0)|((i+3*j+4)%17==0)}
        np.testing.assert_array_equal(a,expected[rows[0]["pattern"]])
        size=sum(sparse.csgraph.maximum_bipartite_matching(sparse.csr_matrix(a))>=0)
        verify("max_"+str(g),rows[0]["maximum"],size,0)
        gain+=int(rows[0]["greedy"])<size
    print("IMPROVED26",gain,"of 80")
    for nm in ("sleep","pen"):
        rows=read(nm+".csv")
        y,x,i,j=np.array([[float(r[key]) for key in ("y","x","i","j")] for r in rows]).T
        X=np.c_[np.ones(len(y)),x] if nm=="sleep" else np.ones((len(y),1))
        mats=[np.eye(len(y)),(i[:,None]==i)]
        if nm=="pen": mats.append(j[:,None]==j)
        def reml(theta,output=False):
            V=sum(w*m for w,m in zip(np.exp(theta),mats))
            C=linalg.cho_factor(V)
            W=linalg.cho_solve(C,X)
            info=X.T@W
            beta=np.linalg.solve(info,W.T@y)
            e=y-X@beta
            if output: return beta[-1],np.sqrt(np.linalg.inv(info)[-1,-1])
            return 2*np.log(np.diag(C[0])).sum()+np.linalg.slogdet(info)[1]+e@linalg.cho_solve(C,e)
        opt=optimize.minimize(reml,np.zeros(len(mats)),method="Nelder-Mead",options={"maxiter":2000,"xatol":1e-8})
        assert opt.success
        b,se=reml(opt.x,True)
        tests=read(nm+"-tests.csv")
        verify(nm+" beta",tests[0]["estimate"],b,1e-5)
        verify(nm+" SE",tests[0]["se"],se,1e-3)
        if nm=="sleep":
            for t in tests[1:]: verify(nm+t["method"],t["df"],161,.01)
        print("REML26",nm,b,se)
else:
    for r in read("trials.csv"):
        piv=np.array([float(d["pivot"]) for d in read("draw-"+r["k"]+".csv") if d["pivot"]!="NA"])
        verify("valid"+r["k"],r["valid"],len(piv),0)
        for key,delta in [("p",0),("powerp",.5)]:
            p=(1+sum(abs(piv)>=abs((float(r["estimate"])+delta)/float(r["se"]))))/(1+len(piv))
            verify(key+r["k"],r[key],p)
        q=np.quantile(piv,[.025,.975])
        verify("coverage"+r["k"],int(r["covered"]=="TRUE"),int(q[0]<=float(r["estimate"])/float(r["se"])<=q[1]),0)
with open("verification.csv","w") as f:
    w=csv.writer(f)
    w.writerow(["test","R","Python","difference","tolerance"])
    w.writerows(checks)
print("VERIFIED26",len(checks))
