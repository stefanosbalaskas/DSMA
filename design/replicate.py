import csv,numpy as np,scipy,sys
from scipy import stats,optimize,linalg
print(sys.version,np.__version__,scipy.__version__)
p,i,y=np.loadtxt('fixture.csv',delimiter=',',skiprows=1).T
A,B=[np.eye(int(g.max()))[g.astype(int)-1] for g in (p,i)]
X=np.c_[A,B]
def rss(Z):
    return np.linalg.norm(y-Z@np.linalg.lstsq(Z,y,rcond=None)[0])**2
df=len(y)-np.linalg.matrix_rank(X)
f=(rss(B)/rss(X)-1)*df/9
Q=linalg.null_space(np.ones((1,len(y))))
z=Q.T@y
def V(v):
    return v[0]*(A@A.T)+v[1]*(B@B.T)+v[2]*np.eye(len(y))
def loss(v):
    C=Q.T@V(v)@Q
    return np.linalg.slogdet(C)[1]+z@np.linalg.solve(C,z)
fit=optimize.minimize(loss,np.ones(3),method='Nelder-Mead',bounds=[(0,None),(0,None),(1e-8,None)],options={'xatol':1e-10,'maxiter':2000})
assert fit.success
v=fit.x
w=np.linalg.solve(V(v),np.ones(len(y)))
u=stats.zscore(y,ddof=1)
a=np.array([1.,2.,4.])
rng=np.random.default_rng(1160)
N=100000
r,t,e=[rng.chisquare(k,N)*mu/k for k,mu in [(11,10),(8,13),(88,1)]]
var=r+t-e
nu=var**2/(r*r/11+t*t/8+e*e/88)
cut=stats.t.ppf(.975,np.maximum(2,nu))*np.sqrt(np.maximum(0,var)/108)
valid=(var>0)&(nu>=2)
sd=np.sqrt(1/12+1/9+1/108)
ref=dict(Fstat=f,pvalue=stats.f.sf(f,9,df),mean=w@y/w.sum(),person=v[0],item=v[1],residual=v[2],
 AD=stats.anderson(y,method='interpolate').statistic,CvM=stats.cramervonmises(u,'norm').statistic,
 KS=stats.kstest(u,'norm').statistic,JB=stats.jarque_bera(y).statistic,SW=stats.shapiro(y).statistic,
 tilt=(7+np.average(a,weights=np.exp(a/2)))/4,
 power=np.mean(valid*(stats.norm.sf((cut-.8)/sd)+stats.norm.cdf((-cut-.8)/sd))),
 null_rate=np.mean(valid*2*stats.norm.sf(cut/sd)))
with open('native.csv') as src,open('python.csv','w') as dst:
    out=csv.writer(dst)
    out.writerow(['metric','R','Python','absolute_error','tolerance'])
    for row in csv.DictReader(src):
        k=row['metric']
        val=ref.pop(k)
        tol=.012 if k in ('power','null_rate') else .0001 if k in ('mean','person','item','residual') else 1e-6
        err=abs(float(row['R'])-val)
        print('PYTHON',k,err,tol)
        out.writerow([k,row['R'],val,err,tol])
        assert err<tol
assert not ref

x,z,y,m=np.genfromtxt('diagnostic-fixture.csv',delimiter=',',skip_header=1).T
N=len(y)
X=np.column_stack([np.ones(N),x,z])
inv=np.linalg.inv(X.T@X)
b=np.linalg.lstsq(X,y,rcond=None)[0]
e=y-X@b
h=np.diag(X@inv@X.T)
s2=e@e/(N-3)
hc=inv@X.T@np.diag((e/(1-h))**2)@X@inv
deleted=[]
student=[]
for j in range(N):
    keep=np.arange(N)!=j
    bj=np.linalg.lstsq(X[keep],y[keep],rcond=None)[0]
    sd=np.linalg.norm(y[keep]-X[keep]@bj)/np.sqrt(N-4)
    student.append(e[j]/(sd*np.sqrt(1-h[j])))
    deleted.append((b-bj)/(sd*np.sqrt(np.diag(inv))))
def lmtest(Z):
    r=e**2-Z@np.linalg.lstsq(Z,e**2,rcond=None)[0]
    return N*(1-r@r/np.sum((e**2-np.mean(e**2))**2))
A=np.c_[x,z,y]
C=A-A.mean(0)
ok=np.isfinite(m)
from scipy.special import expit
sol=optimize.root(lambda v:X.T@(ok-expit(X@v)),np.zeros(3))
assert sol.success
weights=1/expit(X[ok]@sol.x)
# With only the response incomplete, the observed predictor MLE is the full sample mean.
D=X[:,1:]
M=D.mean(0)
S=np.cov(D.T,bias=True)
little=sum(g.sum()*(D[g].mean(0)-M)@np.linalg.solve(S,D[g].mean(0)-M) for g in [ok,~ok])
ref=dict(beta=b[1],hc3=np.sqrt(hc[1,1]),vif=1/(1-np.corrcoef(x,z)[0,1]**2),
 hat=max(h),cook=max(e**2*h/(3*s2*(1-h)**2)),student=np.max(np.abs(student)),
 dfbeta=np.max(np.abs(deleted)),BP=lmtest(X),DW=np.sum(np.diff(e)**2)/(e@e),
 White=lmtest(np.c_[X,x*x,x*z,z*z]),distance=max(np.diag(C@np.linalg.inv(np.cov(A.T))@C.T)),
 rho=stats.spearmanr(x,y).statistic,ipw=np.average(m[ok],weights=weights),
 lower=(m[ok].sum()-15*sum(~ok))/N,upper=(m[ok].sum()+15*sum(~ok))/N,
 shift=np.nanmean(m)+np.mean(~ok),little=little)
with open('diagnostic-native.csv') as src,open('python.csv','a') as dst:
    for row in csv.DictReader(src):
        k=row['metric']
        v=ref.pop(k)
        err=abs(float(row['R'])-v)
        print('PYTHON',k,err)
        csv.writer(dst).writerow([k,row['R'],v,err,1e-6])
        assert err<1e-6
assert not ref

x,z,g,ids,y,b,c,fold=np.genfromtxt('workflow-fixture.csv',delimiter=',',skip_header=1).T
a0,a1=y[g==0],y[g==1]
from scipy.special import gammaln
t=stats.ttest_ind(a1,a0,equal_var=False)
nu=len(y)-2
d=a1-a0
sd=np.sqrt((a0.var(ddof=1)+a1.var(ddof=1))/2)
J=np.exp(gammaln(nu/2)-gammaln((nu-1)/2))/np.sqrt(nu/2)
def alpha(A):
    k=A.shape[1]
    return k/(k-1)*(1-A.var(0).sum()/A.sum(1).var())
A=np.c_[x,b,c]
X=np.c_[np.ones(len(x)),x,z]
pred=np.empty_like(y)
radius=np.empty_like(y)
for j in np.unique(fold):
    tr=fold!=j
    U=X[tr]
    coef=np.linalg.lstsq(U,y[tr],rcond=None)[0]
    pred[~tr]=X[~tr]@coef
    df=tr.sum()-3
    scale=np.linalg.norm(y[tr]-U@coef)/np.sqrt(df)
    h=np.diag(X[~tr]@np.linalg.solve(U.T@U,X[~tr].T))
    radius[~tr]=stats.t.ppf(.975,df)*scale*np.sqrt(1+h)
cal=stats.linregress(pred,y)
inv=np.linalg.inv(X.T@X)
coef=inv@X.T@y
err=y-X@coef
df=len(x)-3
hc=inv@X.T@np.diag((err/(1-np.diag(X@inv@X.T)))**2)@X@inv
rate=float(open("planning-rate.txt").read())
def wilson(p):
    return (rate-p)**2-stats.norm.ppf(.95)**2*p*(1-p)/1000
ref=dict(welch=t.pvalue,welch_low=t.confidence_interval().low,hedges=J*d.mean()/sd,
 tost=max(stats.ttest_ind(a1-.5,a0,equal_var=False,alternative='less').pvalue,
          stats.ttest_ind(a1+.5,a0,equal_var=False,alternative='greater').pvalue),
 paired=stats.ttest_rel(a1,a0).pvalue,dz=d.mean()/d.std(ddof=1),
 alpha=alpha(A),std_alpha=alpha(stats.zscore(A)),corrected=np.corrcoef(x,b+c)[0,1],
 deleted=alpha(A[:,1:]),rmse=np.sqrt(np.mean((y-pred)**2)),mae=np.mean(abs(y-pred)),
 coverage=np.mean(abs(y-pred)<=radius),intercept=cal.intercept,slope=cal.slope,
 pred_low=pred[0]-radius[0],pred_high=pred[0]+radius[0],
 ols_low=coef[1]-stats.t.ppf(.975,df)*np.sqrt(inv[1,1]*err@err/df),
 hc3_low=coef[1]-stats.t.ppf(.975,df)*np.sqrt(hc[1,1]),wilson=optimize.brentq(wilson,0,rate))
with open("workflow-native.csv") as src, open("python.csv","a") as dst:
    for row in csv.DictReader(src):
        k=row["metric"]
        v=ref.pop(k)
        err=abs(float(row["R"])-v)
        print("PYTHON",k,err)
        csv.writer(dst).writerow([k,row["R"],v,err,1e-7])
        assert err<1e-7
assert not ref

from scipy.integrate import quad
from scipy.special import logsumexp
y=np.array([.1,.45,-.5,.9,.55,.3])
se=np.array([.14,.16,.13,.21,.17,.12])
K=linalg.null_space(np.ones((1,6)))
def obj19(t):
    S=K.T@np.diag(se**2+t)@K
    return np.linalg.slogdet(S)[1]+y@K@np.linalg.solve(S,K.T@y)
tau=optimize.minimize_scalar(obj19,bounds=(0,2),method='bounded',options={'xatol':1e-12}).x
fixed=np.average(y,weights=se**-2)
weights=1/(se**2+tau)
Q=np.sum(((y-fixed)/se)**2)
def kernel(x):
    return stats.norm.pdf(.3,x,.2)*stats.norm.pdf(x,0,.5)
Z=quad(kernel,-np.inf,np.inf)[0]
mean=quad(lambda x:x*kernel(x),-np.inf,np.inf)[0]/Z
sd=np.sqrt(quad(lambda x:(x-mean)**2*kernel(x),-np.inf,np.inf)[0]/Z)
data=np.loadtxt('synthesis-fixture.csv',delimiter=',',skiprows=1)
S=np.cov(data[:,:3].T,bias=True)
L1=np.sqrt(S[0,1]*S[0,2]/S[1,2])
L=np.array([L1,S[0,1]/L1,S[0,2]/L1])
std=L/np.sqrt(np.diag(S))
R=np.abs(np.corrcoef(data[:,:6].T))
within=lambda M:M[np.tril_indices(3,-1)].mean()
a,b=data[::2,0],data[1::2,0]
left=stats.ttest_ind(b+.3,a,equal_var=False,alternative="greater").pvalue
right=stats.ttest_ind(b-.3,a,equal_var=False,alternative="less").pvalue
coefs=[np.linalg.lstsq(np.c_[np.ones(len(data)),data[:,cols]],data[:,0],rcond=None)[0][1]
       for cols in [[1],[1,2],[1,3],[1,2,3]]]
ref=dict(fixed=fixed,meta=np.average(y,weights=weights),meta_se=weights.sum()**-.5,
 tau2=tau,Q=Q,I2=100*max(0,1-5/Q),posterior=mean,post_sd=sd,
 posterior_above=quad(kernel,.1,np.inf)[0]/Z,inside=quad(kernel,-.1,.1)[0]/Z,
 log_bf=np.log(Z/stats.norm.pdf(.3,0,.2)),pred_low19=mean-stats.norm.ppf(.975)*np.hypot(sd,.2),
 omega=L.sum()**2/S.sum(),composite=std.sum()**2/(std.sum()**2+sum(1-std**2)),
 ave=np.mean(std**2),htmt=R[:3,3:].mean()/np.sqrt(within(R[:3,:3])*within(R[3:,3:])),
 left=left,right=right,equiv=max(left,right),universe_min=min(coefs),universe_max=max(coefs))
with open("synthesis-native.csv") as src,open("python.csv","a") as dst:
    for row in csv.DictReader(src):
        k=row["metric"]
        val=ref.pop(k)
        err=abs(float(row["R"])-val)
        tol=1e-5 if k in ('omega','ave','composite') else 1e-7
        print("PYTHON",k,err)
        csv.writer(dst).writerow([k,row["R"],val,err,tol])
        assert err<tol
assert not ref
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from PIL import Image
from openpyxl import load_workbook
import json
folder=Path('example19')
with ZipFile(folder/'audit.docx') as doc:
    root=ET.fromstring(doc.read('word/document.xml'))
    assert len(root.findall('.//{*}tbl'))>=3
book=load_workbook(folder/'tables.xlsx',data_only=True)
assert len(book.sheetnames)>=3
assert abs(book.worksheets[0]['B2'].value-y[0])<1e-10
for ext in ('tiff','png'):
    with Image.open(folder/('forest.'+ext)) as im:
        im.load()
        assert im.size==(2100,1500)
assert ET.parse(folder/'forest.svg').getroot().tag.endswith('svg')
assert (folder/'audit.pdf').read_bytes().startswith(b'%PDF')
assert 'table19' in (folder/'dashboard.html').read_text()
assert 'tables' in json.loads((folder/'audit.json').read_text())
assert 'tabular' in next(folder.glob('*.tex')).read_text()
assert len(list(folder.glob('*.csv')))>=3
print('EXPORT verified ten formats')

from itertools import product
p,i,x,z,y=np.genfromtxt("decision-fixture.csv",delimiter=",",skip_header=1).T
ok=np.isfinite(y)
A=np.c_[np.ones(len(y)),x,z]
X,Y=A[ok],y[ok]
H=np.linalg.pinv(X)
b=H@Y
e=Y-X@b
n,k=X.shape
hat=np.sum(X*H.T,axis=1)
def component(g):
    sums=np.array([(H[1]*e)[g==v].sum() for v in np.unique(g)])
    return sums@sums*len(sums)/(len(sums)-1)*(n-1)/(n-k)
vp=component(p[ok])
two=np.sqrt(vp+component(i[ok])-component((100*p+i)[ok]))
extremes=[]
for fill in product([0,40],repeat=2):
    completed=y.copy()
    completed[~ok]=fill
    extremes.append(np.linalg.lstsq(A,completed,rcond=None)[0][1])
with open("decision-folds.csv") as f:
    rows=[r for r in csv.DictReader(f) if r["model"]=="adjusted"]
idx=np.array([int(r["row"])-1 for r in rows])
assert np.array_equal(np.sort(idx),np.where(ok)[0])
fold=np.array([int(r["fold"]) for r in rows])
pred=np.zeros(n)
for j in np.unique(fold):
    test=idx[fold==j]
    train=ok & ~np.isin(p,p[test]) & ~np.isin(i,i[test])
    pred[fold==j]=A[test]@np.linalg.lstsq(A[train],y[train],rcond=None)[0]
np.testing.assert_allclose(pred,[float(r["predicted"]) for r in rows],atol=1e-10)
counts=np.unique(p[ok],return_counts=True)[1]
q1,q2,q3=np.percentile(Y,[25,50,75])
ref=dict(estimate=b[1],two_way=two,one_way=np.sqrt(vp),hc3=np.linalg.norm(H[1]*e/(1-hat)),
 low=b[1]-stats.t.ppf(.975,11)*two,bound_min=min(extremes),bound_max=max(extremes),
 cross_rmse=np.mean((pred-y[idx])**2)**.5,cross_mae=np.mean(abs(pred-y[idx])),
 effective=n*n/(counts@counts),max_share=np.unique(i[ok],return_counts=True)[1].max()/n,
 max_cook=max(e**2*hat/(1-hat)**2*(n-k)/(k*(e@e))),skew=stats.skew(Y),
 kurtosis=stats.kurtosis(Y,fisher=False),bowley=(q3+q1-2*q2)/(q3-q1))
with open("decision-native.csv") as src,open("python.csv","a") as dst:
    for row in csv.DictReader(src):
        key=row["metric"]
        expected=ref.pop(key)
        err=abs(expected-float(row["R"]))
        print("PYTHON",key,err)
        csv.writer(dst).writerow([key,row["R"],expected,err,1e-8])
        assert err<1e-8
assert not ref
print("CROSSED",len(pred),"held-out predictions verified")

from scipy.special import expit
p,i,x,z,y,h,a=np.loadtxt("auto-fixture.csv",delimiter=",",skiprows=1).T
X=np.c_[np.ones(len(y)),x,z]
fold=np.loadtxt("auto-folds.csv",delimiter=",",skiprows=1,usecols=2)[:len(y)]
cf=np.loadtxt("auto-cross.csv",delimiter=",",skiprows=1,usecols=2)
def crossed(A,b,person,item):
    P=(person[:,None]==person).astype(float)
    I=(item[:,None]==item).astype(float)
    def likelihood(t,coef=False):
        v=np.exp(t)
        L=np.linalg.cholesky(v[0]*P+v[1]*I+v[2]*np.eye(len(b)))
        w=linalg.solve_triangular(L,np.c_[A,b],lower=True)
        beta=np.linalg.lstsq(w[:,:-1],w[:,-1],rcond=None)[0]
        if coef: return beta
        return 2*np.log(np.diag(L)).sum()+np.linalg.norm(w[:,-1]-w[:,:-1]@beta)**2
    opt=optimize.minimize(likelihood,[0.,0.,-2.],method="Nelder-Mead",
        options=dict(xatol=1e-9,fatol=1e-10,maxiter=2000))
    assert opt.success
    return likelihood(opt.x,True)
values=[]
for kind,target in enumerate([y,y,h,a,y]):
    f=cf if kind==4 else fold
    A=X if kind==1 else X[:,:2]
    pred=np.zeros(len(y))
    for j in np.unique(f):
        test=f==j
        train=~test if kind!=4 else ~np.isin(p,p[test]) & ~np.isin(i,i[test])
        D=A[train]
        if kind<2:
            pred[test]=A[test]@np.linalg.lstsq(D,y[train],rcond=None)[0]
        elif kind<4:
            logistic=optimize.root(lambda b:D.T@(h[train]-expit(D@b)),[0.,0.])
            assert logistic.success
            pred[test]=expit(A[test]@logistic.x)
            if kind==3:
                keep=train & (a>0)
                gamma=optimize.root(lambda b:A[keep].T@(a[keep]*np.exp(-A[keep]@b)-1),[0.,0.])
                assert gamma.success
                pred[test]*=np.exp(A[test]@gamma.x)
        else:
            pred[test]=A[test]@crossed(D,y[train],p[train],i[train])
    err=target-pred
    values.extend([np.sqrt(np.mean(err**2)),np.mean(abs(err)),np.mean(err)])
with open("auto-native.csv") as src,open("python.csv","a") as dst:
    rows=list(csv.DictReader(src))
    assert len(rows)==len(values)==15
    for j,(row,value) in enumerate(zip(rows,values)):
        diff=abs(float(row["R"])-value)
        tol=1e-4 if j>=12 else (1e-5 if j>=9 else 1e-7)
        print("PYTHON",row["metric"],diff)
        csv.writer(dst).writerow([row["metric"],row["R"],value,diff,tol])
        assert diff<tol

from scipy.integrate import quad
g,trial,x,y,fold=np.loadtxt("population-fixture.csv",delimiter=",",skiprows=1).T
A=np.c_[np.ones(len(x)),x]
def fractional(X,Y):
    sol=optimize.root(lambda b:X.T@(Y-expit(X@b)),[0.,0.])
    assert sol.success
    return sol.x
beta=fractional(A,y)
mu=expit(A@beta)
bread=np.linalg.inv(A.T@(A*(mu*(1-mu))[:,None]))
S=np.array([A[g==j].T@(y-mu)[g==j] for j in np.unique(g)])
se=np.sqrt(np.diag(bread@S.T@S@bread)*(len(y)-1)/(len(y)-2)*len(S)/(len(S)-1))
oof=np.zeros(len(y))
for j in np.unique(fold):
    mask=fold!=j
    oof[~mask]=expit(A[~mask]@fractional(A[mask],y[mask]))
errs=y-oof
ref=[]
for inverse in [expit,np.exp,lambda z:z]:
    for loc,var in zip([-3,-.4,0,.7,2],[0,.1,.7,1.8,4]):
        ref.append(quad(lambda z:inverse(loc+np.sqrt(var)*z)*stats.norm.pdf(z),-14,14,epsabs=1e-12)[0])
ref.extend([*beta,*se,np.sqrt(np.mean(errs**2)),np.mean(abs(errs)),np.mean(errs)])
with open("population-native.csv") as src,open("python.csv","a") as dst:
    rows=list(csv.DictReader(src))
    assert len(rows)==len(ref)==22
    for row,expected in zip(rows,ref):
        diff=abs(float(row["R"])-expected)
        print("PYTHON",row["metric"],diff,row["R"],expected)
        csv.writer(dst).writerow([row["metric"],row["R"],expected,diff,1e-7])
        assert diff<1e-7

# Refit all three held-out growth models using SVD, then delete units directly.
fixture=np.loadtxt("empirical-fixture.csv",delimiter=",",skiprows=1)
unit,day,treatment,y,fold=fixture[:,:5].T
X=np.c_[np.ones(len(day)),day,day**2,np.eye(4)[treatment.astype(int)-1,1:]]
out=np.zeros((len(y),3))
for j in np.unique(fold):
    test=fold==j
    assert not set(unit[test]).intersection(unit[~test])
    for k,m in enumerate([2,3,6]):
        coef=np.linalg.lstsq(X[~test,:m],y[~test],rcond=None)[0]
        out[test,k]=X[test,:m]@coef
np.testing.assert_allclose(out,fixture[:,5:],atol=1e-8,rtol=0)
print("EMPIRICAL",out.size,"predictions",len(np.unique(unit)),"held-out identities")
res=y[:,None]-out
def empirical_score(mask,mode):
    err=res[mask]
    if mode=="group":
        groups=unit[mask]
        w=np.array([1/np.count_nonzero(groups==g) for g in groups])
    else:
        w=np.ones(len(err))
    mean=lambda a:np.average(a,weights=w,axis=0)
    rmse=np.sqrt(mean(err**2))
    return np.c_[rmse,mean(abs(err)),mean(err),rmse[0]-rmse]
with open("empirical-native.csv") as f,open("python.csv","a") as dst:
    rows=list(csv.DictReader(f))
    assert len(rows)==6
    for mode in ["row","group"]:
        scores=empirical_score(np.ones(len(y),bool),mode)
        loo=np.array([empirical_score(unit!=g,mode)[:,3] for g in np.unique(unit)])
        values=np.c_[scores,loo.min(axis=0),loo.max(axis=0)]
        for j,model in enumerate(["linear","curve","diet"]):
            row,=[r for r in rows if r["weighting"]==mode and r["model"]==model]
            for metric,ref in zip(["RMSE","MAE","bias","gain","lowest","highest"],values[j]):
                name="growth_"+mode+"_"+model+"_"+metric
                err=abs(float(row[metric])-ref)
                print("PYTHON",name,err)
                csv.writer(dst).writerow([name,row[metric],ref,err,1e-8])
                assert err<1e-8

# Recompute the crossed variances with explicit centering matrices.
M=np.loadtxt('matrix24.csv',delimiter=',',skiprows=1)
nr,nc=M.shape
center=lambda n:np.eye(n)-np.ones((n,n))/n
E=center(nr)@M@center(nc)
add=M.mean(axis=1).var(ddof=1)/nr+M.mean(axis=0).var(ddof=1)/nc
variances=[M.var(ddof=1)/M.size,add-(E*E).sum()/((nr-1)*(nc-1)*M.size),add]
def verify24(name,rval,expected,tol=1e-8):
    err=abs(float(rval)-expected)
    csv.writer(dst24).writerow([name,rval,expected,err,tol])
    assert np.isfinite(err) and err<tol,(name,rval,expected)
    print("PYTHON",name,err)
with open("python.csv","a") as dst24:
    with open("interval24.csv") as f:
        for j,row in enumerate(csv.DictReader(f)):
            crit=stats.norm.ppf(.975) if j<2 else stats.t.ppf(.975,min(nr,nc)-1)
            key="matrix24_"+row["method"]
            verify24(key+"_variance",row["variance"],variances[j])
            verify24(key+"_low",row["low"],M.mean()-crit*np.sqrt(variances[j]))
            verify24(key+"_high",row["high"],M.mean()+crit*np.sqrt(variances[j]))
    data24=np.loadtxt("draws24.csv.gz",delimiter=",",skiprows=1)
    assert data24.shape==(120000,5)
    with open("validation24.csv") as f:
        summary24=list(csv.DictReader(f))
    assert len(summary24)==36
    for row in summary24:
        sim=data24[data24[:,0]==int(row["cell"])]
        assert len(sim)==10000
        method=row["method"]
        v=sim[:,{"iid":2,"crossed":3,"additive_t":4}[method]]
        valid=v>0
        assert int(valid.sum())==int(row["valid"])
        crit=stats.t.ppf(.975,min(int(row["persons"]),int(row["items"]))-1) if method=="additive_t" else stats.norm.ppf(.975)
        half=crit*np.sqrt(v[valid])
        mu=sim[valid,1]
        alpha=np.mean(abs(mu)>half)
        power=np.mean(abs(mu+.5)>half)
        for key,value in dict(type1=alpha,coverage=np.mean(abs(mu)<=half),power=power,width=2*half.mean(),
          type1_mcse=np.sqrt(alpha*(1-alpha)/len(mu)),power_mcse=np.sqrt(power*(1-power)/len(mu))).items():
            verify24("stress_"+row["cell"]+"_"+method+"_"+key,row[key],value)
    with open("applications24.csv") as f:
        app=list(csv.DictReader(f))
    total=0
    for name in ["CO2","Oxboys"]:
        ident,x,y,extra,fold,linear,expanded=np.loadtxt(name+"24.csv",delimiter=",",skiprows=1).T
        np.testing.assert_allclose(extra,np.log(x) if name=="CO2" else x*x)
        for label,target in [("linear",linear),("expanded",expanded)]:
            X=np.c_[np.ones(len(x)),x,extra][:,:2 if label=="linear" else 3]
            pred=np.zeros(len(y))
            for j in np.unique(fold):
                test=fold==j
                assert not set(ident[test]).intersection(ident[~test])
                pred[test]=X[test]@np.linalg.lstsq(X[~test],y[~test],rcond=None)[0]
            np.testing.assert_allclose(pred,target,atol=1e-8,rtol=0)
            total+=len(y)
            err=y-pred
            weight=np.array([1/sum(ident==i) for i in ident])
            avg=lambda v:np.average(v,weights=weight)
            row,=[r for r in app if r["dataset"]==name and r["model"]==label]
            for key,val in dict(RMSE=np.sqrt(avg(err**2)),MAE=avg(abs(err)),bias=avg(err)).items():
                verify24("application_"+name+"_"+label+"_"+key,row[key],val)
    print("APPLICATIONS",total,"held-out predictions")

# Independent least-squares projections and deterministic matching.
with open("fixture25.csv") as f:
    fixtures25=list(csv.DictReader(f))
with open("interval25.csv") as f:
    ints25=list(csv.DictReader(f))
with open("python.csv","a") as dst24:
    for design in ["full","uneven","sparse"]:
        rows=[r for r in fixtures25 if r["design"]==design]
        i,j,y=np.array([[float(r[k]) for k in ("i","j","y")] for r in rows]).T
        n=len(i)
        A=(i[:,None]==np.unique(i)).astype(float)
        D=(j[:,None]==np.unique(j)).astype(float)
        pick=[]
        for k in sorted(range(n),key=lambda q:(sum(i==i[q])+sum(j==j[q]),i[q],j[q])):
            if i[k] not in i[pick] and j[k] not in j[pick]: pick.append(k)
        assert sorted(pick)==[k for k,r in enumerate(rows) if r["matched"]=="TRUE"]
        def mse25(X):
            beta,_,rank,_=np.linalg.lstsq(X,y,rcond=None)
            return np.linalg.norm(y-X@beta)**2/(n-rank)
        e=mse25(np.c_[A,D])
        u,w=mse25(D)-e,mse25(A)-e
        for r in [r for r in ints25 if r["design"]==design]:
            method=r["method"]
            if method=="matched":
                mu=y[pick].mean()
                v=y[pick].var(ddof=1)/len(pick)
                crit=stats.t.ppf(.975,len(pick)-1)
            else:
                a,b=(u,w) if method=="moment" else (max(0,u),max(0,w))
                v=(a*A@A.T+b*D@D.T+e*np.eye(n)).mean()
                mu=y.mean()
                crit=stats.norm.ppf(.975)
            assert (r["valid"]=="TRUE")==bool(v>0)
            vals=dict(estimate=mu,variance=v)
            if v>0: vals.update(low=mu-crit*np.sqrt(v),high=mu+crit*np.sqrt(v))
            for key,val in vals.items(): verify24("mask_"+design+"_"+method+"_"+key,r[key],val)
    data25=np.loadtxt("draws25.csv.gz",delimiter=",",skiprows=1)
    assert data25.shape==(270000,6)
    with open("validation25.csv") as f:
        summary25=list(csv.DictReader(f))
    assert len(summary25)==81
    for r in summary25:
        x=data25[data25[:,0]==int(r["cell"])]
        assert len(x)==10000
        j=["moment","projected","matched"].index(r["method"])
        ok=x[:,3+j]>0
        mu=x[ok,2 if j==2 else 1]
        q=stats.t.ppf(.975,int(r["used"])-1) if j==2 else stats.norm.ppf(.975)
        half=q*np.sqrt(x[ok,3+j])
        c=np.mean(abs(mu)<=half)
        p=np.mean(abs(mu+.5)>half)
        for key,val in dict(valid=ok.sum(),invalid=(~ok).sum(),coverage=c,type1=1-c,power=p,width=2*half.mean(),coverage_mcse=np.sqrt(c*(1-c)/len(mu)),power_mcse=np.sqrt(p*(1-p)/len(mu))).items():
            verify24("mask_"+r["cell"]+"_"+r["method"]+"_"+key,r[key],val)
    print("MASK25 81 summaries verified")
