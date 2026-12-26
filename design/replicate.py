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
