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
