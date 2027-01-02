"""Independent full-coordinate constrained minimization and conditional integration."""
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.stats import norm,t

s = np.abs(1 + 2*np.cos(2*np.pi*np.arange(1,8)/8))/3
p = 2/(1+s)
t2 = t.ppf(.975,7)**2
def tail(x):
    return quad(lambda a: np.prod((1+x/np.sin(a)**2)**(-.5))*2/np.pi,
                0,np.pi/2,epsabs=1e-13)[0]
for r in pd.read_csv("frontier.csv").itertuples():
    x = np.full(7,t2/7)
    if r.beta>1:
        cons = [dict(type="ineq",fun=lambda u:.05-tail(u))]
        if np.isfinite(r.beta):
            cons.append(dict(type="ineq",fun=lambda u:r.beta*t2-u.sum()))
        fit = minimize(lambda u:p@u,x,method="SLSQP",bounds=[(0,None)]*7,
                       constraints=cons,options=dict(ftol=1e-12,maxiter=300))
        assert fit.success, fit.message
        x=fit.x
    print(r.beta,p@x/24,r.trace)
    assert abs(p@x/24-r.trace)<1e-6 and abs(tail(x)-.05)<1e-8
    assert abs(x.sum()/t2-r.factor_ratio)<2e-6 and r.factor_ratio<=r.beta+1e-9
for r in pd.read_csv("selection.csv").itertuples():
    h = np.sqrt(2)*t.ppf((1+r.level)/2,1)
    for k,target in [(1,r.fixed),(2,r.selected)]:
        prob=quad(lambda z:2*norm.pdf(z)*(1-(2*norm.sf(z/h))**k),0,np.inf)[0]
        assert abs(prob-target)<1e-9
print("Four allocations and ten probabilities verified")
