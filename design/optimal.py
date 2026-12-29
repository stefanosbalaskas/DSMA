"""Independent Gaussian tail integration on the two factor subspaces."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
for d in (2, 3, 7, 8):
    Q = np.loadtxt(f"optimal{d}.csv", delimiter=",")
    n = 8*d
    i,j = np.where(np.subtract.outer(np.arange(8), np.arange(8)).T % 8 < d)
    A,B = np.eye(8)[i], np.eye(8)[j]
    price = 2/(1+np.linalg.svd(A.T@B/d, compute_uv=False)[1:])
    def tail(x):
        return quad(lambda t: 2/np.pi/np.sqrt(np.prod(1+x/np.sin(t)**2)),
                    0, np.pi/2, epsabs=1e-12)[0]
    opt = minimize(lambda x: price@x/n, np.ones(7), bounds=[(0,None)]*7,
                   constraints=dict(type="ineq", fun=lambda x: .05-tail(x)),
                   method="SLSQP", options=dict(ftol=1e-12, maxiter=500))
    assert opt.success and abs(opt.fun-Q.trace()) < 1e-7
    assert np.max(abs(Q.sum(axis=1))) < 1e-10 and np.linalg.eigvalsh(Q).min()>-1e-10
    for M in (A,B):
        assert abs(tail(np.linalg.eigvalsh(8*M.T@Q@M)[1:])-.05)<1e-8
    print(d, Q.trace(), opt.fun)
