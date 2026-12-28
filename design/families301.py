import pandas as pd,numpy as np
from scipy.special import expit,roots_hermitenorm
z,w=roots_hermitenorm(80)
w=w/w.sum()
d=pd.read_csv("families.csv")
assert len(d)==6 and (d.status=="ok").all()
out=[]
for _,a in d.iterrows():
    def mu(x):
        eta=a.b0+a.b1*x+np.sqrt(a.v)*z
        pos=w@(eta if a.family=='gaussian' else np.exp(eta))
        prob=1 if np.isnan(a.a0) else w@expit(-a.a0-a.a1*x-np.sqrt(a.u)*z)
        return pos*prob
    baseline,other=mu(0),mu(1)
    for k,v in zip(['base','other','difference'],[baseline,other,other-baseline]):
        out.append((a.family,k,abs(v-a[k]),abs(v-a['fixed'+k])))
q=pd.DataFrame(out,columns=['family','metric','released_error','reference_error'])
print(q)
q.to_csv("family-checks.csv",index=False)
assert q.reference_error.max()<1e-7

assert q.released_error.max()<1e-7
