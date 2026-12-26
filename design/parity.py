"""Generate small independent dense covariance references using only Python."""
import csv,random
rng=random.Random(301)
with open("tests/parity.csv","w",newline="") as out:
 w=csv.writer(out)
 w.writerow("case p a b y estimate iid union".split())
 for k in range(1,41):
  n=10+k
  p=[0,1]+rng.choices(range(6),k=n-2)
  pairs=[rng.sample(range(8),2) for _ in p]
  y=[rng.uniform(-1,1) for _ in p]
  wt=[1/(len(set(p))*p.count(j)) for j in p]
  m=sum(a*b for a,b in zip(wt,y))
  u=[a*(b-m) for a,b in zip(wt,y)]
  v=sum(x*z for i,x in enumerate(u) for j,z in enumerate(u)
        if p[i]==p[j] or set(pairs[i]).intersection(pairs[j]))
  for i,(person,(a,b),g) in enumerate(zip(p,pairs,y)):
   w.writerow([k,person,a,b,g]+([m,sum(x*x for x in u),v] if i==0 else ["","",""]))
