import csv, glob, math
from pathlib import Path
out=[]
for d in sorted(Path(".").glob("part-*")):
    with open(d/"trials.csv") as f: out.extend(csv.DictReader(f))
assert len(out)==400 and len(set((r["shard"],r["k"]) for r in out))==400
with open("calibration27.csv","w") as f:
    w=csv.writer(f)
    w.writerow(["cell","trials","reject","coverage","power","coverage_mcse","invalid","singular_refits","singular_orig","nonconverged_orig"])
    for j in range(1,5):
        a=[r for r in out if int(r["task"])==j]
        assert len(a)==100 and all(int(r["valid"])+int(r["failed"])==499 for r in a)
        c=sum(r["covered"]=="TRUE" for r in a)/100
        row=[j,len(a),sum(float(r["p"])<.05 for r in a)/100,c,sum(float(r["powerp"])<.05 for r in a)/100,math.sqrt(c*(1-c)/100),sum(int(r["failed"]) for r in a),sum(int(r["boundary"]) for r in a),sum(r["singular"]=="TRUE" for r in a),sum(r["nonconverged"]=="TRUE" for r in a)]
        w.writerow(row)
        print("CELL27",*row)
