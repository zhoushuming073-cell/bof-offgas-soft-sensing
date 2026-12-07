"""Post hoc sign consistency. Cells share training sets and target heats."""
import pandas as pd
from pathlib import Path
out=Path("results/refocus")
x=pd.read_csv(out/"units.csv.gz",dtype={"direction":str})
x=x.query("dataset=='BOF' and stage==-1")
keys="scope direction scheme model prep gas".split()
rows=[]
for k,g in x.groupby(keys):
    s=g[g.domain=='S']
    t=g[g.domain=='T']
    a=t.pivot(index='fold',columns='unit',values='D')
    assert not a.isna().any().any()
    rows.append([*k,len(s),int((s.D>0).sum()),len(a),a.shape[1],int((a.mean()<0).sum()),
                 a.size,int((a<0).sum().sum()),s.D.min(),s.D.max(),t.D.min(),t.D.max()])
z=pd.DataFrame(rows,columns=keys+"source_units source_positive fits target_units target_negative_mean cells negative_cells source_min source_max target_min target_max".split())
assert len(z)==176
z.to_csv(out/'signs.csv',index=False)
print(z.query("scope=='full' and scheme=='loho' and source_positive==source_units and negative_cells==cells").to_string(index=False))
