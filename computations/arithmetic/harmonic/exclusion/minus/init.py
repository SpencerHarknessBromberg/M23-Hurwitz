# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from census import *
L,M,_,P,K=census(seed)
rows={str(i):dict(branches=t) for i,t in enumerate(L) if K[i]==i}
assert len(rows)==26
with open('real.json','w') as f:json.dump(rows,f)
