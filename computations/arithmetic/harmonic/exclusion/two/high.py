# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from exact import *
from flint import fmpz_mat
import os,time
def high(j):
 d=json.load(open('roots/'+str(j)+'.json'));cs=d['cs'];s={int(a):b for a,b in d['s'].items()}
 ctx.prec=5000
 y=[acb(arb(u),arb(v)).mid() for u,v in d['x']]
 poles,m,crit,free=layout(cs,s)
 for prec in [1250,2350,4300,5000]:
  ctx.prec=prec
  M,b=system(cs,s,y)
  step=M.solve(b)
  for i,l in enumerate(free+[48]):y[l]=(y[l]-step[i,0]).mid()
 assert max(abs(t) for t in step.entries())<arb('1e-1110')
 d['x']=[[z.real.str(1300,radius=False),z.imag.str(1300,radius=False)] for z in y]
 with open('deep/'+str(j)+'.json','w') as f:json.dump(d,f)
if __name__=='__main__':
 os.makedirs('deep',exist_ok=True)
 for j,d in rows.items():
  if int(j)<d['partner']:
   start=time.time();high(j);print(j,time.time()-start,flush=True)
