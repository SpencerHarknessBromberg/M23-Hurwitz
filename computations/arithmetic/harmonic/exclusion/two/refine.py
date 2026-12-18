# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from uniform import *
from flint import acb,acb_mat,arb,ctx
import sys
def layout(cs,s):
 poles=[i for i,(j,c) in enumerate(cs) if j in (1,3) and i!=s[3]]
 m=[len(cs[i][1])*(2-cs[i][0]) for i in poles]
 crit=[i for i,(j,c) in enumerate(cs) if j in (0,2)]
 free=[i for i in range(48) if i not in (s[1],s[3],0)]
 assert len(free)==45
 return poles,m,crit,free
def system(cs,s,x):
 poles,m,crit,free=layout(cs,s)
 M=acb_mat(46,46);b=acb_mat(46,1)
 row=0
 for i in crit:
  v=x[48];g=acb(0);dg=acb(0)
  for j,e in zip(poles,m):
   a=x[i]-x[j];v*=a**e;g+=e/a;dg-=e/a**2
   if j in free:
    M[row,free.index(j)]=-e/a
    if len(cs[i][1])==2:M[row+1,free.index(j)]=e/a**2
  if i in free:M[row,free.index(i)]=g
  M[row,45]=1/x[48]
  b[row,0]=1-(cs[i][0]-1)/v
  row+=1
  if len(cs[i][1])==2:
   if i in free:M[row,free.index(i)]=dg
   b[row,0]=g;row+=1
 assert row==46
 return M,b
def refine(j,k=14):
 cs,s=setup(j);q,err,defect=solve(cs,s,k)
 poles,m,crit,free=layout(cs,s)
 ctx.prec=640
 x=[acb(z.real,z.imag) if i!=s[3] else acb(0) for i,z in enumerate(q)]
 c=acb(-1)
 for i,e in zip(poles,m):c/=(x[0]-x[i])**e
 x.append(c.mid())
 for it in range(10):
  M,b=system(cs,s,x)
  step=M.solve(b)
  size=max(float(abs(step[i,0])/(1+abs(x[l]))) for i,l in enumerate(free+[48]))
  for i,l in enumerate(free+[48]):x[l]=(x[l]-step[i,0]).mid()
  if size<1e-125:break
 assert size<1e-125
 print(j,'refined',it,'relative step',size,'tile defect',defect,flush=True)
 return dict(id=j,cs=cs,s=s,x=[[z.real.str(165,radius=False),z.imag.str(165,radius=False)] for z in x])
if __name__=='__main__':
 import traceback,os
 os.makedirs('roots',exist_ok=True)
 for j,d in rows.items():
  if int(j)>d['partner']:continue
  try:
   res=refine(int(j))
   with open('roots/'+j+'.json','w') as f:json.dump(res,f)
  except Exception:traceback.print_exc()
