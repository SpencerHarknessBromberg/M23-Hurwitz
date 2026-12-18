# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from exact import *
def track(N,D):
 ctx.prec=940
 def roots(w):
  f=N-D*w
  guesses=f.roots(tol=1e-80,maxprec=930)
  assert len(guesses)==23
  deriv=f.derivative();out=[]
  for root in guesses:
   c=root.mid()
   radius=24*abs(f(c)/deriv(c))+arb('1e-120')
   assert radius<arb('1e-24')
   err=arb(0,radius)
   y=c+acb(err,err)
   assert all(abs(y-z)>0 for z in out)
   out.append(y)
  return out
 def step(a,u,b,v,depth=0):
  assert depth<12
  delta=abs(a-b);radius=min(abs(a-z).lower() for z in (-2,-1,0))
  if delta<radius/2:
   dp=(N-D*a).derivative()
   bound=delta/(1-delta/radius)**2
   p=[]
   for ix,x in enumerate(u):
    pder=acb(1)
    for iy,yy in enumerate(u):
     if ix!=iy:pder*=x-yy
    r=bound*abs(D(x)/pder)
    y=[i for i,z in enumerate(v) if not abs(x-z)>r]
    if len(y)!=1:
     if depth>=10:print(x,r,y);raise ValueError
     break
    p.append(y[0])
   if len(set(p))==23:return tuple(p)
  c=(a+b)/2;w=roots(c)
  return mul(step(c,w,b,v,depth+1),step(a,u,c,w,depth+1))
 a=acb(-1,1);b=a.conjugate();u=roots(a);v=roots(b)
 matches=[]
 for t in [-3,-1.5,-.5,1]:
  t=acb(t);w=roots(t)
  matches.append(mul(inv(step(b,v,t,w)),step(a,u,t,w)))
 return tuple(mul(inv(matches[i]),matches[(i+1)%4]) for i in range(4))
if __name__=='__main__':
 import time
 for j,d in rows.items():
  if int(j)>d['partner']:continue
  start=time.time();C,Q,U,V,N,D=chart(j)
  a=canon(track(N,D))
  print(j,[l for l,d in rows.items() if tuple(map(tuple,d['branches']))==a],time.time()-start,flush=True)
