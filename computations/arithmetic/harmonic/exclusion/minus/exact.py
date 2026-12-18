# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from refine import *
from flint import acb_poly, fmpq
from fractions import Fraction
def balls(j):
 d=json.load(open('roots/'+str(j)+'.json'));cs=d['cs'];s={int(a):b for a,b in d['s'].items()}
 ctx.prec=660
 y=[acb(arb(u),arb(v)).mid() for u,v in d['x']]
 poles,m,crit,free=layout(cs,s)
 J,b=system(cs,s,y)
 R=J.inv().mid()
 h=R*b
 eps=arb('1e-110');e=arb(0,eps);x=y[:]
 for l in free+[48]:x[l]+=acb(e,e)
 W,r=system(cs,s,x)
 row=0
 for i in crit:
  factor=(1-b[row,0])/(1-r[row,0])
  for k in range(46):W[row,k]*=factor
  row+=len(cs[i][1])
 E=R*W
 loss=max(sum(abs(E[i,k]-int(i==k)) for k in range(46)) for i in range(46))
 assert loss < arb('1e-50') and max(abs(t) for t in h.entries()) < arb('1e-130'),(loss,max(abs(t) for t in h.entries()))
 assert all(abs(x[i]-x[k])>0 for i in range(48) for k in range(i) if s[3] not in (i,k)) and abs(x[48])>0
 return cs,s,x
def poly(cs,s,x,i,n):
 return acb_poly.from_roots([x[k] for k,(l,c) in enumerate(cs) if l==i and len(c)==n and k not in s.values()])
def chart(j):
 cs,s,x=balls(j)
 q=poly(cs,s,x,3,5)
 a=1/q[2]
 Z=[z*a for z in x]
 C,Q,U,V=[poly(cs,s,Z,i,n) for i,n in [(1,3),(3,5),(0,2),(2,2)]]
 N=poly(cs,s,Z,1,1)*(C*acb_poly([0,1]))**3
 D=Q**5*poly(cs,s,Z,3,1)*(a**5/x[48])
 return C,Q,U,V,N,D
def cf(v):
 assert v.imag.contains(0)
 a=Fraction(v.real.mid().str(95,radius=False))
 p=a.limit_denominator(10**40)
 assert abs(v.real-fmpq(p.numerator,p.denominator))>arb('1e-91')
 assert abs(v.real-arb(str(a.numerator))/arb(str(a.denominator)))<arb('1e-91')
 return str(p)
if __name__=='__main__':
 for j,d in rows.items():
  if int(j)>d['partner']:continue
  C,Q,U,V,N,D=chart(j)
  print(j,Q[0],cf(Q[0]),flush=True)
