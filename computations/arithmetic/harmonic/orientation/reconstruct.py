# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import sympy as s
import json,sys
x=s.Symbol('x')
def P(a):return s.Poly(a,x,domain=s.QQ)
def rem_ratio(n,d,m):
 return (n*s.invert(d,m)).rem(m)
def pade(h,u):
 m=u**2
 columns=[(h*P(x**i)).rem(m) for i in range(6)]
 high=s.Matrix([[c.nth(j) for c in columns] for j in range(4,16)])
 ker=high.nullspace()
 if len(ker)!=1 or not ker[0][-1]:raise ValueError('no unique degree-five residual')
 a=P(sum(v*x**i for i,v in enumerate(ker[0]/ker[0][-1])))
 b=-(h*a).rem(m)
 if b.degree()!=3 or a.gcd(b).degree()!=0:raise ValueError('invalid residual degrees or gcd')
 return a,b
def signclass(f,d):
 return bool(s.sqrt(f.discriminant()/s.Integer(d)).is_Rational)
def factor(f,ns,nd):
 a=f.gcd(f.diff()).monic()
 b=f.exquo(a**2).monic()
 if a.degree()!=nd or b.degree()!=ns:raise ValueError('multiplicities')
 return a,b
def valid(v):
 g=P(1)
 for f in v:
  if not f.is_sqf or g.gcd(f).degree()!=0:raise ValueError('collision')
  g*=f
def reconstruct(c,q,u):
 c,q,u=map(P,(c,q,u))
 for f,n in zip((c,q,u),(5,3,8)):
  if f.degree()!=n or f.LC()!=1:raise ValueError('input degrees')
 if not (q.nth(2)==1 or (q.nth(2)==0 and q.nth(0)==q.nth(1)!=0)):
  raise ValueError('source coordinate')
 valid([P(x),c,q,u])
 h=rem_ratio((P(x)*c)**3,q**5,u**2)
 a,b=pade(h,u)
 n=(P(x)*c)**3*a
 d=q**5*b
 if (n+d).rem(u**2):raise ValueError('zero fibre')
 w=(n+d).exquo(u**2)
 v,l=factor(n-d,7,8)
 valid([P(x),c,q,u,a,b,w,v,l])
 for f,k in ((c,-3),(a,-3),(q,5),(b,5)):
  if not signclass(f,k):raise ValueError('orientation character')
 if q.count_roots(-s.oo,s.oo)!=3 or b.count_roots(-s.oo,s.oo)!=3:
  raise ValueError('pole reality')
 return n+d,d
def controls():
 u=P(x**8+3*x+1);a=P(x**5+x+7);b=P(3*x**3-2*x-5)
 h=rem_ratio(-b,a,u**2)
 assert pade(h,u)==(a,b)
 for wrong in [P(1),h+P(x**15)]:
  try:pade(wrong,u)
  except ValueError:pass
  else:raise AssertionError('negative control')
 assert signclass(P(x**3-5*x),5) and not signclass(P(x**3-5*x),-3)
 print('PASS synthetic rational reconstruction, two rejection tests, square classes')
if __name__=='__main__':
 if not __debug__:raise RuntimeError('enable assertions')
 if len(sys.argv)==1:controls()
 else:
  data=json.load(open(sys.argv[1]))
  def read(k):
   v=data[k]
   if not all(type(i) in (str,int) for i in v):raise ValueError('use rational strings or integers')
   return s.Poly.from_list([s.Rational(i) for i in v],x,domain=s.QQ).as_expr()
  num,den=reconstruct(*map(read,['C','Q','U']))
  print('passport candidate only, verify M23 monodromy separately')
  print(num.as_expr(),den.as_expr())
