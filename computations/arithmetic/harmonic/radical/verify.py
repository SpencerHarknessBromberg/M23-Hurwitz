# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import sympy as s
import json
from nodes import run
if not __debug__:raise RuntimeError('enable assertions')
z,r=s.symbols('z r')
m=5*r*r+27
def zero(a):
 n,d=s.fraction(s.cancel(a))
 assert s.rem(n,m,r)==0 and s.rem(d,m,r)!=0
def phi(x):return (1+r*x)/(1-r*x)
b=phi(1)
def c(x):return 75*x/8-s.Rational(775,64)
def f(x):return (x-1)**5/(c(b)*x*(x-b)**3)
def F(x):return -55296*x**5/(625*(x-1)**3*(27*x*x+5))
def T(x):return (15*x-27*x**3)/(5-81*x**2)
zero(8*b*b+11*b+8)
zero(b*b.subs(r,-r)-1)
zero(c(1/b)-c(b)*b**3)
zero(f(phi(z))-F(z))
zero(phi(T(z))-phi(z)**3)
zero(T(1/r)-1/r);zero(T(-1/r)+1/r)
zero((1/r)**2+s.Rational(5,27))
assert s.cancel(s.diff(T(z),z)-3*(27*z*z+5)**2/(81*z*z-5)**2)==0
print('PASS reciprocal descent, cubic composition and critical points')
def census(h,want):
 n,d=s.fraction(s.cancel(h))
 assert s.degree(s.gcd(n,d),z)==0
 deg=max(s.degree(n,z),s.degree(d,z))
 def shape(p):
  a=[e for g,e in s.sqf_list(p,z)[1] for _ in range(s.degree(g,z))]
  if s.degree(p,z)<deg:a.append(int(deg-s.degree(p,z)))
  return sorted(a)
 assert [shape(p) for p in [n,n-d,d]]==want
 assert sum(deg-len(a) for a in want)==2*deg-2
 print('PASS degree',deg,'partitions',want)
 return [str(s.factor(p)) for p in [n,n-d,d]]
cert={'F5':census(F(z),[[5],[1,2,2],[1,1,3]]),
      'F15':census(F(T(z)),[[5]*3,[1]*3+[2]*6,[3]*5])}
assert s.factor(T(z)-1-(3*z+1)*(9*z*z-30*z+5)/(81*z*z-5))==0
cert['cusps']=run()
for j,d in cert['cusps'].items():
 assert not d['same'] and d['leafImage']==d['base'] and d['tipImage']==d['other']
 print('PASS',j,'bridge end',d['base'],'opposite tip image',d['tipImage'])
with open('certificate.json','w') as f:json.dump(cert,f,indent=2,sort_keys=True)
