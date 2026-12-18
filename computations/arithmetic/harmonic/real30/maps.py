# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import sympy as s
x,b=s.symbols('x b')
m=8*b*b+11*b+8
def red(f):return s.rem(s.expand(f),m,b)
c=75*b/8-s.Rational(775,64)
def test(n,d,factors):
 assert red(n-d-factors)==0
 assert red(s.resultant(n,d,x))!=0
for z in [x,x**3]:
 q=z**2+4*(1-b)*z-b
 a=11*b/8+s.Rational(57,64)
 test((z-1)**5,c*z*(z-b)**3,q**2*(z-a))
 for f in [q,z-a,z-1,z-b]:
  assert red(s.discriminant(f,x))!=0
 assert red(s.resultant(q,z-a,x))!=0
test((x-1)**3*(x-9),-64*x,(x*x-6*x-3)**2)
assert s.discriminant(m,b)==-135
print('PASS exact degree 4,5,15 maps over Q[b]/(8b^2+11b+8), degree 3 is z^3')
