# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import sympy as s
from itertools import permutations
x,t,y=s.symbols('x t y')
def frames(N,D,K,n=23):
 def P(a):return s.Poly(a,x,domain=K)
 N,D=P(N),P(D)
 if N.degree()!=n or D.degree()!=n-1 or N.gcd(D).degree()!=0:raise ValueError('degree or gcd')
 if any(D.eval(i)!=0 or D.diff().eval(i)==0 for i in (0,1)):raise ValueError('pole frame')
 for a,b in [(x,1),(1-x,1),(1,x),(x,x-1),(1,1-x),(x-1,x)]:
  def pull(f):
   return P(sum(c*a**j*b**(n-j) for (j,),c in f.terms()))
  f,g=pull(N),pull(D)
  assert f.degree()==n and g.degree()==n-1
  yield [K.exquo(K.convert(c),K.convert(g.LC())) for c in f.all_coeffs()+g.all_coeffs()[1:]]
def test(N,D,K,n=23):
 H=s.Poly(1,y,t,domain=K)
 for row in frames(N,D,K,n):
  H*=s.Poly.from_dict({(1,0):K.one,**{(0,i):-v for i,v in enumerate(row)}},(y,t),domain=K)
 for key,val in H.rep.to_dict().items():
  if not K.to_sympy(val).is_Rational:return False,key,K.to_sympy(val)
 return True,None,None
def passport(N,D,K):
 f,g=[s.Poly(a,x,domain=K) for a in (N,D)]
 if f.degree()!=23 or g.degree()!=22 or f.gcd(g).degree()!=0:return False
 def shape(a):return {k:h.degree() for h,k in a.sqf_list()[1]}
 return [shape(a) for a in (f,f-g,f-2*g,g)]==[{1:7,2:8},{1:5,3:6},{1:7,2:8},{1:2,5:4}]
if __name__=='__main__':
 r=s.sqrt(2);K=s.QQ.algebraic_field(r)
 z=r*(2*x-1)
 assert test(z**3+1,z**2-2,K,3)[0]
 assert not test(z**3+r,z**2-2,K,3)[0]
 assert not passport(z**3+1,z**2-2,K)
 print('PASS conjugate pole frames and irrational perturbation, toy degree 3')
