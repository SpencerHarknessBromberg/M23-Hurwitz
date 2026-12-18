# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from flint import arb,acb,ctx,fmpz_mat
from math import comb
import json
S=[2,3,5,7,11,23]
B=10**92
scale=10**930
def invariant(cs,s,x):
 C=[x[k] for k,(i,c) in enumerate(cs) if i==1 and len(c)==3]
 Q=[x[k] for k,(i,c) in enumerate(cs) if i==3 and len(c)==5 and k!=s[3]]
 assert len(C)==6 and len(Q)==3
 def disc(a):
  r=acb(1)
  for i,u in enumerate(a):
   for v in a[:i]:r*=(u-v)**2
  return r
 res=acb(1)
 for u in C:
  for v in Q:res*=u-v
 return res**15/(disc(C)**6*disc(Q)**15)
def sieve(u):
 ctx.prec=4900
 assert u.imag.contains(0)
 v=abs(u).log()
 nums=[arb(p).log() for p in S]+[v]
 L=[int((t*scale).mid().floor().unique_fmpz()) for t in nums]
 assert all(k < t*scale < k+1 for t,k in zip(nums,L))
 M=fmpz_mat([[int(i==j) for j in range(7)]+[L[i]] for i in range(7)])
 H,T=M.lll(transform=True)
 assert T*M==H and abs(T.det())==1
 G=H*H.transpose()
 ds=[1]+[int(fmpz_mat([[G[i,j] for i in range(k)] for j in range(k)]).det()) for k in range(1,8)]
 assert all(a>(16*B)**2*b for a,b in zip(ds[1:],ds)),[len(str(a//b)) for a,b in zip(ds[1:],ds)]
 return dict(logs=[str(k) for k in L],transform=[[str(i) for i in row] for row in T.tolist()],lowerDigits=min(len(str(a//b))-1 for a,b in zip(ds[1:],ds)))
if __name__=='__main__':
 import glob
 ctx.prec=4900
 for name in sorted(glob.glob('deep/*.json')):
  d=json.load(open(name));x=[acb(arb(a,"1e-1100"),arb(b,"1e-1100")) for a,b in d['x']]
  u=invariant(d['cs'],{int(k):v for k,v in d['s'].items()},x)
  print(name,u.real.str(12),sieve(u)['lowerDigits'],flush=True)
