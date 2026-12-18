# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from math import comb
from pathlib import Path
import json
def det(a):
 a=[r[:] for r in a]
 n=len(a);sign=old=1
 for j in range(n-1):
  if not a[j][j]:
   k=next(i for i in range(j+1,n) if a[i][j])
   a[j],a[k]=a[k],a[j];sign*=-1
  for i in range(j+1,n):
   for k in range(j+1,n):
    a[i][k],r=divmod(a[i][k]*a[j][j]-a[i][j]*a[j][k],old)
    assert not r
  old=a[j][j]
 return sign*a[-1][-1]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
assert __debug__
h=comb(1329,46)
assert 1283>46*22+269 and (h.bit_length()+300)*h<10**92
for folder,count in [('two',15),('minus',26)]:
 files=sorted(Path(folder,'certs').glob('*.json'))
 assert len(files)==count
 low=10000
 for file in files:
  data=json.loads(file.read_text())
  L=list(map(int,data['logs']))
  T=[list(map(int,z)) for z in data['transform']]
  assert len(L)==len(T)==7 and all(len(r)==7 for r in T) and abs(det(T))==1
  H=[r+[dot(r,L)] for r in T]
  Gram=[[dot(a,b) for a in H] for b in H]
  d=1
  for k in range(1,8):
   e=det([r[:k] for r in Gram[:k]])
   assert e>(16*10**92)**2*d
   low=min(low,len(str(e//d))-1)
   d=e
 print(folder,count,'verified bases, squared length lower bound 10^',low)
