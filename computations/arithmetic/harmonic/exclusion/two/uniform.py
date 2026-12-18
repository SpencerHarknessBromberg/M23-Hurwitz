# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import numpy as np, scipy.sparse as sp
from census import *
from sympy.combinatorics import Permutation,PermutationGroup
rows=json.load(open('real.json'))
def setup(j):
 t=tuple(tuple(a) for a in rows[str(j)]['branches'])
 G=PermutationGroup([Permutation(list(g)) for g in t])
 cs=[];special={}
 for i,g in enumerate(t):
  if i in [1,3]:C=G.centralizer(Permutation(list(g)))
  for c in cycles(g):
   if i in [1,3] and len(c)>1 and all(h(c[0]) in c for h in C.generators):special[i]=len(cs)
   cs.append((i,c))
 assert len(special)==2
 return cs,special
def solve(cs,special,k):
 m=k+4;N=92*k
 a=np.zeros((92*m,N),complex);b=np.zeros(92*m,complex)
 z=.5+.5j*np.cos(np.pi*(np.arange(m)+.5)/m)
 off=0;idx={};const=np.zeros(48);const[special[1]]=1;const[special[3]]=-1
 for l,(i,c) in enumerate(cs):
  e=len(c);n=np.arange(1,e*k+1);p=n*2/e
  for h,r in enumerate(c):
   for right in (False,True):
    edge=((i-int(right))%4)*23+r
    sl=slice(edge*m,(edge+1)*m)
    y=1-z if right else z
    phase=-h*np.pi+np.pi/2*right
    a[sl,off:off+len(n)]=np.exp((np.log(y)+1j*phase)[:,None]*p)/y[:,None]
    b[sl]-=const[l]*2/e/y
    idx[edge,right]=(l,off,p,-h*np.pi+right*np.pi/2)
  off+=len(n)
 assert off==N
 A=sp.csc_matrix(a)
 coeff=sp.linalg.spsolve(A.conjugate().T@A,A.conjugate().T@b)
 err=np.max(abs(A@coeff-b))
 edges=[[] for _ in cs]
 for edge in range(92):
  vals=[]
  for end in (0,1):
   l,start,p,ph=idx[edge,end];logz=np.log(.5)+1j*ph
   vals.append((l,sum(coeff[start:start+len(p)]*np.exp(p*logz)/p)+const[l]*p[0]*logz))
  (u,x),(v,y)=vals
  edges[u].append((v,x-y));edges[v].append((u,y-x))
 vals={0:0};todo=[0];defect=0
 for u in todo:
  for v,d in edges[u]:
   if v not in vals:vals[v]=vals[u]+d;todo.append(v)
   else:defect=max(defect,abs(np.exp(vals[u]+d-vals[v])-1))
 q=np.exp([vals[i] for i in range(48)])
 q[special[1]]=0;q[special[3]]=np.inf
 return q,err,defect
if __name__=='__main__':
 import time
 cs,s=setup(27);print(s)
 for k in [4,8,12,16]:
  start=time.time();q,err,d=solve(cs,s,k)
  print(k,time.time()-start,err,d,q[:5],flush=True)
