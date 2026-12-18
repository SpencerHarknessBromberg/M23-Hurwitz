# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from track import *
from sieve import invariant,sieve
from math import comb
import time
def proof(j):
 d=json.load(open('deep/'+str(j)+'.json'));cs=d['cs'];s={int(a):b for a,b in d['s'].items()}
 assert (cs[s[1]][0],len(cs[s[1]][1]),cs[s[3]][0],len(cs[s[3]][1]),cs[0][0])==(1,3,3,5,0)
 assert [[len(c) for l,c in cs if l==i].count(e) for i,e in enumerate([2,3,2,5])]==[8,6,8,4]
 for i,e in enumerate([2,3,2,5]):
  assert sum(len(c) for l,c in cs if l==i)==23 and all(len(c) in (1,e) for l,c in cs if l==i)
 ctx.prec=5000
 y=[acb(arb(u),arb(v)).mid() for u,v in d['x']]
 assert y[0]==1 and y[s[1]]==0 and len(y)==49
 poles,m,crit,free=layout(cs,s)
 J,b=system(cs,s,y)
 assert max(abs(t) for t in b.entries())<arb('1e-1250')
 ctx.prec=660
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
 loss=sum(abs(E[i,k]-int(i==k)) for i in range(46) for k in range(46))
 assert loss<arb('1e-50') and sum(abs(t) for t in h.entries())<arb('1e-1200')
 assert all(abs(x[i]-x[k])>0 for i in range(48) for k in range(i) if s[3] not in (i,k)) and abs(x[48])>0
 ctx.prec=5000
 eps=arb('1e-1100');e=arb(0,eps);x=y[:]
 for l in free+[48]:x[l]+=acb(e,e)
 u=invariant(cs,s,x);cert=sieve(u)
 q=poly(cs,s,x,3,5)
 a=1/q[2]
 Z=[z*a for z in x]
 C,Q,U,V=[poly(cs,s,Z,i,n) for i,n in [(1,3),(3,5),(0,2),(2,2)]]
 N=poly(cs,s,Z,1,1)*(C*acb_poly([0,1]))**3
 D=Q**5*poly(cs,s,Z,3,1)*(a**5/x[48])
 assert N.degree()==23 and D.degree()==18 and abs(N[23])>0 and abs(D[18])>0
 from pade import recover
 recover(C,Q,U,N,D,-1)
 t=canon(track(N,D))
 assert t==tuple(map(tuple,rows[str(j)]['branches']))
 partner=rows[str(j)]['partner']
 assert canon(swap(t))==tuple(map(tuple,rows[str(partner)]['branches']))
 print(j,partner,u.real.str(12),cert['lowerDigits'],flush=True)
 cert['coordinates']={name:[str(z) for z in poly0.coeffs()] for name,poly0 in [('C',C),('Q',Q),('U',U),('V',V)]}
 cert['pair']=[int(j),partner];cert['invariant']=str(u)
 return cert
if __name__=='__main__':
 assert __debug__
 assert comb(1283+46,46)<10**88
 L,M,_,P,K=census(braid(seed,1))
 assert {str(i) for i,t in enumerate(L) if i==K[i]}==set(rows)
 assert len(rows)==30
 for j,d in rows.items():
  assert L[int(j)]==tuple(map(tuple,d['branches'])) and rows[str(d['partner'])]['partner']==int(j) and d['partner']!=int(j)
 import os
 os.makedirs('certs',exist_ok=True)
 for j,d in rows.items():
  if int(j)<d['partner']:
   data=proof(j)
   with open('certs/'+j+'.json','w') as f:json.dump(data,f,indent=1)
