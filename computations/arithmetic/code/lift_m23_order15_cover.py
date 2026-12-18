# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import sys
sys.set_int_max_str_digits(0)
p=17
def pmul(a,b,M):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): out[i+j]=(out[i+j]+x*y)%M
    return out
def padd(a,b,M):
    n=max(len(a),len(b)); return [((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0))%M for i in range(n)]
def pscale(a,c,M): return [x*c%M for x in a]
def shift(a,k): return [0]*k+a
D=[0,0,0,0,0,-1,3,-3,1]
def unpack(u):
    P=u[0:4]+[1]; Q=u[4:7]+[1]; t0=u[7]; S=u[8:16]+[1]; T=u[16:23]+[1]
    return P,Q,t0,S,T
def resid_jac(u,M):
    P,Q,t0,S,T=unpack(u)
    P2=pmul(P,P,M); P4=pmul(P2,P2,M); P5=pmul(P4,P,M)
    N=pmul(P5,Q,M); S2=pmul(S,S,M); ST=pmul(S,T,M)
    F=padd(padd(N,pscale(D,-t0,M),M),pscale(pmul(S2,T,M),-1,M),M)
    F=(F+[0]*24)[:24]
    assert F[23]%M==0
    cols=[]
    P4Q=pmul(P4,Q,M)
    for i in range(4): cols.append(pscale(shift(P4Q,i),5,M))
    for j in range(3): cols.append(shift(P5,j))
    cols.append(pscale(D,-1,M))
    for k in range(8): cols.append(pscale(shift(ST,k),-2,M))
    for l in range(7): cols.append(pscale(shift(S2,l),-1,M))
    J=[[ (c[r] if r<len(c) else 0)%M for c in cols] for r in range(23)]
    return F[:23],J
def solve(J,b,M):
    n=len(b); A=[row[:]+[b[i]] for i,row in enumerate(J)]
    for c in range(n):
        piv=next(r for r in range(c,n) if A[r][c]%p)
        A[c],A[piv]=A[piv],A[c]
        iv=pow(A[c][c],-1,M)
        A[c]=[x*iv%M for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]:
                f=A[r][c]; A[r]=[(x-f*y)%M for x,y in zip(A[r],A[c])]
    return [A[r][n] for r in range(n)]
def lift(P0,Q0,t00,S0,digits):
    M=p
    P,Q=P0+[1],Q0+[1]
    N=pmul(pmul(pmul(pmul(pmul(P,P,M),P,M),P,M),P,M),Q,M)
    R=padd(N,pscale(D,-t00,M),M)
    S=S0+[1]; S2=pmul(S,S,M)
    R=R[:]; T=[0]*8
    for k in range(23,15,-1):
        c=R[k]%M; T[k-16]=c
        for j in range(17): R[k-16+j]=(R[k-16+j]-c*S2[j])%M
    assert all(x%M==0 for x in R), 'not divisible'
    u=P0+Q0+[t00]+S0+T[:7]
    prec=1
    while prec<digits:
        prec=min(2*prec,digits); M=p**prec
        F,J=resid_jac(u,M)
        du=solve(J,[(-x)%M for x in F],M)
        u=[(a+b)%M for a,b in zip(u,du)]
    F,_=resid_jac(u,p**digits); assert all(x==0 for x in F)
    return u
if __name__=='__main__':
    u=lift([10,9,6,10],[4,12,14],7,[2,5,4,16,13,16,5,14],int(sys.argv[1]))
    open(sys.argv[2] if len(sys.argv)>2 else 'order15_lift.txt','w').write('\n'.join(map(str,u)))
    print('ok', len(str(u[7])))
