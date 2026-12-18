/* (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
   Provided as is, without warranty of any kind; the authors accept no liability for any use. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef P
#define P 17
#endif
static int inv[P];
static void pmulmod(const int*a,const int*b,const int*s,int*out){ 
  int t[15]; memset(t,0,sizeof t);
  for(int i=0;i<8;i++) if(a[i]) for(int j=0;j<8;j++) t[i+j]+=a[i]*b[j];
  for(int k=14;k>=8;k--){ int c=t[k]%P; if(c){ for(int j=0;j<8;j++) t[k-8+j]-=c*s[j]; } t[k]=0; }
  for(int i=0;i<8;i++){ int v=t[i]%P; if(v<0) v+=P; out[i]=v; }
}
int main(){
  for(int i=1;i<P;i++) for(int j=1;j<P;j++) if(i*j%P==1) inv[i]=j;
  long hits=0;
  int p4[5],q3[4];
  p4[4]=1; q3[3]=1;
  
  int D[9]={0,0,0,0,0,P-1,3,P-3,1};
  for(int a0=0;a0<P;a0++) for(int a1=0;a1<P;a1++) for(int a2=0;a2<P;a2++) for(int a3=0;a3<P;a3++){
    p4[0]=a0;p4[1]=a1;p4[2]=a2;p4[3]=a3;
    if(a0==0) continue;
    { int s=1+a3+a2+a1+a0; if(s%P==0) continue; }
    int dp[4]={a1,2*a2%P,3*a3%P,4};
    for(int b0=0;b0<P;b0++) for(int b1=0;b1<P;b1++) for(int b2=0;b2<P;b2++){
      if(b0==0) continue;
      if((1+b2+b1+b0)%P==0) continue;
      q3[0]=b0;q3[1]=b1;q3[2]=b2;
      int dq[3]={b1,2*b2%P,3};
      
      int PQ[8]={0}, A[7]={0};
      for(int i=0;i<5;i++) for(int j=0;j<4;j++) PQ[i+j]+=p4[i]*q3[j];
      for(int i=0;i<4;i++) for(int j=0;j<4;j++) A[i+j]+=5*dp[i]*q3[j];
      for(int i=0;i<5;i++) for(int j=0;j<3;j++) A[i+j]+=p4[i]*dq[j];
      int R[9]={0};
      for(int i=0;i<7;i++){ int c=A[i]%P; R[i+2]+=c; R[i+1]-=c; }
      for(int i=0;i<8;i++){ int c=PQ[i]%P; R[i+1]-=8*c; R[i]+=5*c; }
      int lc=((R[8]%P)+P)%P; if(lc==0) continue;
      int il=inv[lc]; int S[9];
      for(int i=0;i<9;i++){ int v=(R[i]%P+P)%P; S[i]=v*il%P; }
      
      int pp[8]={0}; for(int i=0;i<5;i++) pp[i]=p4[i];
      int qq[8]={0}; for(int i=0;i<4;i++) qq[i]=q3[i];
      int p2[8],p4m[8],p5[8],N[8];
      pmulmod(pp,pp,S,p2); pmulmod(p2,p2,S,p4m); pmulmod(p4m,pp,S,p5); pmulmod(p5,qq,S,N);
      int Dm[8]; for(int i=0;i<8;i++){ Dm[i]=((D[i]-S[i])%P+P)%P; }
      
      int k=-1; for(int i=0;i<8;i++) if(Dm[i]){k=i;break;}
      if(k<0) continue;
      int t0=N[k]*inv[Dm[k]]%P; if(t0==0) continue;
      int ok=1; for(int i=0;i<8;i++) if((N[i]-t0*Dm[i])%P){ok=0;break;}
      if(!ok) continue;
      hits++;
      printf("HIT P=[%d,%d,%d,%d,1] Q=[%d,%d,%d,1] t0=%d S=",a0,a1,a2,a3,b0,b1,b2,t0);
      for(int i=0;i<9;i++) printf("%d ",S[i]); printf("\n"); fflush(stdout);
    }
  }
  fprintf(stderr,"hits %ld\n",hits);
  return 0;
}
