// Main chart and crossing region: adaptive subdivision of boxes (text, sections 1.10 and 1.11).
#include "kernels.h"
// regions that the main chart leaves out (b=1-B): crossing {A<=A0, b<=b1}, tube {AT<=A<=1-a0/2, b<=min(bT,A/BC,(1-A)/BC)}, frame {A>=1-a0}
static db A0=1./16,b1=1./16,bT=1./16,a0=1./16,EPS=1e-9,AT=1./32,QD=.8,BC=8;
EX void setreg(const db*p){
  A0=p[0];
  b1=p[1];
  bT=p[2];
  a0=p[3];
  EPS=p[4];
  AT=p[5];
  QD=p[6];
  BC=p[7];
}
static bool elsewhere(int ct,const I*b){
  if(ct==0){
    I A=b[0]*b[1],bb=mk(1)-b[1];
    if(A.h<=A0&&bb.h<=b1) return true;
    if(A.l>=AT&&A.h<=1-a0/2&&bb.h<=mn(bT,mn(A.l,1-A.h)/BC)) return true;
    if(A.l>=1-a0) return true;
  }
  return false;
}
static db ubound(const I*b,const D&R,const I&rc){
  db s=rc.h;
  for(int i=0;i<3;i++) s=up(s+up(mag(R.d[i])*rad(b[i])));
  return mn(s,R.v.h);
}
// upper bound of R on a box: the smaller one of the plain enclosure and of (value at the centre) + sum |dR_i| * half width_i.
// test of one box.  returns 1 if R<-EPS is proved on the box, or it has no point of the domain, or lies in a region treated elsewhere,
// or (crossing charts only) dR/dq>0 is proved on it; 0 = open, k = side to be halved
static int testval(int ct,const I*b,int&k,db&u){
  if(elsewhere(ct,b)) return 1;
  Cen ce;
  I pb[3];
  for(int i=0;i<3;i++){
    ce.c[i]=mid(b[i]);
    ce.h[i]=rad(b[i]);
    pb[i]=mk(ce.c[i]);
  }
  u=INF;
  db sc[3]={0,0,0};
  for(int alt=0;alt<2;alt++){
    D Rc,R;
    Geo g;
    evalR(ct,pb,0,ce.v,alt,Rc,g);
    int s=evalR(ct,b,&ce,0,alt,R,g);
    if(s==2) return 1;
    u=mn(u,ubound(b,R,Rc.v));
    if(u<-EPS) return 1;
    if(alt==0||!(sc[0]<1e100&&sc[1]<1e100&&sc[2]<1e100)) for(int i=0;i<3;i++) sc[i]=mag(R.d[i])*ce.h[i];
    if(!(g.A.v.h+g.B.v.h>=1&&g.C.v.l<=1)) break;
  }
  if(ct>0&&b[2].l>=QD){
    D R;
    Geo g;
    evalR(ct,b,&ce,0,false,R,g);
    if(R.d[2].l>1e-6) return 1;
    for(int i=0;i<3;i++) sc[i]=ce.h[i];
  }  // crossing charts: dR/dq > 0 (exact form, not the replaced one)
  k=0;
  bool inf=false;
  for(int i=0;i<3;i++) if(!(sc[i]<1e100)) inf=true;
  if(inf){
    for(int i=1;i<3;i++) if(ce.h[i]>ce.h[k]) k=i;
  } else for(int i=1;i<3;i++) if(sc[i]>sc[k]) k=i;
  if(ce.h[k]<1e-9) for(int i=0;i<3;i++) if(ce.h[i]>ce.h[k]) k=i;
  return 0;
}
// depth first subdivision; returns number of proved leaves, left: open boxes (6 numbers each)
EX long long run(int ct,const db*v,db minw,long long maxn,db*left,int maxl,int*nl,db*worst){
  struct BX{
    I b[3];
  };
  BX st[600];
  int sp=0;
  st[sp++]={{{v[0],v[1]},{v[2],v[3]},{v[4],v[5]}}};
  long long n=0,ev=0;
  *nl=0;
  *worst=-INF;
  while(sp){
    BX x=st[--sp];
    int k=0;
    db u=-INF;
    ev++;
    if(testval(ct,x.b,k,u)){
      n++;
      continue;
    }
    db w=x.b[k].h-x.b[k].l;
    if(w<minw||sp>590||ev>maxn){
      if(*nl<maxl){
        db*o=left+6*(*nl);
        for(int i=0;i<3;i++){
          o[2*i]=x.b[i].l;
          o[2*i+1]=x.b[i].h;
        }
      }
      (*nl)++;
      if(u>*worst)*worst=u;
      continue;
    }
    db m=mid(x.b[k]);
    BX y=x;
    x.b[k].h=m;
    y.b[k].l=m;
    st[sp++]=x;
    st[sp++]=y;
  }
  return n;
}
