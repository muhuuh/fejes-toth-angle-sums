// The function R = G/(A q) of the text (sections 1.8 and 1.10) in the three charts, with an enclosure of its gradient.
#include "interval_jets.h"
// ---- constants of one set (no dimension occurs).  nc cells on [0,1/2], nodes nd[0..nc], lengths L.
const int MP=8;
struct Par{
  int nc;
  I nd[MP+1],L[MP];
  I eta,m;
  I N2[MP+1][MP+1],N3[MP+1][MP+1],NM[MP][MP],t2[MP],t3[MP],tM[MP],se[MP],so[MP];
  bool ex;
};
static Par K;
// N2 in the basis (l_0..l_P,r_e), N3 in (w_0..w_P,r_o); se,so: slopes of the interpolants of cos(pi t)-1, sin(pi t)
EX void setpar(int nc,const db*p){
  K.nc=nc;
  const I*q=(const I*)p;
  for(int i=0;i<=nc;i++){
    K.nd[i]=*q++;
  }
  K.ex=true;
  for(int i=0;i<=nc;i++) if(K.nd[i].l!=K.nd[i].h) K.ex=false;
  for(int i=0;i<nc;i++)K.L[i]=*q++;
  K.eta=*q++;
  K.m=*q++;
  for(int i=0;i<=nc;i++)for(int j=0;j<=nc;j++)K.N2[i][j]=*q++;
  for(int i=0;i<=nc;i++)for(int j=0;j<=nc;j++)K.N3[i][j]=*q++;
  for(int i=0;i<nc;i++)for(int j=0;j<nc;j++)K.NM[i][j]=*q++;
  for(int i=0;i<nc;i++)K.t2[i]=*q++;
  for(int i=0;i<nc;i++)K.t3[i]=*q++;
  for(int i=0;i<nc;i++)K.tM[i]=*q++;
  for(int i=0;i<nc;i++)K.se[i]=*q++;
  for(int i=0;i<nc;i++)K.so[i]=*q++;
}
const db TZ=-1e-250;
static inline F2 clipt(I t,I lo,I hi,I L){
  if(t.h<=lo.l) return {{0,0},{0,0}};
  if(t.l>=hi.h) return {L,{0,0}};
  I x=t-lo;
  I v={mn(mx(x.l,0),L.h),mn(mx(x.h,0),L.h)};
  if(t.l>=lo.l&&t.h<=hi.h) return {v,{1,1}};
  return {v,{0,1}};
}  // clip(t-lo,0,hi-lo)
// univariate basis functions over an interval t in [0,1]:  l_c, w_c , r_e, r_o ; and the same divided by t
struct Bas{
  F2 l[MP],w[MP],re,ro;
};
static F2 mvf(I nat,I d,I at,I t){
  db r=rad(t);
  I s=at+d*I{-r,r};
  return {cap(nat,s),d};
}
static void base(I t,Bas&b,bool quot,Bas&q){
  int nc=K.nc;
  if(t.l<0)t.l=0;
  if(t.h>1)t.h=1;
  if(t.l>t.h) t.l=t.h;
  I ie={0,0},io={0,0};
  I tm=mk(mid(t));
  I me={0,0},mo={0,0};
  I sde={0,0},sdo={0,0};  // slopes of the interpolant: hull over the cells met
  bool first=true;
  for(int c=0;c<nc;c++){
    I m0=mk(1)-K.nd[c+1],m1=mk(1)-K.nd[c];
    if(K.ex){
      m0=mk(1-K.nd[c+1].l);
      m1=mk(1-K.nd[c].l);
    }
    F2 a=clipt(t,K.nd[c],K.nd[c+1],K.L[c]),e=clipt(t,m0,m1,K.L[c]);
    b.l[c]={a.v+e.v,a.d+e.d};
    if(a.d.h>0&&e.d.h>0) b.l[c].d={0,1};
    b.w[c]={a.v-e.v,a.d-e.d};
    ie=ie+K.se[c]*b.l[c].v;
    io=io+K.so[c]*b.w[c].v;
    F2 am=clipt(tm,K.nd[c],K.nd[c+1],K.L[c]),em=clipt(tm,m0,m1,K.L[c]);
    me=me+K.se[c]*(am.v+em.v);
    mo=mo+K.so[c]*(am.v-em.v);
    if(a.d.h>0){
      if(first){
        sde=K.se[c];
        sdo=K.so[c];
        first=false;
      } else {
        sde=hull(sde,K.se[c]);
        sdo=hull(sdo,K.so[c]);
      }
    }
    if(e.d.h>0){
      if(first){
        sde=K.se[c];
        sdo=-K.so[c];
        first=false;
      } else {
        sde=hull(sde,K.se[c]);
        sdo=hull(sdo,-K.so[c]);
      }
    }
  }
  I pt=PI_*t;
  I c=Cos(pt),s=Sin(pt),cm=Cos(PI_*tm),sm=Sin(PI_*tm);
  I de=-(PI_*s)-sde,dO=PI_*c-sdo;
  b.re=mvf(c-mk(1)-ie,de,cm-mk(1)-me,t);
  b.ro=mvf(s-io,dO,sm-mo,t);
  if(!quot) return;
  I it=inv(t);
  auto dv=[&](F2 f)->F2{
    if(f.v.l==0&&f.v.h==0) return {{0,0},{0,0}};
    if(t.l<=0) return {{-INF,INF},{-INF,INF}};
    I v=f.v*it;
    I d=(f.d-v)*it;
    return {v,d};
  };
  for(int c2=0;c2<nc;c2++){
    q.l[c2]=dv(b.l[c2]);
    q.w[c2]=dv(b.w[c2]);
  }
  if(t.h<=K.nd[1].l){
    q.l[0]={{1,1},{0,0}};
    q.w[0]={{1,1},{0,0}};
    I h=mk(.5)*pt;
    F2 z=Fsinc(h),z2=Fsinc(pt);
    I k=mk(.5)*(PI_*PI_);
    I d=-(k*(sqr(z.v)+t*(z.v*(z.d*PI_))));
    I nat=-(k*(t*sqr(z.v)))-K.se[0];
    F2 zm=Fsinc(mk(.5)*(PI_*tm));
    I at=-(k*(tm*sqr(zm.v)))-K.se[0];
    q.re=mvf(nat,d,at,t);
    q.ro={PI_*z2.v-K.so[0],PI_*(PI_*z2.d)};
  }
  else {
    q.re=dv(b.re);
    q.ro=dv(b.ro);
    for(int c2=0;c2<nc;c2++) if(t.l>0){
      db r=rad(t);
      I im=inv(tm);
      F2 am=clipt(tm,K.nd[c2],K.nd[c2+1],K.L[c2]),em=clipt(tm,mk(1)-K.nd[c2+1],mk(1)-K.nd[c2],K.L[c2]);
      q.l[c2].v=cap(q.l[c2].v,(am.v+em.v)*im+q.l[c2].d*I{-r,r});
      q.w[c2].v=cap(q.w[c2].v,(am.v-em.v)*im+q.w[c2].d*I{-r,r});
    }
  }
}
struct KV{
  D O,A2,A3,M;
  I sg;
  bool lin;
};  // lin: all four depend on nu as (1+eta), sg t2_0, t3_0, sg tM_0 times nu
// kernel parts divided by P; nu = min(1,(1-S)/P) ; valid for P<=S
static KV ker(const D&P,const D&S,const D&nu0){
  int nc=K.nc;
  bool c0=mn(P.v.h,(mk(1)-S.v).h)<=K.L[0].l, lin=c0&&nu0.v.l<1&&nu0.v.h>=1;
  D nu=lin?cst(1.):nu0;
  Bas bp,qp,bs,dum;
  base(P.v,bp,true,qp);
  base(S.v,bs,false,dum);
  KV r;
  I one={1,1};
  D sp=ch(P,Fsinc(PI_*P.v));
  {
    F2 z=Fsinc(PI_*P.v);
    sp=ch(P,{PI_*z.v,PI_*(PI_*z.d)});
    if(P.v.h>.9){
      I s=Sin(PI_*P.v),c=Cos(PI_*P.v),i=inv(P.v);
      I v=s*i;
      sp=ch(P,{v,(PI_*c-v)*i});
    }
  }
  D ss=ch(S,{Sin(PI_*S.v),PI_*Cos(PI_*S.v)});
  r.O=(one+K.eta)*nu-(mk(.5)*K.eta)*(sp*ss);
  D lp[MP+1],wp[MP+1],ls[MP+1],ws[MP+1];
  for(int c=0;c<nc;c++){
    lp[c]=ch(P,qp.l[c]);
    wp[c]=ch(P,qp.w[c]);
    ls[c]=ch(S,bs.l[c]);
    ws[c]=ch(S,bs.w[c]);
  }
  lp[nc]=ch(P,qp.re);
  wp[nc]=ch(P,qp.ro);
  ls[nc]=ch(S,bs.re);
  ws[nc]=ch(S,bs.ro);
  r.A2=cst(0.);
  r.A3=cst(0.);
  r.M=cst(0.);
  for(int j=0;j<=nc;j++){
    D a=cst(0.),b=cst(0.),c=cst(0.);
    for(int i=0;i<=nc;i++){
      a=a+K.N2[i][j]*lp[i];
      b=b+K.N3[i][j]*wp[i];
      if(i<nc&&j<nc) c=c+K.NM[i][j]*lp[i];
    }
    r.A2=r.A2+a*ls[j];
    r.A3=r.A3+b*ws[j];
    if(j<nc) r.M=r.M+c*ls[j];
  }
  // sg = -1 if P,S lie on different sides of 1/2, else +1.  Only pairs with P<=S occur in the domain; for P>S the rule below continues sg*br as a
  // continuous function, which is needed because the centre of a box may lie outside the domain.
  I sg=(S.v.h<=.5||P.v.l>=.5)?one:(P.v.h<=.5&&S.v.l>=.5)?-one:I{-1,1};
  for(int c=0;c<nc;c++){
    D mnp;
    // mnp = mn_c/P with mn_c=clip(min(P,1-S)-node_c,0,L_c)
    I s1=mk(1)-S.v;
    db mh=mn(P.v.h,s1.h);
    if(c==0){
      if(c0) mnp=nu;
      else mnp=Min(nu,cst(K.L[0])/P);
    }
    else if(mh<=K.nd[c].l) mnp=cst(0.);
    else {
      D mu=Min(P,1.-S);
      mnp=ch(mu,clipt(mu.v,K.nd[c],K.nd[c+1],K.L[c]))/P;
    }
    D br=mnp-inv(K.L[c])*(wp[c]*ws[c]);
    r.A2=r.A2+(K.t2[c]*sg)*br;
    r.A3=r.A3+K.t3[c]*br;
    r.M=r.M+(K.tM[c]*sg)*br;
  }
  r.sg=sg;
  r.lin=lin;
  return r;
}
const I PI2={1.5707963267948966,1.5707963267948968}, PI4={0.7853981633974483,0.7853981633974484};
const I iPI4={1.2732395447351625,1.2732395447351628};
// psi'(e)/e with psi=(4/pi)atan e, psi'=min(psi,2-psi)
static D psr(const D&e){
  D a=iPI4*atanc(e);
  if(e.v.h<=1) return a;
  D at=e*atanc(e);
  D b=(2.-iPI4*at)/e;
  if(e.v.l>=1) return b;
  return Min(a,b);
}
// geometry of a triple: C, del=D/A, delq=D/(A q), X=sin(s-a)/sin s, Yr=sin(s-b)/(rho sin s), rho=A/B
struct Geo{
  D A,B,q,rho,rb;
  D C,del,delq,X,Yr;
};  // rb=(1-B)/A
static const int NT=5;
// values at the centre of the box, used to sharpen five intermediate quantities by the mean value form
struct Cen{
  I v[NT];
  db c[3],h[3];
  bool on;
};
static void tight(D&x,const Cen*c,int k){
  if(!c) return;
  I s=c->v[k];
  for(int i=0;i<3;i++) s=s+x.d[i]*I{-c->h[i],c->h[i]};
  if(fin(s)) x.v=cap(x.v,s);
}
static void geom(Geo&g,const Cen*cen,I*out){
  const D&A=g.A,&B=g.B,&q=g.q,&rho=g.rho;
  D a=PI2*A,b=PI2*B;
  D k2=ch(q,{I{0,0},I{0,0}});
  {
    I t=sqr(q.v);
    I i=inv(mk(1)+t);
    I v={dn(t.l/(1+t.l)*(1-4e-16)),up(t.h/(1+t.h)*(1+4e-16))};
    k2=ch(q,{v,mk(2)*(q.v*sqr(i))});
  }
  D sa=sinc(a),sb=sinc(b),sab=sinc(.5*(a+b));
  D X=(PI4*PI4)*(sq((1.+rho)*sab)-(4.*rho)*(sa*sb*k2));
  D sx=Sq(X);
  D u=B*sx;
  D gam=iPI4*(sx*asinc(u));
  tight(gam,cen,0);
  if(out)out[0]=gam.v;
  g.C=B*gam;
  tight(g.C,cen,1);
  if(out)out[1]=g.C.v;
  D Ssum=1.+rho+gam;
  D s=PI4*(A+B+g.C);
  D BoS=2.*inv(Ssum);
  D is=inv(sinc(s));
  D qk=ch(q,{I{0,0},I{0,0}});
  {
    I t=sqr(q.v),i=inv(mk(1)+t);
    I v=q.v*i;
    I d=(mk(1)-t)*sqr(i);
    I qm=mk(mid(q.v));
    I vm=qm*inv(mk(1)+sqr(qm));
    db r=rad(q.v);
    qk=ch(q,{cap(v,vm+d*I{-r,r}),d});
  }
  D W=PI2*(sa*qk*BoS*sb*is);
  D w=A*(q*W);
  w=capv(w,{0,.87});  // sin((a+b-c)/2)<=sin(60.26 deg)<.8684 for a,b<=90 deg, psi_z>=59.49 deg (q<=1.75)
  g.delq=iPI4*(W*asinc(w));
  tight(g.delq,cen,2);
  if(out)out[2]=g.delq.v;
  g.del=q*g.delq;
  D dd=PI4*(A*g.del);
  D sma=s-a;
  sma=capv(sma,{0,3.2});
  g.X=(1.+gam-rho)*inv(Ssum)*sinc(sma)*is;
  tight(g.X,cen,3);
  if(out)out[3]=g.X.v;
  D amd=capv(a-dd,{0,3.2});
  g.Yr=(1.-.5*g.del)*BoS*sinc(amd)*is;
  tight(g.Yr,cen,4);
  if(out)out[4]=g.Yr.v;
}
// R = G/(A q); type ty: +1 (C<=1), -1 (C>=1); alt: the term D+2min((A+B-1)_+,D) is replaced by its upper bound 3D.
// (A+B-1)_+ = A(1-nz) with nz=min(1,rb).  For C<=1 one has (A+B-1)_+ <= D, so the minimum may be dropped.
static D Rty(const Geo&g,int ty,bool alt,D*parts=0){
  const D&A=g.A,&B=g.B,&q=g.q;
  D Cp=ty>0?g.C:2.-g.C;
  Cp.v.h=mn(Cp.v.h,1);
  if(Cp.v.l>Cp.v.h)Cp.v.l=Cp.v.h;
  I e1=mk(1)+K.eta;
  D one=cst(1.);
  D D_=A*g.del;
  D nz=Min(one,g.rb);
  D L;
  if(alt||ty<0) L=3.*g.delq;
  else {
    D o=1.-nz;
    o.v.l=mx(o.v.l,0);
    if(o.v.h<=1e-250) L=g.delq;
    else {
      D t=o/q;
      I dq=g.delq.v;
      D m= (o.v.l>=up(q.v.h*dq.h))?g.delq:q.v.l>.05?t:Min(t,g.delq);
      L=g.delq+2.*m;
    }
  }
  D hd=.5*D_;
  D br=Sn(PI_*(g.C+hd))-Sn(PI_*(A-hd))-Sn(PI_*(B-hd));
  D r=e1*L+(K.eta*PI2)*(g.delq*sinc(PI2*D_)*br);
  if(parts)parts[0]=r;
  auto add=[&](const KV&k,const D&nu,const D&e,const D&f,int so){  // e = tan(half deviation), f=e/(normaliser)
    D i=inv(1.+sq(e));
    D ef=e*f*i;
    D c1=2.*ef, c2=4.*(ef*i), c3=c2*((1.-sq(e))*i);
    D t=c1*k.O;
    D u=c3*k.A3;
    D pm=f*psr(e);
    D s=-(c2*k.A2)-pm*k.M;
    if(so>0) s=s+t+u;
    else s=s-t-u;
    if(k.lin&&!(nu.v.l==1&&nu.v.h==1)){
      D w=e1*c1+K.t3[0]*c3;
      if(so<0) w=-w;
      w=w-(K.t2[0]*k.sg)*c2-(K.tM[0]*k.sg)*pm;
      s=s+w*(nu-1.);
    }
    return s;
  };
  D z=add(ker(A,B,nz),nz,q,one,1);
  if(parts)parts[1]=z;
  D rx=g.rb-1.+g.del;
  if(ty<0) rx=-rx;
  rx.v.l=mx(rx.v.l,0);
  rx.v.h=mx(rx.v.h,0);
  D nx=Min(one,rx);
  D x=add(ker(A,Cp,nx),nx,q*g.X,g.X,-ty);
  if(parts)parts[2]=x;
  D ny=Min(one,(1.-Cp)/B);
  D y=add(ker(B,Cp,ny),ny,q*(g.rho*g.Yr),g.Yr,-ty);
  if(parts)parts[3]=y;
  return r+z+x+y;
}
static void chart(int ct,const I*b,Geo&g){
  D v[3];
  for(int i=0;i<3;i++){
    v[i]=cst(b[i]);
    v[i].d[i]={1,1};
  }
  g.q=v[2];
  if(ct==0){
    g.rho=v[0];
    g.B=v[1];
    g.A=v[0]*v[1];
    g.rb=(1.-v[1])/g.A;
  }
  else if(ct==1){
    g.A=v[0];
    D bb=v[0]*v[1];
    g.B=1.-bb;
    g.rho=g.A/g.B;
    g.rb=v[1];
  }
  else {
    D bb=v[1];
    g.A=v[0]*bb;
    g.B=1.-bb;
    g.rho=g.A/g.B;
    g.rb=inv(v[0]);
    if(b[0].l<=0){
      g.rb.v={dn(1/b[0].h),INF};
      for(int i=0;i<3;i++) g.rb.d[i]={-INF,INF};
    }
  }
}
// ct = chart: 0 (A/B,B,q), 1 (A,(1-B)/A,q), 2 (A/(1-B),1-B,q).  cen=0 for the evaluation at the centre of a box.
// returns 2 if the box contains no point of the domain, else 0 and an enclosure of R and its gradient
static int evalR(int ct,const I*b,const Cen*cen,I*cout,bool alt,D&R,Geo&g,D*parts=0){
  chart(ct,b,g);
  geom(g,cen,cout);
  I C=g.C.v;
  I sn={-1,1};  // sign of 1-C, normalised near the crossing: (1-C)/A or (1-C)/b
  if(ct==1) sn=(b[1]-mk(1))+g.del.v;
  else if(ct==2) sn=mk(1)-b[0]*(mk(1)-g.del.v);
  if(cen&&ct==1&&(b[1]+sn).h<0) return 2;
  if(cen&&ct==2&&(mk(1)+sn).h<0) return 2;  // C'<B
  db ghi=g.C.v.h-g.B.v.l;
  if(cen&&g.del.v.l>1) return 2;  // (C-B)/A=1-del<0
  if(cen&&ghi<0) return 2;
  if(cen&&dn(C.l+g.B.v.l)>2) return 2;
  // p: the box may contain points with C<=1, m: with C>=1.  If both, the hull of both formulas is taken, for a box and for a centre alike.
  bool p=C.l<=1&&sn.h>=0,m=C.h>=1&&sn.l<=0;
  if(!p&&!m) p=m=true;
  if(p) R=Rty(g,1,alt,parts);
  if(m){
    D r2=Rty(g,-1,alt,parts);
    R=p?hull(R,r2):r2;
  }
  return 0;
}
EX int evalpt(int ct,const db*v,db*out){
  I b[3]={mk(v[0]),mk(v[1]),mk(v[2])};
  D R;
  Geo g;
  D pt[4];
  evalR(ct,b,0,0,false,R,g,pt);
  out[0]=R.v.l;
  out[1]=R.v.h;
  for(int i=0;i<3;i++){
    out[2+2*i]=R.d[i].l;
    out[3+2*i]=R.d[i].h;
  }
  out[8]=mid(g.A.v);
  out[9]=mid(g.B.v);
  out[10]=mid(g.C.v);
  for(int i=0;i<4;i++) out[11+i]=mid(pt[i].v);
  out[15]=mid(g.del.v);
  return 0;
}
EX int evalbox(int ct,const db*v,db*out){
  I b[3]={{v[0],v[1]},{v[2],v[3]},{v[4],v[5]}};
  Cen ce;
  I pb[3];
  for(int i=0;i<3;i++){
    ce.c[i]=mid(b[i]);
    ce.h[i]=rad(b[i]);
    pb[i]=mk(ce.c[i]);
  }
  D Rc,R;
  Geo g;
  evalR(ct,pb,0,ce.v,false,Rc,g);
  int s=evalR(ct,b,&ce,0,false,R,g);
  out[0]=R.v.l;
  out[1]=R.v.h;
  for(int i=0;i<3;i++){
    out[2+2*i]=R.d[i].l;
    out[3+2*i]=R.d[i].h;
  }
  out[8]=Rc.v.l;
  out[9]=Rc.v.h;
  out[10]=g.C.v.l;
  out[11]=g.C.v.h;
  return s;
}
