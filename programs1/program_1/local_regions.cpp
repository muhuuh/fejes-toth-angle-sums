// Local regions: isosceles triples in the crossing region, tube, frame (text, sections 1.11 to 1.13).
// S = second order jet: value, gradient, Hessian (packed: 00,01,02,11,12,22) in 3 variables.
#include "kernels.h"
static const int IX[3][3]={{0,1,2},{1,3,4},{2,4,5}};
struct F3{
  I v,d,s;
};
struct S{
  I v,d[3],h[6];
};
static S cs(I a){
  S r;
  r.v=a;
  for(int i=0;i<3;i++)r.d[i]={0,0};
  for(int i=0;i<6;i++)r.h[i]={0,0};
  return r;
}
static S cs(db a){
  return cs(mk(a));
}
static S var(I a,int k){
  S r=cs(a);
  r.d[k]={1,1};
  return r;
}
static S operator+(const S&a,const S&b){
  S r;
  r.v=a.v+b.v;
  for(int i=0;i<3;i++)r.d[i]=a.d[i]+b.d[i];
  for(int i=0;i<6;i++)r.h[i]=a.h[i]+b.h[i];
  return r;
}
static S operator-(const S&a){
  S r;
  r.v=-a.v;
  for(int i=0;i<3;i++)r.d[i]=-a.d[i];
  for(int i=0;i<6;i++)r.h[i]=-a.h[i];
  return r;
}
static S operator-(const S&a,const S&b){
  return a+(-b);
}
static S operator*(I c,const S&a){
  S r;
  r.v=c*a.v;
  for(int i=0;i<3;i++)r.d[i]=c*a.d[i];
  for(int i=0;i<6;i++)r.h[i]=c*a.h[i];
  return r;
}
static S operator*(db c,const S&a){
  return mk(c)*a;
}
static S operator+(I c,const S&a){
  S r=a;
  r.v=c+a.v;
  return r;
}
static S operator-(db c,const S&a){
  return mk(c)+(-a);
}
static S operator*(const S&a,const S&b){
  S r;
  r.v=a.v*b.v;
  for(int i=0;i<3;i++)r.d[i]=a.v*b.d[i]+b.v*a.d[i];
  for(int i=0;i<3;i++)for(int j=i;j<3;j++){
    int k=IX[i][j];
    r.h[k]=a.v*b.h[k]+b.v*a.h[k]+a.d[i]*b.d[j]+a.d[j]*b.d[i];
  }
  return r;
}
static S ch(const S&a,F3 f){
  S r;
  r.v=f.v;
  for(int i=0;i<3;i++)r.d[i]=f.d*a.d[i];
  for(int i=0;i<3;i++)for(int j=i;j<3;j++){
    int k=IX[i][j];
    I q=i==j?sqr(a.d[i]):a.d[i]*a.d[j];
    r.h[k]=f.d*a.h[k]+f.s*q;
  }
  return r;
}
static S inv(const S&a){
  I i=inv(a.v);
  return ch(a,{i,-sqr(i),mk(2)*(i*sqr(i))});
}
static S Sn(const S&a){
  I s=Sin(a.v),c=Cos(a.v);
  return ch(a,{s,c,-s});
}
static S Cs(const S&a){
  I s=Sin(a.v),c=Cos(a.v);
  return ch(a,{c,-s,-c});
}
static I Asin(I x){
  x=cap(x,{-1,1});
  return {asin(x.l)-1e-15,asin(x.h)+1e-15};
}
static S As(const S&a){
  I w=inv(Sqrt(mk(1)-sqr(a.v)));
  return ch(a,{Asin(a.v),w,a.v*(w*sqr(w))});
}
// exact (rational) coefficient tables of the top cell: A2,A3,M at (1-p,1-s), p>=s, computed exactly in prove.py and passed as intervals
struct Top{
  I a0,a1,a2,c0,c1,c2, b0,b1,b2, m0,m1,m2;
};
static Top TP;
static I LOW[8],B0,B1;
static I ETA,MM,T20,T30,TM0,L0;
EX void settop(const db*p){
  const I*q=(const I*)p;
  I*r=(I*)&TP;
  for(int i=0;i<12;i++) r[i]=q[i];
  for(int i=0;i<8;i++) LOW[i]=q[12+i];
  for(int i=0;i<2;i++) (i?B1:B0)=q[20+i];
  ETA=K.eta;
  MM=K.m;
  T20=K.t2[0];
  T30=K.t3[0];
  TM0=K.tM[0];
  L0=K.L[0];
}
// A2 = a0+a1(p+s)+a2 ps + c0(Cp+Cs)+c1(p Cs+s Cp)+c2 Cp Cs + t20 (s-ps/L0), Cp=1-cos(pi p);  A3 = b0 ps + b1(p Ss+s Sp)+b2 Sp Ss + t30(s-ps/L0);  M = m0+m1(p+s)+m2 ps + tM0(s-ps/L0)
static S Ctop(const S&p){
  return 1.-Cs(PI_*p);
}
static S Stop(const S&p){
  return Sn(PI_*p);
}
static S Rs(const S&p){
  I x=PI_*p.v;
  if(x.l<0)x.l=0;
  if(x.h<0)x.h=0;
  I lo=mk(x.l)-Sin(mk(x.l)),hi=mk(x.h)-Sin(mk(x.h));
  return ch(p,{I{mx(lo.l,0),hi.h},PI_*(mk(1)-Cos(x)),PI_*(PI_*Sin(x))});
}  // R(p)=pi p-sin(pi p), increasing

static void top(const S&p,const S&s,S&O,S&A2,S&A3,S&M){
  S Cp=Ctop(p),Cs_=Ctop(s),Sp=Stop(p),Ss=Stop(s),ps=p*s,br=s-inv(L0)*ps;
  O=(mk(1)+ETA)*s-(mk(.5)*ETA)*(Sp*Ss);
  A2=TP.a0+TP.a1*(p+s)+TP.a2*ps+TP.c0*(Cp+Cs_)+TP.c1*(p*Cs_+s*Cp)+TP.c2*(Cp*Cs_)+T20*br;
  {
    S Rp=Rs(p),Rq=Rs(s);
    A3=B0*ps-B1*(p*Rq+s*Rp)+TP.b2*(Rp*Rq)+T30*br;
  }
  M=TP.m0+TP.m1*(p+s)+TP.m2*ps+TM0*br;
}
static S g0(const S&t){
  return 2.*t-Ctop(t);
}
const I i2PI={0.6366197723675813,0.6366197723675815};
// ---- frame: G(a,b,g) for type sg; br=1: |cos psi_z|=sg cos psi_z, br=2: |cos psi_z|=-sg cos psi_z
static S Vv(const S&p,const S&s,const S&x,db sg){
  S O,A2,A3,M;
  top(p,s,O,A2,A3,M);
  S E0=(mk(-.25)*ETA)*(g0(p)+g0(s))+(mk(.5)*(mk(1)+ETA))*(1.-2.*p)-(mk(.5)*ETA)*(Cs(PI_*p)*Cs(PI_*s));
  return E0+O*x-(1.-x*x)*(A2+x*A3)-M*(1.-i2PI*As(sg*x));
}
static S Gframe(const S&a,const S&b,const S&g,db sg,int br=1){
  S sa=Sn(PI2*a),sb=Sn(PI2*b),sc=Sn(PI2*g),ia=inv(Cs(PI2*a)),ib=inv(Cs(PI2*b)),ic=inv(Cs(PI2*g));
  S xz=(sg*sc-sa*sb)*(ia*ib),xx=(sg*sb-sa*sc)*(ia*ic),xy=(sg*sa-sb*sc)*(ib*ic);
  return 1.5-(a+b+g)+Vv(a,b,xz,br==1?sg:-sg)+Vv(a,g,xx,sg)+Vv(b,g,xy,sg);
}
EX void framept(const db*v,db sg,db*o){
  S a=var(mk(v[0]),0),b=var(mk(v[1]),1),g=var(mk(v[2]),2);
  S G=Gframe(a,b,g,sg);
  o[0]=G.v.l;
  o[1]=G.v.h;
  for(int i=0;i<3;i++){
    o[2+2*i]=G.d[i].l;
    o[3+2*i]=G.d[i].h;
  }
  for(int i=0;i<6;i++){
    o[8+2*i]=G.h[i].l;
    o[9+2*i]=G.h[i].h;
  }
}
// Upper bound of E(a,beta,t) = int_0^1 [H_ab + t H_ag + s beta (H_bb + 2t H_bg + t^2 H_gg)](a, s beta a, s beta t a) ds  over a box x=(a,beta,t).
// The s-integral is split into NS pieces: H is enclosed on each piece, the weight s is integrated exactly.  br=2: minus 2 m t/a0 is added.
static db FA0=1./16;  // a0
EX void setframe(double a){
  FA0=a;
}
static I framecond(const I*x,db sg,int br,int NS){
  I tot={0,0};
  for(int k=0;k<NS;k++){
    I be={dn(dn(x[1].l*k)/NS),up(up(x[1].h*(k+1))/NS)};
    S a=var(x[0],0),b=var(x[0]*be,1),g=var(x[0]*(be*x[2]),2);
    S G=Gframe(a,b,g,sg,br);
    I t=x[2];
    I bm=x[1]*(mk(2*k+1)*inv(mk(2*NS)));
    tot=tot+G.h[1]+t*G.h[2]+bm*(G.h[3]+mk(2)*(t*G.h[4])+sqr(t)*G.h[5]);
  }
  I r=mk(1)*inv(mk(NS))*tot;
  if(br==2) r=r-mk(2)*(MM*(x[2]*inv(mk(FA0))));
  return r;
}
// ---- isosceles triples C=B=1-b: smooth part G_s(A,b) and kink part T(A,b)
static S Giso(const S&A,const S&b){
  S cb=Cs(PI2*b),sb=Sn(PI2*b),sa=Sn(PI4*A),ca=Cs(PI4*A);
  S r=sa*inv(cb);
  S cphi=1.-2.*(r*r);
  S phi=(mk(2)*i2PI)*As(r);  // azimuth at the apex in units of 90 deg: (2/pi)*2 asin r
  S s2=1.-cphi*cphi;
  S x=(sa*inv(ca))*(sb*inv(cb));
  S O,A2,A3,M;
  top(b,b,O,A2,A3,M);
  S Cb=Cs(PI_*b);
  I e1=mk(1)+ETA;
  S Ky=(mk(-.5)*ETA)*g0(b)+(mk(.5)*e1)*(1.-2.*b)-(mk(.5)*ETA)*(Cb*Cb)+O*cphi-s2*(A2+cphi*A3)-M*phi;
  // K_z(A,1-b;x) without the terms mu=min(A,b):  A in the first cell, 1-b in the last cell
  S CA=Ctop(A),SA=Stop(A),Cbt=Ctop(b),Sb=Stop(b),Ab=A*b;
  // functions of A near 0:  l_0(A)=A, Co(A)-1=-CA ; near 1: l_0=2L0-b (others 2L_c), Co-1=-2+Cb
  S lA2=(LOW[0]+LOW[1]*b+LOW[2]*Cbt)*A+(LOW[3]+LOW[4]*b+LOW[5]*Cbt)*CA+(T20*inv(L0))*Ab;
  S lM=(LOW[6]+LOW[7]*b)*A+(TM0*inv(L0))*Ab;
  S RA=Rs(A),Rb=Rs(b);
  S lA3=B0*Ab-B1*(A*Rb+b*RA)+TP.b2*(RA*Rb)-(T30*inv(L0))*Ab;
  S lO=-((mk(.5)*ETA)*(SA*Sb));
  S E0=(mk(.25)*ETA)*g0(A)-(mk(.25)*ETA)*g0(b)+e1*(A+b-cs(.5))+(mk(.5)*ETA)*(Cs(PI_*A)*Cb);
  S Kz=E0+lO*x-(1.-x*x)*(lA2+x*lA3)-lM*(1.-i2PI*As(x));
  return A-2.*b+cs(.5)+Ky+2.*Kz;
}

EX void isopt(const db*v,db*o){
  S A=var(mk(v[0]),0),b=var(mk(v[1]),1);
  S G=Giso(A,b);
  o[0]=G.v.l;
  o[1]=G.v.h;
  for(int i=0;i<2;i++){
    o[2+2*i]=G.d[i].l;
    o[3+2*i]=G.d[i].h;
  }
  o[6]=G.h[1].l;
  o[7]=G.h[1].h;
}
// kink part T/A = 2 mu (x/A) k1(x),  k1=(1+eta)-x t20-(1-x^2)t30-(2/pi)tM0 asinc(x)
static D Tk(I Av,I bv){
  D A=cst(Av),b=cst(bv);
  A.d[0]={1,1};
  b.d[1]={1,1};
  D mu=Min(A,b);
  D ta=PI4*(sinc(PI4*A)/Cs(PI4*A));
  D tb=Sn(PI2*b)/Cs(PI2*b);
  D xA=ta*tb, x=A*xA;
  D k1=(mk(1)+ETA)-T20*x-T30*(1.-sq(x))-(i2PI*TM0)*asinc(x);
  return 2.*(mu*xA*k1);
}
EX void isokink(const db*v,db*o){
  D T=Tk({v[0],v[1]},{v[2],v[3]});
  o[0]=T.v.l;
  o[1]=T.v.h;
  o[2]=T.d[1].l;
  o[3]=T.d[1].h;
}
EX void isohess(const db*v,db*o){
  S A=var({v[0],v[1]},0),b=var({v[2],v[3]},1);
  S G=Giso(A,b);
  o[0]=G.h[1].l;
  o[1]=G.h[1].h;
}
// ---- tube: G in the variables (A,b,t), g=t b, type sg.
// P=A lies in one cell of the partition, S=1-s with s<=min(A,1-A,1/8): all pieces are smooth; br = branch of |cos psi_z| as above.
struct TF{
  S e2[MP+1],o[MP+1];
  S w0;
  db sgA;
};  // l_c(A), r_e(A); w_c(A), r_o(A)
static void tubef(const S&A,TF&f){
  Bas b,q;
  int nc=K.nc;
  base(A.v,b,false,q);
  I s=Sin(PI_*A.v),c=Cos(PI_*A.v),p2=PI_*PI_;
  for(int i=0;i<nc;i++){
    f.e2[i]=ch(A,F3{b.l[i].v,b.l[i].d,{0,0}});
    f.o[i]=ch(A,F3{b.w[i].v,b.w[i].d,{0,0}});
  }
  f.e2[nc]=ch(A,F3{b.re.v,b.re.d,-(p2*c)});
  f.o[nc]=ch(A,F3{b.ro.v,b.ro.d,-(p2*s)});
  f.sgA=A.v.h<=.5?-1.:1.;
}
static S VA(const S&A,const TF&f,const S&t,const S&x,db sg){
  int nc=K.nc;
  S Ct=Ctop(t),Rt=Rs(t);
  S O=(mk(1)+ETA)*t-(mk(.5)*ETA)*(Stop(A)*Stop(t));
  S r1=Ct+K.se[0]*t, r2=(PI_-K.so[0])*t-Rt;
  S a2=cs(0.),a3=cs(0.),mm=cs(0.);
  for(int i=0;i<=nc;i++){
    I u={0,0},v={0,0};
    for(int j=0;j<nc;j++){
      u=u+mk(2)*(K.N2[i][j]*K.L[j]);
      if(i<nc) v=v+mk(2)*(K.NM[i][j]*K.L[j]);
    }
    a2=a2+f.e2[i]*(u+(-K.N2[i][0])*t+K.N2[i][nc]*r1);
    a3=a3+f.o[i]*(K.N3[i][0]*t+K.N3[i][nc]*r2);
    if(i<nc) mm=mm+f.e2[i]*(v+(-K.NM[i][0])*t);
  }
  S br=t*(1.-inv(L0)*f.o[0]);
  a2=a2+(mk(f.sgA)*T20)*br;
  mm=mm+(mk(f.sgA)*TM0)*br;
  a3=a3+T30*br;
  return O*x-(1.-x*x)*(a2+x*a3)-mm*(1.-i2PI*As(sg*x));
}
static S TubeS(const I*x,db sg,int br,bool&out,I&xzv){
  S A=var(x[0],0),b=var(x[1],1),t=var(x[2],2),g=b*t;
  S a=PI2*A;
  S ia=inv(Sn(a)),ca=Cs(a),sb=Sn(PI2*b),sc=Sn(PI2*g),ib=inv(Cs(PI2*b)),ic=inv(Cs(PI2*g));
  S xz=(sg*sc-ca*sb)*(ia*ib),xx=(sg*sb-ca*sc)*(ia*ic),xy=(sg*ca-sb*sc)*(ib*ic);
  out=xz.v.h<-1||xx.v.l>1||xx.v.h<-1;
  xzv=xz.v;
  I e1=mk(1)+ETA,eh=mk(.5)*ETA;
  TF f;
  tubef(A,f);
  S Cb=Cs(PI_*b),Cg=Cs(PI_*g);
  S E=A+cs(.5)-b-g+(mk(2)*e1)*(A-cs(.5))+eh*g0(A)-eh*(g0(b)+g0(g))+eh*(Cs(PI_*A)*(Cb+Cg))+(mk(.5)*e1)*(1.-2.*b)-eh*(Cb*Cg);
  S O,A2,A3,M;
  top(b,g,O,A2,A3,M);
  S Y=O*xy-(1.-xy*xy)*(A2+xy*A3)-M*(1.-i2PI*As(sg*xy));
  return E+VA(A,f,b,xz,br==1?sg:-sg)+VA(A,f,g,xx,sg)+Y;
}
EX int tubeSpt(const db*v,db sg,db*o){
  I x[3]={mk(v[0]),mk(v[1]),mk(v[2])};
  bool out;
  I z;
  S G=TubeS(x,sg,1,out,z);
  if(z.h*sg<0) G=TubeS(x,sg,2,out,z);
  o[0]=G.v.l;
  o[1]=G.v.h;
  for(int i=0;i<3;i++){
    o[2+2*i]=G.d[i].l;
    o[3+2*i]=G.d[i].h;
  }
  for(int i=0;i<6;i++){
    o[8+2*i]=G.h[i].l;
    o[9+2*i]=G.h[i].h;
  }
  return 0;
}
static db BC=8;
EX void setbc(db c){
  BC=c;
}  // tube: b<=min(bT,A/BC,(1-A)/BC)
// upper bound of dG/db (t fixed) on the box: centre value + Hessian row
static db tubeub(const I*x,db sg,int&k){
  db u=-INF;
  k=0;
  I c[3]={mk(mid(x[0])),mk(mid(x[1])),mk(mid(x[2]))};
  bool out,o2;
  I z,z2;
  db sc[3]={0,0,0};
  TubeS(x,sg,1,out,z);
  if(out) return -INF;
  bool p=!(sg>0)||!(z.h<0), m=sg>0&&!(z.l>=0);  // if z is "not a number": both branches
  for(int br=1;br<=2;br++){
    if(br==1&&!p) continue;
    if(br==2&&!m) continue;
    S G=TubeS(x,sg,br,o2,z2),C=TubeS(c,sg,br,o2,z2);
    db s=C.d[1].h;
    for(int i=0;i<3;i++){
      db q=up(mag(G.h[IX[1][i]])*rad(x[i]));
      s=up(s+q);
      sc[i]=mx(sc[i],q);
    }
    u=mx(u,mn(s,G.d[1].h));
  }
  bool inf=false;
  for(int i=0;i<3;i++) if(!(sc[i]<1e100)) inf=true;
  if(inf) for(int i=0;i<3;i++) sc[i]=rad(x[i])*(i==1?8:1);
  for(int i=1;i<3;i++) if(sc[i]>sc[k]) k=i;
  return u;
}
// adaptive subdivision of the tube: dG/db < 0 at fixed (A,t)
EX long long runtube(db sg,const db*v,db minw,db bT,db*left,int maxl,int*nl,db*worst){
  struct BX{
    I b[3];
  };
  BX st[400];
  int sp=0;
  st[sp++]={{{v[0],v[1]},{v[2],v[3]},{v[4],v[5]}}};
  long long n=0;
  *nl=0;
  *worst=-INF;
  while(sp){
    BX x=st[--sp];
    bool ok=false;
    db u;
    int kk=-1;
    if(x.b[1].l>=mn(bT,mn(x.b[0].h,1-x.b[0].l)/BC)) {  // outside the tube region
      n++;
      continue;
    }
    u=tubeub(x.b,sg,kk);
    ok=u<-1e-7;
    if(ok){
      n++;
      continue;
    }
    db w[3];
    for(int i=0;i<3;i++) w[i]=x.b[i].h-x.b[i].l;
    w[1]*=4;
    int k=0;
    for(int i=1;i<3;i++) if(w[i]>w[k]) k=i;
    if(kk>=0) k=kk;
    if(w[k]<minw||sp>390){
      if(*nl<maxl){
        for(int i=0;i<3;i++){
          left[6*(*nl)+2*i]=x.b[i].l;
          left[6*(*nl)+2*i+1]=x.b[i].h;
        }
      }
      (*nl)++;
      if(u>*worst)*worst=u;
      if(*nl>200000) return n;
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
// frame: G/(ab) at (a,beta,t) is the mean of E(.,beta,t) over [0,a].  Cells 0=c_0<c_1<..<c_N=a0 with upper bounds h_i of E.  For a in the i-th cell the
// mean of the step function h over [0,a] is monotone in a, hence at most the larger one of its values at c_(i-1) and c_i.
// So max_i (sum_{j<=i} h_j (c_j-c_(j-1)))/c_i < 0 is enough.  Subdivision only in (beta,t).
EX long long runframe(db sg,const db*v,int K,db minw,db*left,int maxl,int*nl,db*worst){
  struct BX{
    I b[2];
  };
  BX st[400];
  int sp=0;
  st[sp++]={{{v[0],v[1]},{v[2],v[3]}}};
  long long n=0;
  *nl=0;
  *worst=-INF;
  int br=sg>1.5?2:1;
  db s=sg>1.5?1:sg;
  // cells in units a0/(64K): 16K cells of width 1, then 24K cells of width 2 (K a power of 2: all end points exact); s-pieces: about a/(2 cell width), 2..32K
  while(sp){
    BX x=st[--sp];
    I sum={0,0};
    db u=-INF;
    bool cut=false;
    for(int i=0;i<40*K;i++){
      int l=i<16*K?i:16*K+2*(i-16*K),w=i<16*K?1:2;
      I c[3]={{FA0*l/(64*K),FA0*(l+w)/(64*K)},x.b[0],x.b[1]};
      int ns=(l+w)/(2*w);
      ns=ns<2?2:ns;
      db h=framecond(c,s,br,ns).h;
      sum=sum+mk(w)*I{h,h};
      db m=(sum*inv(mk(l+w))).h;
      if(!(m<=u)) u=m;
      if(!(u<-1e-7)){
        cut=true;
        break;
      }
    }
    if(!cut){
      n++;
      if(u>*worst)*worst=u;
      continue;
    }
    db w0=x.b[0].h-x.b[0].l,w1=x.b[1].h-x.b[1].l;
    int k=w0>=w1?0:1;
    if((k?w1:w0)<minw||sp>390){
      n++;
      if(*nl<maxl){
        left[4**nl]=x.b[0].l;
        left[4**nl+1]=x.b[0].h;
        left[4**nl+2]=x.b[1].l;
        left[4**nl+3]=x.b[1].h;
      }
      ++*nl;
      continue;
    }
    db m=.5*(x.b[k].l+x.b[k].h);
    BX p=x,q=x;
    p.b[k].h=m;
    q.b[k].l=m;
    st[sp++]=p;
    st[sp++]=q;
  }
  return n;
}
// for test_library_functions.py: value and derivative enclosures of the elementary functions on [lo,hi]
EX void enclose(int f,double lo,double hi,double*o){
  I x={lo,hi};
  F2 r={{0,0},{0,0}};
  if(f==0) r={Sin(x),Cos(x)};
  if(f==1) r=Fsinc(x);
  if(f==2) r=Fasinc(x);
  if(f==3) r=Fatanc(x);
  if(f==4) r={Asin(x),{0,0}};
  o[0]=r.v.l;
  o[1]=r.v.h;
  o[2]=r.d.l;
  o[3]=r.d.h;
}
