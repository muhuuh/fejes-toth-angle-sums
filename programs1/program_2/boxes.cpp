// Second box program for G <= 0, written separately from program_1 (own intervals, own jets, own formulas for the geometry of a triple).
// Called from prove.py.  Nodes 0, 1/8, 1/4, 1/2 are fixed here.  A box is accepted only if the proved bound is < -1e-9 (MARG).
#include "intervals_and_jets.h"
#ifdef _WIN32
#define EX extern "C" __declspec(dllexport)
#else
#define EX extern "C" __attribute__((visibility("default")))
#endif
struct Constants{
  I eta,m,N2[4][4],N3[4][4],NM[3][3],t2[3],t3[3],tM[3],e1;
}
X;  // nodes 0,1/8,1/4,1/2
static const double HN[4]={0,.125,.25,.5},LC[3]={.125,.125,.25};
static void mkT();
EX void setX(const double*p){
  auto rd=[&](I&x){
    x={p[0],p[1]};
    p+=2;
  };
  rd(X.eta);
  rd(X.m);
  for(auto&r:X.N2)for(auto&x:r)rd(x);
  for(auto&r:X.N3)for(auto&x:r)rd(x);
  for(auto&r:X.NM)for(auto&x:r)rd(x);
  for(auto&x:X.t2)rd(x);
  for(auto&x:X.t3)rd(x);
  for(auto&x:X.tM)rd(x);
  X.e1=X.eta+C(1);
  mkT();
}
static const I HP={0.7853981633974483*2,1.5707963267948968};  // pi/2
static const I I2P=C(2)/PI, I4P=C(4)/PI;
// ---------- smooth kernels near S=1 (tube, frame), any order ----------
template<int O> struct KV{
  J<O> O_,A2,A3,M;
};
// pair (P,S)=(1-p,1-s), 0<=s<=p<=1/8
// written with the products p*s collected (exact algebra): e(1-p)=e(1)+(-p,0,0,x(p)), x(p)=1-cos(pi p)=2 sin^2(pi p/2); sin(pi p)=p f(p)
template<int O> KV<O> kerCorner(const J<O>&p,const J<O>&s){
  static const I e1[4]={C(.25),C(.25),C(.5),C(-2)};
  I a0={0,0},a3={0,0},ac={0,0},m0={0,0},mc={0,0};
  for(int i=0;i<4;i++){
    a0=a0+X.N2[0][i]*e1[i];
    a3=a3+X.N2[3][i]*e1[i];
    for(int k=0;k<4;k++)ac=ac+e1[i]*X.N2[i][k]*e1[k];
  }
  for(int i=0;i<3;i++){
    m0=m0+X.NM[0][i]*e1[i];
    for(int k=0;k<3;k++)mc=mc+e1[i]*X.NM[i][k]*e1[k];
  }
  KV<O> r;
  J<O> ps=p*s,fp=PI*jS(sq(p*PI)),fs=PI*jS(sq(s*PI)),ff=fp*fs,xp=2.*sq(jsin(p*HP)),xs=2.*sq(jsin(s*HP)),q=p+s;
  r.O_=X.e1*s-(X.eta*C(.5))*(ps*ff);
  r.A2=q*(-a0)+(xp+xs)*a3+ps*(X.N2[0][0]-C(8)*X.t2[0])+(xp*xs)*X.N2[3][3]-(p*xs+s*xp)*X.N2[0][3]+s*X.t2[0]+ac;
  r.M=q*(-m0)+ps*(X.NM[0][0]-C(8)*X.tM[0])+s*X.tM[0]+mc;
  r.A3=ps*((fp+fs)*X.N3[0][3]+ff*X.N3[3][3]+(X.N3[0][0]-C(8)*X.t3[0]))+s*X.t3[0];
  return r;
}
template<int O> J<O> E0corner(const J<O>&p,const J<O>&s){  // s<=p
  J<O> cp=jcos(p*PI),cs=jcos(s*PI);
  return (X.eta*C(.25))*((1.-cp-2.*p)+(1.-cs-2.*s))+(X.e1*C(.5))*(1.-2.*p)-(X.eta*C(.5))*(cp*cs);
}
// ---------- frame: G(a,b,g), A=1-a etc. , branch tau: |cos psi_z|=tau cos psi_z ----------
template<int O> J<O> Gframe(const J<O>&a,const J<O>&b,const J<O>&g,int sg,int tau){
  J<O> sa=jsin(a*HP),ca=jcos(a*HP),sb=jsin(b*HP),cb=jcos(b*HP),sc=jsin(g*HP),cc=jcos(g*HP);
  double s=sg;
  J<O> cz=(s*sc-sa*sb)/(ca*cb),cx=(s*sb-sa*sc)/(ca*cc),cy=(s*sa-sb*sc)/(cb*cc);
  J<O> G=1.5-a-b-g;
  auto add=[&](const J<O>&p,const J<O>&q,const J<O>&c,double t){
    KV<O> k=kerCorner(p,q);
    J<O> c2=sq(c);
    J<O> psi=1.-I2P*(t*(c*jAS(c2)));
    G=G+E0corner(p,q)+k.O_*c-(1.-c2)*(k.A2+c*k.A3)-k.M*psi;
  };
  add(a,b,cz,tau);
  add(a,g,cx,s);
  add(b,g,cy,s);
  return G;
}
// ---------- tube: H=G/A in (A,beta,t), b=beta A, g=t b ; A box inside one cell of the nodes ----------
template<int O> J<O> Htube(const J<O>&A,const J<O>&be,const J<O>&t,int sg,int tau){
  double s=sg;
  bool low=A.v.b<=.5;
  if(!low&&A.v.a<.5){
    bad=true;
    return K<O>(0.);
  }
  J<O> ga=t*be,b=be*A,g=ga*A,xa=A*HP,xb=b*HP,xg=g*HP;
  J<O> sa1=HP*jS(sq(xa)),ca=jcos(xa),sb1=HP*(be*jS(sq(xb))),cb=jcos(xb),sg1=HP*(ga*jS(sq(xg))),cg=jcos(xg);
  J<O> cz=(s*sg1-ca*sb1)/(sa1*cb),cx=(s*sb1-ca*sg1)/(sa1*cg),acy=(ca-s*(sq(A)*(sb1*sg1)))/(cb*cg),cy=s*acy;
  J<O> cz2=sq(cz),cx2=sq(cx),sz2=1.-cz2,sx2=1.-cx2;
  J<O> sY1=sa1*jsqrt(sz2)/cg, sY2A=A*sq(sY1);  // sinY/A , sin^2Y/A
  J<O> pz=1.-I2P*((double)tau*(cz*jAS(cz2))),px=1.-I2P*(s*(cx*jAS(cx2)));
  J<O> pyA=low? I2P*(sY1*jAS(sq(A*sY1))) : (1.-I2P*(acy*jAS(sq(acy))))/A;
  J<O> D1=1.-be+s*ga, m1=sg>0?1.-be:D1, D=A*D1;
  J<O> CC=A+(1.-b)-D;
  J<O> br=jsin((CC+D*.5)*PI)-jsin((A-D*.5)*PI)-jsin(((1.-b)-D*.5)*PI);
  J<O> H=X.e1*(D1+2.*m1)+X.eta*(HP*(D1*jS(sq(D*HP))))*br;
  // kernels (A,1-s)/A
  double lo=A.v.a,hi=A.v.b;
  int cell=-1;  // cell of [0,1]: 0:[0,1/8]1:[1/8,1/4]2:[1/4,1/2]3:[1/2,3/4]4:[3/4,7/8]5:[7/8,1]
  static const double E[7]={0,.125,.25,.5,.75,.875,1};
  for(int i=0;i<6;i++)if(lo>=E[i]&&hi<=E[i+1]){
    cell=i;
    break;
  }
  if(cell<0){
    bad=true;
    return H;
  }
  J<O> iA=cell?inv(A):K<O>(1.);
  J<O> l[4],w[4];
  auto k0=[&](double c){
    return K<O>(c);
  };
  if(cell==0){
    l[0]=k0(1);
    l[1]=l[2]=k0(0);
    w[0]=k0(1);
    w[1]=w[2]=k0(0);
  }
  else for(int c=0;c<3;c++){  // l_c(A)/A, w_c(A)/A
    int mc=5-c;  // mirror cell
    if(cell<c){
      l[c]=k0(0);
      w[c]=k0(0);
    } else if(cell==c){
      l[c]=1.-HN[c]*iA;
      w[c]=l[c];
    }
    else if(cell<mc){
      l[c]=LC[c]*iA;
      w[c]=LC[c]*iA;
    }
    else if(cell==mc){
      double z=1-HN[c+1];
      l[c]=1.-(z-LC[c])*iA;
      w[c]=(1-HN[c])*iA-1.;
    }
    else {
      l[c]=(2*LC[c])*iA;
      w[c]=k0(0);
    }
  }
  J<O> pA=A*PI;
  l[3]=C(-.5)*(PI*PI)*(A*sq(jS(sq(xa))));
  w[3]=PI*jS(sq(pA));  // (cos-1)/A = -2 sin^2(pi A/2)/A , sin(pi A)/A
  double sgn=low?-1:1;
  auto pair=[&](const J<O>&ss,const J<O>&s1,const J<O>&c,double base,const J<O>&s2,const J<O>&psi){  // ss=s, s1=s/A
    J<O> sp=jsin(ss*PI);
    J<O> f[4]={.25-ss,k0(.25),k0(.5),-jcos(ss*PI)-1.};
    J<O> Oq=X.e1*s1-(X.eta*C(.5))*(w[3]*sp);
    J<O> brq=s1-8.*(w[0]*ss);
    J<O> A2=(C(sgn)*X.t2[0])*brq,M=(C(sgn)*X.tM[0])*brq,A3=X.t3[0]*brq;
    for(int i=0;i<4;i++){
      J<O> u=K<O>(0.);
      for(int j=0;j<4;j++)u=u+f[j]*X.N2[i][j];
      A2=A2+l[i]*u;
      if(i<3){
        J<O> v=K<O>(0.);
        for(int j=0;j<3;j++)v=v+f[j]*X.NM[i][j];
        M=M+l[i]*v;
      }
      A3=A3+w[i]*(ss*X.N3[i][0]+sp*X.N3[i][3]);
    }
    H=H+Oq*(c+base)-s2*(A2+c*A3)-M*psi;
  };
  pair(b,be,cz,1,sz2,pz);
  pair(g,ga,cx,-s,sx2,px);
  KV<O> k=kerCorner(b,g);
  H=H-s*(k.O_*(sY2A/(1.+acy)))-sY2A*(k.A2+cy*k.A3)-k.M*pyA;
  return H;
}
// ---------- main chart 0: (A/B,B,q); crossing charts 1: (A,(1-B)/A,q), 2: (A/(1-B),1-B,q) ----------
template<int O> J<O> lq(const J<O>&S,int c){  // l_c(S)
  if(c==0){
    J<O> z=S-.875;
    return jmin(S,K<O>(.125))+(z.v.b<=0?K<O>(0.):z.v.a>=0?z:jmax(z,K<O>(0.)));
  }
  return clamp(S-HN[c],LC[c])+clamp(S-(1-HN[c+1]),LC[c]);
}
template<int O> J<O> wq(const J<O>&S,int c){
  J<O> u=jmin(S,1.-S);
  if(c==0)return jmin(u,K<O>(.125));
  return clamp(u-HN[c],LC[c]);
}
// interpolation form: cos(pi t)-1 = sum se_c l_c(t) + r_e(t), sin(pi t) = sum so_c w_c(t) + r_o(t); coefficient matrices in the basis (pl, r)
static I se_[3],so_[3],T2_[4][4],T3_[4][4];
static void mkT(){
  for(int c=0;c<3;c++){
    I a=C(HN[c])*PI,b=C(HN[c+1])*PI;
    se_[c]=(icos(b)-icos(a))*C(1/LC[c]);
    so_[c]=(isin(b)-isin(a))*C(1/LC[c]);
  }
  auto tr=[&](const I N[4][4],const I*a,I T[4][4]){
    for(int c=0;c<3;c++){
      for(int d=0;d<3;d++)T[c][d]=N[c][d]+a[c]*N[3][d]+N[c][3]*a[d]+a[c]*a[d]*N[3][3];
      T[c][3]=N[c][3]+a[c]*N[3][3];
      T[3][c]=T[c][3];
    }
    T[3][3]=N[3][3];
  };
  tr(X.N2,se_,T2_);
  tr(X.N3,so_,T3_);
}
template<int O> J<O> rem(const J<O>&S,bool odd){  // r_o(S) or r_e(S): value by centre + derivative, derivative = trig' - slope (hull over the cells met; cell 0 continues beyond 0 and 1)
  static const double E[7]={-9,.125,.25,.5,.75,.875,9};
  static const int cc[6]={0,1,2,2,1,0};
  I s=S.v;
  double m=.5*(s.a+s.b);
  auto pt=[&](I x){
    I r=odd?isin(x*PI):icos(x*PI)-C(1);
    for(int c=0;c<3;c++){
      J<0> z=K<0>(x);
      r=r-(odd?so_[c]*wq(z,c).v:se_[c]*lq(z,c).v);
    }
    return r;
  };
  I sl={1e9,-1e9};
  for(int i=0;i<6;i++)if(s.b>=E[i]&&s.a<=E[i+1]){
    I z=odd?(i<3?so_[cc[i]]:-so_[cc[i]]):se_[cc[i]];
    sl=hull(sl,z);
  }
  I d=(odd?PI*icos(s*PI):-(PI*isin(s*PI)))-sl;
  I v=pt(C(m))+d*(s-C(m));
  J<O> r;
  r.v=v;
  FD r.d[i]=d*S.d[i];
  return r;
}
// one kernel term divided by A q.  P<=S, mu=min(1,(1-S)/P); F1 ~ e^2/q-factor, F2 ~ psi'(e)/q-factor, extraMu: coefficient added to mu (only used when P<=1/8 on the box, else added separately)
template<int O> J<O> pairMain(const J<O>&P,const J<O>&S,const J<O>&mu,double rho,const J<O>&e2,const J<O>&F1,const J<O>&F2,const J<O>*extra){
  J<O> i1=inv(e2+1.),i2=sq(i1);
  J<O> c1=rho*(2.*(F1*i1)),c2=4.*(F1*i2),c3=rho*(c2*((1.-e2)*i1));  // V/(Aq)=c1 O - c2 A2 + c3 A3 - F2 M
  J<O> l[4],w[4],br[3],f[4],o[4];
  J<O> pP=P*PI,pS=S*PI;
  bool small=P.v.b<=.125;
  I sg;
  if(S.v.b<=.5||P.v.a>=.5)sg=C(1);
  else if(P.v.b<=.5&&S.v.a>=.5)sg=C(-1);
  else sg={-1,1};
  for(int c=0;c<3;c++){
    f[c]=lq(S,c);
    o[c]=wq(S,c);
  }
  J<O> sS=jsin(pS);
  f[3]=rem(S,false);
  o[3]=rem(S,true);
  J<O> b0;
  if(small){
    l[0]=K<O>(1.);
    w[0]=K<O>(1.);
    l[1]=l[2]=w[1]=w[2]=K<O>(0.);
    b0=mu;
    br[1]=br[2]=K<O>(0.);
  }
  else{
    if(!(P.v.a>0)){
      bad=true;
      return K<O>(0.);
    }
    J<O> iP=inv(P);
    for(int c=0;c<3;c++){
      l[c]=lq(P,c)*iP;
      w[c]=wq(P,c)*iP;
    }
    b0=jmin(mu,.125*iP);
    for(int c=1;c<3;c++)br[c]= P.v.b<=HN[c]?K<O>(0.):jmin(jmax(mu-HN[c]*iP,K<O>(0.)),LC[c]*iP);
  }
  J<O> sP=PI*jS(sq(pP));
  if(small){
    l[3]=C(-.5)*(PI*PI)*(P*sq(jS(sq(P*HP))))+(-se_[0]);
    w[3]=sP+(-so_[0]);
  }
  else{
    J<O> iP=inv(P);
    l[3]=rem(P,false)*iP;
    w[3]=rem(P,true)*iP;
  }
  J<O> R=K<O>(0.);
  // smooth part
  J<O> Oq=(X.eta*C(-.5))*(sP*sS),A2=K<O>(0.),A3=K<O>(0.),M=K<O>(0.);
  for(int i=0;i<4;i++){
    if(small&&(i==1||i==2))continue;
    J<O> u=K<O>(0.),v=K<O>(0.);
    for(int j=0;j<4;j++){
      u=u+f[j]*T2_[i][j];
      v=v+o[j]*T3_[i][j];
    }
    A2=A2+l[i]*u;
    A3=A3+w[i]*v;
    if(i<3){
      J<O> z=K<O>(0.);
      for(int j=0;j<3;j++)z=z+f[j]*X.NM[i][j];
      M=M+l[i]*z;
    }
  }
  // bridge: - w_c(P)w_c(S)/L_c part and min part
  for(int c=0;c<3;c++){
    if(small&&c)continue;
    J<O> z=(w[c]*o[c])*(-1/LC[c]);
    A2=A2+(sg*X.t2[c])*z;
    M=M+(sg*X.tM[c])*z;
    A3=A3+X.t3[c]*z;
  }
  R=c1*Oq-c2*A2+c3*A3-F2*M;
  auto coef=[&](int c){
    return c3*X.t3[c]-(c2*(sg*X.t2[c])+F2*(sg*X.tM[c]));
  };
  J<O> cO=c1*X.e1;
  if(extra)cO=cO+*extra;
  if(small)R=R+(cO+coef(0))*mu;
  else{
    R=R+cO*mu+coef(0)*b0;
    for(int c=1;c<3;c++)R=R+coef(c)*br[c];
  }
  return R;
}
// returns R=G/(Aq) for type sg; variant 1 = upper bound m1<=D1 (type +). dom: 0 if box has no domain point of that type
template<int O> bool Rmain(int chart,const I x[3],int sg,int variant,J<O>&R,bool&empty,bool dom=true){
  J<O> A,B,rho,q,mu,om;
  bool hasom=false;  // om=(1-B)/A when available
  empty=false;
  if(chart==0){
    rho=var<O>(x[0],0);
    B=var<O>(x[1],1);
    q=var<O>(x[2],2);
    A=rho*B;
  }
  else if(chart==1){
    A=var<O>(x[0],0);
    J<O> be=var<O>(x[1],1);
    q=var<O>(x[2],2);
    B=1.-be*A;
    rho=A/B;
    mu=be;
    om=be;
    hasom=true;
  }
  else {
    J<O> al=var<O>(x[0],0),b=var<O>(x[1],1);
    q=var<O>(x[2],2);
    B=1.-b;
    A=al*b;
    rho=A/B;
    mu=K<O>(1.);
  }
  J<O> ob=1.-B;
  if(chart==2)ob=var<O>(x[1],1);
  if(chart==0){
    if(ob.v.a>=A.v.b)mu=K<O>(1.);
    else{
      if(!(A.v.a>0)){
        bad=true;
        return false;
      }
      om=ob/A;
      hasom=true;
      mu=jmin(om,K<O>(1.));
    }
    if(!hasom&&A.v.a>0){
      om=ob/A;
      hasom=true;
    }
  }
  J<O> a=A*HP,b=B*HP,ab=a+b,q2=sq(q),iq=inv(q2+1.),qi=q*iq;
  J<O> sa=HP*jS(sq(a)),sb=HP*jS(sq(b)),sab=HP*jS(sq(ab)),hs=(1.+rho)*(HP*C(.5))*jS(sq(ab*.5));
  J<O> u=q2*iq,Sg=sq(hs)-u*(rho*(sa*sb));
  I minS=sqr(HP*C(.5)*jS(sq(b*.5)).v);
  if(dom&&Sg.v.b<minS.a){
    empty=true;
    return true;
  }
  J<O> c2h=sq(jcos(ab*.5))+u*((A*B)*(sa*sb));
  if(!(Sg.v.a>0)||!(c2h.v.a>0)){
    bad=true;
    return false;
  }
  J<O> den=(1.+rho)*sab+2.*(jsqrt(Sg)*jsqrt(c2h));
  J<O> T1=2.*(qi*(sa*sb))/den,qT=q*T1,T=A*qT;
  J<O> cb=jcos(b),ca=jcos(a),dn2=(1.+rho)*sab-jcos(ab)*(rho*qT);
  if(!(dn2.v.a>0)){
    bad=true;
    return false;
  }
  J<O> idn=inv(dn2),X1=(sb-cb*(rho*qT))*idn,Y1=(sa-ca*qT)*idn;
  J<O> D1=I4P*(T1*jAT(sq(T))),qD=q*D1,D=A*qD;
  // domain
  J<O> S,oc;  // S=C', oc = 1-C'
  J<O> oneC=ob-A*(1.-qD);  // 1-C
  if(sg>0){
    if(dom&&((1.-qD).v.b<0||oneC.v.b<0)){
      empty=true;
      return true;
    }
    if(dom&&hasom&&(om-1.+qD).v.b<0){
      empty=true;
      return true;
    }
    oc=oneC;
    S=1.-oc;
  }
  else {
    if(dom&&(oneC.v.a>0||(2.*ob-A*(1.-qD)).v.b<0)){
      empty=true;
      return true;
    }
    if(dom&&hasom&&((om-1.+qD).v.a>0||(2.*om-1.+qD).v.b<0)){
      empty=true;
      return true;
    }
    oc=-oneC;
    S=1.-oc;
  }
  // mu for the pairs (A,C') and (B,C')
  J<O> mx,my,one=K<O>(1.);
  if(chart==2){
    J<O> al=var<O>(x[0],0);
    J<O> z=1.-al*(1.-qD);  // (1-C)/b
    if(z.v.a>=al.v.b)mx=one;
    else{
      if(!(al.v.a>0)){
        bad=true;
        return false;
      }
      mx=jmin(z/al,one);
    }
  }
  else if(oc.v.a>=A.v.b)mx=one;
  else {
    if(!hasom){
      bad=true;
      return false;
    }
    J<O> z=om-1.+qD;
    if(sg<0)z=-z;
    mx=jmin(z,one);
  }
  if(oc.v.a>=B.v.b)my=one;
  else{
    if(!(B.v.a>0)){
      bad=true;
      return false;
    }
    my=jmin(oc/B,one);
  }
  J<O> d2=D*HP;  // 2d = pi D/2
  J<O> br=jsin(2.*ab-d2)-jsin(2.*a-d2)-jsin(2.*b-d2);
  R=X.e1*D1+(X.eta*(2.*(T1*inv(sq(T)+1.))))*br;
  J<O> ext;
  const J<O>*pe=nullptr;
  if(sg<0||variant==1)R=R+(X.e1*C(2))*D1;
  else {  // m1=(1-mu)/q
    if(mu.v.a==1&&mu.v.b==1){
    } else {
      if(!(q.v.a>0)){
        bad=true;
        return false;
      }
      J<O> iqq=inv(q);
      R=R+(X.e1*C(2))*iqq;
      ext=(X.e1*C(-2))*iqq;
      pe=&ext;
    }
  }
  auto psi=[&](const J<O>&e,const J<O>&e2){  // min((4/pi)atan e, 2-(4/pi)atan e)/e
    J<O> p=I4P*jAT(e2);
    if(e.v.b<=1)return p;
    if(!(e.v.a>0)){
      bad=true;
      return p;
    }
    J<O> p2=2.*inv(e)-p;
    if(e.v.a>=1)return p2;
    return jmin(p,p2);
  };
  J<O> ex=q*X1,ex2=sq(ex),ey=(q*rho)*Y1,ey2=sq(ey);
  R=R+pairMain(A,B,mu,1.,q2,q,psi(q,q2),pe);
  R=R+pairMain(A,S,mx,-(double)sg,ex2,q*sq(X1),X1*psi(ex,ex2),(const J<O>*)nullptr);
  R=R+pairMain(B,S,my,-(double)sg,ey2,(q*rho)*sq(Y1),Y1*psi(ey,ey2),(const J<O>*)nullptr);
  return true;
}
// ---------- boxes ----------
// regions (b=1-B): frame {1-A<=A0}, tube {1/16<=A<=1-A0, b<=BE1*A (A<=7/8), b<=BE1*A/4 (A>=7/8)}, crossing {A<=1/16, b<=1/16}
static double BE1=1./16,A0=1./16,MINW=1e-7;
static const double MARG=1e-9;
static int NC=8,NS=4;
struct Box{
  double lo[3],hi[3];
};
struct Stat{
  long long n,open,emp,reg;
};
// returns 0 if the box is accepted.  Each type sg (+1: C<=1, -1: C>=1) is treated with its own formula, at the centre too.  A box is accepted if for
// each type: no point of this type in the domain, or R < -MARG, or (charts 1, 2) dR/dq > 0.
static int mainBox(int chart,const Box&b,double&ub,int&sp,Stat&st){
  ub=-1e9;
  I x[3],c[3];
  double hw[3];
  for(int i=0;i<3;i++){
    x[i]={b.lo[i],b.hi[i]};
    double m=.5*(b.lo[i]+b.hi[i]);
    c[i]=C(m);
    hw[i]=up(std::max(m-b.lo[i],b.hi[i]-m));
  }
  if(chart==0){
    I A=x[0]*x[1],ob=C(1)-x[1];  // regions treated elsewhere
    if(A.a>=1-A0||ob.b<=dn((A.b<=.875?BE1:.25*BE1)*A.a)||(A.b<=1./16&&ob.b<=1./16)){
      st.reg++;
      return 0;
    }
  }
  bool need=false;
  double imp[3]={0,0,0};
  bool anybad=false;
  for(int sg=1;sg>=-1;sg-=2){
    if(chart==2&&sg<0)continue;  // there C=A+B-D<=1
    bad=false;
    J<1> R;
    bool em;
    double best=1e9;
    double w[3]={0,0,0};
    bool ok=false,inc=false;
    for(int v=0;v<(sg>0?2:1);v++){
      bad=false;
      Rmain<1>(chart,x,sg,v,R,em);
      if(em&&!bad){
        best=-2e9;
        ok=true;
        break;
      }
      if(bad)continue;
      ok=true;
      if(chart&&v==0&&R.d[2].a>0){
        inc=true;
        break;
      }  // dR/dq>0 at fixed (A,B)
      double u=R.v.b;
      if(u!=u)u=1e9;  // not a number: no bound
      J<0> Q;
      bool e2;
      bad=false;
      Rmain<0>(chart,c,sg,v,Q,e2,false);
      double u2=1e9;
      if(!bad){
        u2=Q.v.b;
        for(int i=0;i<3;i++)u2=up(u2+up(mag(R.d[i])*hw[i]));
      }
      if(u2!=u2)u2=1e9;
      if(u2<u)u=u2;
      if(u<best){
        best=u;
        for(int i=0;i<3;i++)w[i]=mag(R.d[i])*hw[i];
      }
      if(best<-MARG)break;
    }
    bad=false;
    if(inc)continue;
    if(!ok){
      anybad=true;
      need=true;
    } else if(!(best<-MARG)){
      need=true;
      for(int i=0;i<3;i++)imp[i]=std::max(imp[i],w[i]);
    }
    else if(best>-1e8)ub=std::max(ub,best);
  }
  if(!need){
    if(ub<-1e8)st.emp++;
    return 0;
  }
  if(anybad||!(imp[0]+imp[1]+imp[2]<1e20)||imp[0]+imp[1]+imp[2]==0){
    double r=-1;
    for(int i=0;i<3;i++)if(hw[i]>r){
      r=hw[i];
      sp=i;
    }
  }
  else{
    sp=0;
    for(int i=1;i<3;i++)if(imp[i]>imp[sp])sp=i;
  }
  if(chart&&hw[2]<.01){  // near the isosceles surface the test dR/dq>0 decides: split the relatively widest side
    double r[3]={hw[0]*(chart==1?16:1),hw[1]*(chart==1?1:16),hw[2]*10};
    sp=0;
    for(int i=1;i<3;i++)if(r[i]>r[sp])sp=i;
  }
  return 1;
}
// tube: d/dbeta (G/A) < 0 at fixed (A,t), for the branch |cos psi_z| = tau cos psi_z
static int tubeBox(int sg,int tau,const Box&b,double&ub,int&sp,Stat&st){
  I x[3];
  double hw[3],cc[3];
  for(int i=0;i<3;i++){
    x[i]={b.lo[i],b.hi[i]};
    cc[i]=.5*(b.lo[i]+b.hi[i]);
    hw[i]=up(std::max(cc[i]-b.lo[i],b.hi[i]-cc[i]));
  }
  bad=false;
  if(sg>0){  // sign of cos psi_z ~ sin g' - cos a sin b' : skip where the branch is not active
    I bb=x[0]*x[1],aa=x[0]*HP;
    I r[3];
    Siv(sqr(bb*HP),r);
    I sb=x[1]*r[0];
    Siv(sqr(bb*x[2]*HP),r);
    I sg1=x[1]*x[2]*r[0];
    I z=sg1-icos(aa)*sb;  // (.)/A
    // factor beta: sign of z equals sign of t*S(g)-cos a*S(b)
    I r2[3];
    Siv(sqr(bb*HP),r2);
    I z2=x[2]*r[0]-icos(aa)*r2[0];
    if(tau>0?(z2.b<0||z.b<0):(z2.a>0||z.a>0)){
      st.reg++;
      ub=-1e9;
      return 0;
    }
  }
  auto A=var<2>(x[0],0),B=var<2>(x[1],1),T=var<2>(x[2],2);
  J<2> H=Htube(A,B,T,sg,tau);
  if(bad){
    sp=0;
    for(int i=1;i<3;i++)if(hw[i]>hw[sp])sp=i;
    return 1;
  }
  J<1> Q=Htube(var<1>(C(cc[0]),0),var<1>(C(cc[1]),1),var<1>(C(cc[2]),2),sg,tau);
  double u=H.d[1].b,w[3];
  if(bad){
    printf("centre bad\n");
    ub=1e9;
    sp=0;
    return 1;
  }
  double u2=Q.d[1].b;
  for(int i=0;i<3;i++){
    w[i]=up(mag(H.h[IX[1][i]])*hw[i]);
    u2=up(u2+w[i]);
  }
  if(u!=u)u=1e9;
  if(u2!=u2)u2=1e9;
  ub=u<u2?u:u2;
  if(ub<-MARG)return 0;
  sp=0;
  for(int i=1;i<3;i++)if(w[i]>w[sp])sp=i;
  return 1;
}
// frame: mean over [0,a] of E(.,beta,t) < 0 for all 0<a<=A0; cells: [0,A0/2^OC] and OC octaves with mm cells each (all end points exact)
static int fcell=0;  // cell where the last call failed
static bool frameBox(int sg,int tau,const Box&b,int mm,int ns,double&ub){  // b.lo/hi[1]=beta, [2]=t
  const int OC=12;
  I be={b.lo[1],b.hi[1]},t={b.lo[2],b.hi[2]};
  double sum=0;
  ub=-1e9;  // sum >= int_0^{c0} h
  double mb=.5*(be.a+be.b),mt=.5*(t.a+t.b),hb=up(std::max(mb-be.a,be.b-mb)),ht=up(std::max(mt-t.a,t.b-mt));
  I bc=C(mb),tc=C(mt),dex=C(0);
  if(tau!=sg){  // branch 2 (cos psi_z<0) only for t<=sin(pi a/2)<=sin(pi A0/2)
    double tm=isin(C(A0)*HP).b;
    if(t.a>tm)return true;
    dex=(C(-2)*X.m)/C(A0);
  }
  int N=1+OC*mm;
  double c0=0;
  for(int i=0;i<N;i++){
    fcell=i;
    double c1;
    if(i==0)c1=A0/(1<<OC);
    else{
      int o=(i-1)/mm,k=(i-1)%mm+1;
      c1=A0/(1<<(OC-o))*(1+(double)k/mm);
    }
    I a={c0,c1};
    I P1={0,0},P2={0,0},Q3={0,0},Q4={0,0},Q5={0,0};
    for(int k=0;k<ns;k++){
      I s={(double)k/ns,(k+1.)/ns};
      bad=false;
      auto ja=var<2>(a,0),jb=var<2>(s*be*a,1),jg=var<2>(s*be*t*a,2);
      J<2> G=Gframe(ja,jb,jg,sg,tau);
      if(bad)return false;
      I w0=C(1)/C(ns),w1=C(2*k+1)/C(2.*ns*ns);  // ds weight 1/ns, int s ds=(2k+1)/(2 ns^2)
      P1=P1+G.h[1]*w0;
      P2=P2+G.h[2]*w0;
      Q3=Q3+G.h[3]*w1;
      Q4=Q4+G.h[4]*w1;
      Q5=Q5+G.h[5]*w1;
    }
    P2=P2+dex;  // -2mt/a <= -2mt/A0 (branch 2 only, else 0)
    // for frozen second derivatives E(beta,t)=P1+t P2+beta(Q3+2t Q4+t^2 Q5): move to the end where E is larger if the slope has a sign, else centre+slope*half width
    I Db=Q3+C(2)*t*Q4+sqr(t)*Q5,Dt=P2+be*(C(2)*Q4+C(2)*t*Q5);
    double add=0;
    I b0=bc,t0=tc;
    if(Db.a>=0)b0=C(be.b);
    else if(Db.b<=0)b0=C(be.a);
    else add=up(add+up(mag(Db)*hb));
    if(Dt.a>=0)t0=C(t.b);
    else if(Dt.b<=0)t0=C(t.a);
    else add=up(add+up(mag(Dt)*ht));
    I E=P1+t0*P2+b0*(Q3+C(2)*t0*Q4+sqr(t0)*Q5)+C(add);
    double h=E.b,m0=i?up(sum/c0):h,s1=up(sum+up(h*(h>0?up(c1-c0):dn(c1-c0)))),m1=up(s1/c1);  // mean of the step function is monotone in a on the cell
    if(!(m0<-MARG&&m1<-MARG)){  // also refuses "not a number"
      ub=1e9;
      return false;
    }
    ub=std::max(ub,std::max(m0,m1));
    if(!(ub<-MARG))return false;
    sum=s1;
    c0=c1;
  }
  if(c0!=A0)return false;
  return true;
}
// ---------- isosceles C'=B=1-b, C<=1, both A,b<=1/16: G=G_s+T, T=2 min(A,b) x0 k1 ----------
template<int O> J<O> Giso(const J<O>&A,const J<O>&b,bool full){
  J<O> xa=A*HP,xb=b*HP;
  J<O> sa=jsin(xa),ca=jcos(xa),sb=jsin(xb),cb=jcos(xb);
  J<O> x0=(sb/cb)*(jsin(xa*.5)/jcos(xa*.5)),x2=sq(x0);
  J<O> cA=jcos(A*PI),cB=jcos(b*PI),sA=jsin(A*PI),sB=jsin(b*PI);
  J<O> E0=(X.eta*C(.25))*((cA-1.+2.*A)+(1.-cB-2.*b))+(X.e1*C(.5))*(2.*(A+b)-1.)+(X.eta*C(.5))*(cA*cB);
  J<O> f[4]={.25-b,K<O>(.25),K<O>(.5),-cB-1.},l3=cA-1.,Ab=8.*(A*b);
  J<O> A2=X.t2[0]*Ab,M=X.tM[0]*Ab,A3=(-X.t3[0])*Ab;
  for(int j=0;j<4;j++){
    A2=A2+(A*X.N2[0][j]+l3*X.N2[3][j])*f[j];
    if(j<3)M=M+(A*f[j])*X.NM[0][j];
  }
  A3=A3+(A*b)*X.N3[0][0]+(A*sB)*X.N3[0][3]+(sA*b)*X.N3[3][0]+(sA*sB)*X.N3[3][3];
  J<O> KA=E0-(X.eta*C(.5))*(sA*sB)*x0-(1.-x2)*(A2+x0*A3)-M*(1.-I2P*(x0*jAS(x2)));
  if(full){
    J<O> mu=A.v.b<=b.v.a?A:b;
    J<O> k1=X.e1-x0*X.t2[0]-(1.-x2)*X.t3[0]-(I2P*X.tM[0])*jAS(x2);
    KA=KA+mu*(x0*k1);
  }  // half of T
  J<O> sY=sa*jsqrt(1.-x2)/cb,sY2=sq(sY),cy=(ca-sq(sb))/sq(cb);
  KV<O> k=kerCorner(b,b);
  J<O> KY=E0corner(b,b)+k.O_*cy-sY2*(k.A2+cy*k.A3)-k.M*(I2P*(sY*jAS(sY2)));
  return A+2.*(1.-b)-1.5+2.*KA+KY;
}
// returns the largest upper bound of G/(A b) on (0,W]^2, W=1/16, n x n cells
static double hh[260][260],SS[260][260];
EX double isobound(int n,double Wd){
  if(n>256)return 1e9;
  double d=Wd/n,worst=-1e9;
  for(int i=0;i<=n;i++)SS[i][0]=SS[0][i]=0;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    bad=false;
    J<2> G=Giso(var<2>({i*d,(i+1)*d},0),var<2>({j*d,(j+1)*d},1),false);
    if(bad)return 1e9;
    hh[i][j]=G.h[1].b;
  }
  // S(i,j) >= int over [0,id]x[0,jd] of the step function /d^2
  for(int i=0;i<n;i++){
    double row=0;
    for(int j=0;j<n;j++){
      row=up(row+hh[i][j]);
      SS[i+1][j+1]=up(SS[i][j+1]+row);
    }
  }
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){  // mean over [0,A]x[0,b], (A,b) in the cell: monotone in A and in b separately, so maximal at a corner
    double m=-1e9;
    for(int a=i;a<=i+1;a++)for(int b=j;b<=j+1;b++){
      double v;
      if(a&&b)v=up(SS[a][b]/((double)a*b));
      else if(!a&&!b)v=hh[0][0];
      else if(!a){
        double s=0;
        for(int k=0;k<b;k++)s=up(s+hh[0][k]);
        v=up(s/b);
      } else{
        double s=0;
        for(int k=0;k<a;k++)s=up(s+hh[k][0]);
        v=up(s/a);
      }
      m=std::max(m,v);
    }
    I A={i*d,(i+1)*d},b={j*d,(j+1)*d},xa=A*HP,xb=b*HP;
    I ra[3],rb[3];
    Siv(sqr(xa*C(.5)),ra);
    Siv(sqr(xb),rb);
    I ta=HP*C(.5)*ra[0]/icos(xa*C(.5)),tb=HP*rb[0]/icos(xb);  // tan(a/2)/A , tan(b')/b
    I x0=ta*tb*A*b,x2=sqr(x0),r[3];
    ASiv(x2,r);
    I k1=X.e1-x0*X.t2[0]-(C(1)-x2)*X.t3[0]-I2P*X.tM[0]*r[0];
    I mu=imin(A,b);
    I T=C(2)*mu*(ta*tb)*k1;
    worst=std::max(worst,up(m+T.b));
  }
  return worst;
}
EX int viso(const double*x,int full,double*o){
  bad=false;
  J<2> H=Giso(var<2>({x[0],x[2]},0),var<2>({x[1],x[3]},1),full);
  o[0]=H.v.a;
  o[1]=H.v.b;
  for(int i=0;i<3;i++){
    o[2+2*i]=H.d[i].a;
    o[3+2*i]=H.d[i].b;
  }
  for(int i=0;i<6;i++){
    o[8+2*i]=H.h[i].a;
    o[9+2*i]=H.h[i].b;
  }
  return bad;
}
// ---------- drivers ----------
EX void setpar(double b,double a,double w,int nc,int ns){
  BE1=b;
  A0=a;
  MINW=w;
  NC=nc;
  NS=ns;
}
static int frBox(int sg,int tau,const Box&b,double&ub,int&sp){
  double wd=b.hi[1]-b.lo[1];
  bool ok=frameBox(sg,tau,b,NC,NS,ub);
  if(!ok&&wd<=1./8&&fcell>2*NC)ok=frameBox(sg,tau,b,2*NC,4*NS,ub);
  if(!ok&&wd<=1./16&&fcell>4*NC)ok=frameBox(sg,tau,b,8*NC,16*NS,ub);
  if(ok)return 0;
  double w2=b.hi[2]-b.lo[2];
  if(tau!=sg)w2*=8;
  sp=(wd>=w2)?1:2;
  return 1;
}
// kind 0,1,2: main chart number; 3: tube; 4: frame. out: n, open, empty, outside, worst ; left: first open boxes (6 numbers each, at most 5)
EX void dfs(int kind,int sg,int tau,const double*root,long long maxn,double*out,double*left){
  Box st[400];
  int k=1;
  for(int i=0;i<3;i++){
    st[0].lo[i]=root[i];
    st[0].hi[i]=root[3+i];
  }
  Stat S={0,0,0,0};
  double worst=-1e9;
  while(k){
    Box b=st[--k];
    S.n++;
    int sp=0;
    double ub=0;
    int r=kind<3?mainBox(kind,b,ub,sp,S):kind==3?tubeBox(sg,tau,b,ub,sp,S):frBox(sg,tau,b,ub,sp);
    if(r==0){
      if(ub>-1e8&&ub>worst)worst=ub;
      continue;
    }
    if(b.hi[sp]-b.lo[sp]<MINW||S.n>maxn||k>390){
      if(S.open<5)for(int i=0;i<3;i++){
        left[6*S.open+i]=b.lo[i];
        left[6*S.open+3+i]=b.hi[i];
      }
      S.open++;
      if(S.n>maxn){
        S.open+=k;
        break;
      }
      continue;
    }
    Box c=b;
    double m=.5*(b.lo[sp]+b.hi[sp]);
    b.hi[sp]=m;
    c.lo[sp]=m;
    st[k++]=b;
    st[k++]=c;
  }
  out[0]=S.n;
  out[1]=S.open;
  out[2]=S.emp;
  out[3]=S.reg;
  out[4]=worst;
}
// ---------- values for tests ----------
EX int vmain(int chart,const double*x,int sg,int v,double*o){
  I y[3]={C(x[0]),C(x[1]),C(x[2])};
  J<0> R;
  bool em;
  bad=false;
  Rmain<0>(chart,y,sg,v,R,em,false);
  o[0]=R.v.a;
  o[1]=R.v.b;
  return bad;
}
EX int vtube(const double*x,int sg,int tau,double*o){
  bad=false;
  J<2> H=Htube(var<2>({x[0],x[3]},0),var<2>({x[1],x[4]},1),var<2>({x[2],x[5]},2),sg,tau);
  o[0]=H.v.a;
  o[1]=H.v.b;
  for(int i=0;i<3;i++){
    o[2+2*i]=H.d[i].a;
    o[3+2*i]=H.d[i].b;
  }
  for(int i=0;i<6;i++){
    o[8+2*i]=H.h[i].a;
    o[9+2*i]=H.h[i].b;
  }
  return bad;
}
EX int vframe(const double*x,int sg,int tau,double*o){
  bad=false;
  J<2> H=Gframe(var<2>({x[0],x[3]},0),var<2>({x[1],x[4]},1),var<2>({x[2],x[5]},2),sg,tau);
  o[0]=H.v.a;
  o[1]=H.v.b;
  for(int i=0;i<3;i++){
    o[2+2*i]=H.d[i].a;
    o[3+2*i]=H.d[i].b;
  }
  for(int i=0;i<6;i++){
    o[8+2*i]=H.h[i].a;
    o[9+2*i]=H.h[i].b;
  }
  return bad;
}
EX void vfun(int f,double y,double*o){
  I r[3]={{0,0},{0,0},{0,0}};
  if(f==0)Siv(C(y),r);
  if(f==1)ATiv(C(y),r);
  if(f==2)ASiv(C(y),r);
  if(f==3){
    r[0]=isin(C(y));
    r[1]=icos(C(y));
  }
  for(int i=0;i<3;i++){
    o[2*i]=r[i].a;
    o[2*i+1]=r[i].b;
  }
}
