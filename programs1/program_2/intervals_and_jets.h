// Interval arithmetic in double precision and jets of order 0, 1, 2 in 3 variables.  Independent of program_1.
//  I = interval [a,b]; every operation is widened outward by 4.5e-16 relative plus 1e-300.
//  J<O> = enclosure of a function and its partial derivatives up to order O over a box.
//  Library functions sin, cos, atan, asin, pow are TRUSTED to the absolute errors added below (1e-15 and up).
//  std::min and std::max return -1e200 and 1e200 if an argument is not a number, so that an interval only gets wider.
//  No header files are included: the few functions of the C library are declared here.
#pragma once
extern "C"{
  double sin(double);
  double cos(double);
  double atan(double);
  double asin(double);
  double sqrt(double);
  double pow(double,double);
  int printf(const char*,...);
}
#define M_PI 3.14159265358979323846
namespace std{
  static inline double fabs(double x){
    return __builtin_fabs(x);
  }
  static inline double floor(double x){
    return __builtin_floor(x);
  }
  static inline double sin(double x){
    return ::sin(x);
  }
  static inline double cos(double x){
    return ::cos(x);
  }
  static inline double atan(double x){
    return ::atan(x);
  }
  static inline double asin(double x){
    return ::asin(x);
  }
  static inline double sqrt(double x){
    return __builtin_sqrt(x);
  }
  static inline double pow(double x,double y){
    return ::pow(x,y);
  }
  static inline double min(double a,double b){
    return a!=a||b!=b?-1e200:(a<b?a:b);
  }
  static inline double max(double a,double b){
    return a!=a||b!=b?1e200:(a>b?a:b);
  }
}
struct I{
  double a,b;
};
static bool bad=false;  // set when an operation is not defined on the box
static const double W=4.5e-16,T0=1e-300,BIG=1e30;
static inline double dn(double x){
  return x-std::fabs(x)*W-T0;
}
static inline double up(double x){
  return x+std::fabs(x)*W+T0;
}
static inline I C(double x){
  return {x,x};
}
static inline I operator+(I x,I y){
  return {dn(x.a+y.a),up(x.b+y.b)};
}
static inline I operator-(I x,I y){
  return {dn(x.a-y.b),up(x.b-y.a)};
}
static inline I operator-(I x){
  return {-x.b,-x.a};
}
static inline I operator*(I x,I y){
  double p=x.a*y.a,q=x.a*y.b,r=x.b*y.a,s=x.b*y.b;
  return {dn(std::min(std::min(p,q),std::min(r,s))),up(std::max(std::max(p,q),std::max(r,s)))};
}
static inline I inv(I x){
  if(!(x.a>0||x.b<0)){
    bad=true;
    return {-BIG,BIG};
  }
  return {dn(1/x.b),up(1/x.a)};
}
static inline I operator/(I x,I y){
  return x*inv(y);
}
static inline I hull(I x,I y){
  return {std::min(x.a,y.a),std::max(x.b,y.b)};
}
static inline I imin(I x,I y){
  return {std::min(x.a,y.a),std::min(x.b,y.b)};
}
static inline I imax(I x,I y){
  return {std::max(x.a,y.a),std::max(x.b,y.b)};
}
static inline I sqr(I x){
  if(x.a>=0)return {std::max(0.,dn(x.a*x.a)),up(x.b*x.b)};
  if(x.b<=0)return {std::max(0.,dn(x.b*x.b)),up(x.a*x.a)};
  return {0,up(std::max(x.a*x.a,x.b*x.b))};
}
static inline double mag(I x){
  return std::max(std::fabs(x.a),std::fabs(x.b));
}
static const I PI={3.141592653589793,3.1415926535897936};
static const double LE=1e-15;  // trusted error of libm sin,cos,atan,asin (absolute); test_library_functions.py samples the errors
// S(y)=sin(sqrt y)/sqrt y and derivatives: series, own error bound
static void Spt(double y,double v[3],double e[3]){
  double s0=0,s1=0,s2=0,e0=0,e1=0,e2=0;  // terms y^k/(2k+1)! and their derivatives in y
  double f=1;
  double yk=1,yk1=0,yk2=0;
  for(int k=0;k<40;k++){
    if(k>0){
      f/=(2.*k)*(2.*k+1);
    }  // 1/(2k+1)!
    double sg=(k&1)?-1:1;
    double p0=yk*f,p1=k>=1?k*yk1*f:0,p2=k>=2?(double)k*(k-1)*yk2*f:0,w=(4*k+40)*1.2e-16;
    s0+=sg*p0;
    s1+=sg*p1;
    s2+=sg*p2;
    e0+=p0*w;
    e1+=p1*w;
    e2+=p2*w;
    yk2=yk1;
    yk1=yk;
    yk*=y;
    if(k>4&&p0<1e-22&&p1<1e-22&&p2<1e-22&&y/((2*k+2.)*(2*k+3.))*4<0.5)break;
  }
  v[0]=s0;
  v[1]=s1;
  v[2]=s2;
  e[0]=e0+1e-20;
  e[1]=e1+1e-20;
  e[2]=e2+1e-20;
}
static void Siv(I y,I r[3]){  // y in [0,20]: S decreasing, S' increasing, S'' decreasing (spherical Bessel j1,j2,j3>0 below 4.49)
  if(y.a<0)y.a=0;
  if(!(y.b<=20)){
    bad=true;
    r[0]=r[1]=r[2]={-1,1};
    return;
  }
  double v[3],e[3],w[3],g[3];
  Spt(y.a,v,e);
  if(y.b==y.a){
    for(int i=0;i<3;i++){
      w[i]=v[i];
      g[i]=e[i];
    }
  } else Spt(y.b,w,g);
  r[0]={dn(w[0]-g[0]),up(v[0]+e[0])};
  r[1]={dn(v[1]-e[1]),up(w[1]+g[1])};
  r[2]={dn(w[2]-g[2]),up(v[2]+e[2])};
}
static double ATp(double y,int k){  // atan(sqrt y)/sqrt y, derivative
  if(y<0.25){
    double s=0,yk=1;
    for(int i=0;i<45;i++){
      if(k==0)s+=((i&1)?-1:1)*yk/(2*i+1);
      else s+=((i&1)?1:-1)*(i+1)*yk/(2*i+3);
      yk*=y;
      if(yk<1e-20)break;
    }
    return s;
  }
  double r=std::sqrt(y),A=std::atan(r)/r;
  return k==0?A:(1/(1+y)-A)/(2*y);
}
static void ATiv(I y,I r[2]){
  if(y.a<0)y.a=0;  // completely monotone: AT decreasing, AT' increasing
  r[0]={ATp(y.b,0)-3e-15,ATp(y.a,0)+3e-15};
  r[1]={ATp(y.a,1)-1e-14,ATp(y.b,1)+1e-14};
}
static double ASp(double y,int k){  // asin(sqrt y)/sqrt y and derivatives, all increasing
  if(y<0.2){
    double s=0,c=1;
    double yk=1;  // sum c_k y^k/(2k+1)
    if(k==0){
      for(int i=0;i<60;i++){
        s+=c*yk/(2*i+1);
        c*=(2*i+1.)/(2*i+2.);
        yk*=y;
        if(yk<1e-20)break;
      }
      return s;
    }
    double cc[64];
    cc[0]=1;
    for(int i=0;i<62;i++)cc[i+1]=cc[i]*(2*i+1.)/(2*i+2.);
    if(k==1){
      for(int i=1;i<62;i++){
        s+=cc[i]*i*yk/(2*i+1);
        yk*=y;
        if(yk<1e-22)break;
      }
      return s;
    }
    for(int i=2;i<62;i++){
      s+=cc[i]*i*(i-1.)*yk/(2*i+1);
      yk*=y;
      if(yk<1e-24)break;
    }
    return s;
  }
  double r=std::sqrt(y),A=std::asin(r)/r;
  if(k==0)return A;
  double A1=(1/std::sqrt(1-y)-A)/(2*y);
  if(k==1)return A1;
  return (0.5*std::pow(1-y,-1.5)-3*A1)/(2*y);
}
static void ASiv(I y,I r[3]){
  if(y.a<0)y.a=0;
  if(!(y.b<=0.9)){
    bad=true;
    r[0]=r[1]=r[2]={-1,1};
    return;
  }
  static const double e[3]={4e-15,4e-14,1e-12};
  for(int k=0;k<3;k++)r[k]={ASp(y.a,k)-e[k],ASp(y.b,k)+e[k]};
}
static inline bool has(I x,double c){  // may x contain c+2 pi k ?
  double k=std::floor((x.a-c)/(2*M_PI)-1e-12)+1;
  return c+2*M_PI*k<=x.b+1e-12;
}
static inline I isin(I x){
  if(!(x.b-x.a<6))return {-1,1};
  double p=std::sin(x.a),q=std::sin(x.b);
  I r={std::min(p,q)-LE,std::max(p,q)+LE};
  if(has(x,M_PI/2))r.b=1;
  if(has(x,-M_PI/2))r.a=-1;
  r.a=std::max(r.a,-1.);
  r.b=std::min(r.b,1.);
  return r;
}
static inline I icos(I x){
  if(!(x.b-x.a<6))return {-1,1};
  double p=std::cos(x.a),q=std::cos(x.b);
  I r={std::min(p,q)-LE,std::max(p,q)+LE};
  if(has(x,0))r.b=1;
  if(has(x,M_PI))r.a=-1;
  r.a=std::max(r.a,-1.);
  r.b=std::min(r.b,1.);
  return r;
}
static inline I isqrt(I x){
  if(!(x.a>0)){
    bad=true;
    return {0,1};
  }
  return {dn(std::sqrt(x.a)),up(std::sqrt(x.b))};
}
static const int IX[3][3]={{0,1,2},{1,3,4},{2,4,5}};
template<int O> struct J{
  I v;
  I d[O>0?3:1];
  I h[O>1?6:1];
};
#define FD if constexpr(O>0)for(int i=0;i<3;i++)
#define FH if constexpr(O>1)for(int i=0;i<3;i++)for(int j=i;j<3;j++)
template<int O> J<O> K(I c){
  J<O> r;
  r.v=c;
  FD r.d[i]=C(0);
  FH r.h[IX[i][j]]=C(0);
  return r;
}
template<int O> J<O> K(double c){
  return K<O>(C(c));
}
template<int O> J<O> var(I x,int k){
  J<O> r=K<O>(x);
  if constexpr(O>0)r.d[k]=C(1);
  return r;
}
template<int O> J<O> operator+(const J<O>&x,const J<O>&y){
  J<O> r;
  r.v=x.v+y.v;
  FD r.d[i]=x.d[i]+y.d[i];
  FH r.h[IX[i][j]]=x.h[IX[i][j]]+y.h[IX[i][j]];
  return r;
}
template<int O> J<O> operator-(const J<O>&x,const J<O>&y){
  J<O> r;
  r.v=x.v-y.v;
  FD r.d[i]=x.d[i]-y.d[i];
  FH r.h[IX[i][j]]=x.h[IX[i][j]]-y.h[IX[i][j]];
  return r;
}
template<int O> J<O> operator-(const J<O>&x){
  J<O> r;
  r.v=-x.v;
  FD r.d[i]=-x.d[i];
  FH r.h[IX[i][j]]=-x.h[IX[i][j]];
  return r;
}
template<int O> J<O> operator+(const J<O>&x,I c){
  J<O> r=x;
  r.v=x.v+c;
  return r;
}
template<int O> J<O> operator+(const J<O>&x,double c){
  return x+C(c);
}
template<int O> J<O> operator+(double c,const J<O>&x){
  return x+C(c);
}
template<int O> J<O> operator+(I c,const J<O>&x){
  return x+c;
}
template<int O> J<O> operator-(I c,const J<O>&x){
  return (-x)+c;
}
template<int O> J<O> operator-(const J<O>&x,double c){
  return x+C(-c);
}
template<int O> J<O> operator-(double c,const J<O>&x){
  return (-x)+C(c);
}
template<int O> J<O> operator*(const J<O>&x,I c){
  J<O> r;
  r.v=x.v*c;
  FD r.d[i]=x.d[i]*c;
  FH r.h[IX[i][j]]=x.h[IX[i][j]]*c;
  return r;
}
template<int O> J<O> operator*(I c,const J<O>&x){
  return x*c;
}
template<int O> J<O> operator*(const J<O>&x,double c){
  return x*C(c);
}
template<int O> J<O> operator*(double c,const J<O>&x){
  return x*C(c);
}
template<int O> J<O> operator*(const J<O>&x,const J<O>&y){
  J<O> r;
  r.v=x.v*y.v;
  FD r.d[i]=x.d[i]*y.v+x.v*y.d[i];
  FH r.h[IX[i][j]]=x.h[IX[i][j]]*y.v+x.v*y.h[IX[i][j]]+x.d[i]*y.d[j]+x.d[j]*y.d[i];
  return r;
}
template<int O> J<O> ap(const J<O>&x,I f0,I f1,I f2){
  J<O> r;
  r.v=f0;
  FD r.d[i]=f1*x.d[i];
  FH r.h[IX[i][j]]=f1*x.h[IX[i][j]]+f2*(i==j?sqr(x.d[i]):x.d[i]*x.d[j]);
  return r;
}
template<int O> J<O> inv(const J<O>&x){
  I u=inv(x.v),u2=sqr(u);
  return ap(x,u,-u2,C(2)*u2*u);
}
template<int O> J<O> operator/(const J<O>&x,const J<O>&y){
  return x*inv(y);
}
template<int O> J<O> sq(const J<O>&x){
  J<O> r;
  r.v=sqr(x.v);
  FD r.d[i]=C(2)*x.v*x.d[i];
  FH r.h[IX[i][j]]=C(2)*(x.v*x.h[IX[i][j]]+(i==j?sqr(x.d[i]):x.d[i]*x.d[j]));
  return r;
}
template<int O> J<O> jsqrt(const J<O>&x){
  I s=isqrt(x.v),u=inv(s);
  return ap(x,s,C(.5)*u,C(-.25)*u*u*u);
}
template<int O> J<O> jsin(const J<O>&x){
  I s=isin(x.v),c=icos(x.v);
  return ap(x,s,c,-s);
}
template<int O> J<O> jcos(const J<O>&x){
  I s=isin(x.v),c=icos(x.v);
  return ap(x,c,-s,-c);
}
template<int O> J<O> jS(const J<O>&y){
  I r[3];
  Siv(y.v,r);
  return ap(y,r[0],r[1],r[2]);
}
template<int O> J<O> jAS(const J<O>&y){
  I r[3];
  ASiv(y.v,r);
  return ap(y,r[0],r[1],r[2]);
}
template<int O> J<O> jAT(const J<O>&y){
  static_assert(O<2);
  I r[2];
  ATiv(y.v,r);
  return ap(y,r[0],r[1],C(0));
}
// kinks, only used with O<2
template<int O> J<O> jhull(const J<O>&x,const J<O>&y,I v){
  static_assert(O<2);
  J<O> r;
  r.v=v;
  FD r.d[i]=hull(x.d[i],y.d[i]);
  return r;
}
template<int O> J<O> jmin(const J<O>&x,const J<O>&y){
  if(x.v.b<=y.v.a)return x;
  if(y.v.b<=x.v.a)return y;
  return jhull(x,y,imin(x.v,y.v));
}
template<int O> J<O> jmax(const J<O>&x,const J<O>&y){
  if(x.v.b<=y.v.a)return y;
  if(y.v.b<=x.v.a)return x;
  return jhull(x,y,imax(x.v,y.v));
}
template<int O> J<O> clamp(const J<O>&x,double L){
  return jmin(jmax(x,K<O>(0.)),K<O>(L));
}
