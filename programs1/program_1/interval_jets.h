// Interval arithmetic in double precision and first order jets (value and gradient) in 3 variables.
//  I  = interval [l,h].  Every operation is widened outward by 2.3e-16 relative (one unit in the last place at least) plus 1e-300.
//  D  = jet: enclosure of the value and of the three partial derivatives over a box.
//       At a kink (min, max, absolute value) the derivative is the hull of the derivatives of all pieces that the box may meet.
//  Library functions sin, cos, atan, asin are TRUSTED to the absolute errors that are added below (4e-16 and up).
//  No header files are included: the few functions of the C library are declared here.
extern "C" {
  double sin(double);
  double cos(double);
  double atan(double);
  double asin(double);
  double sqrt(double);
  double fabs(double);
  double floor(double);
}
#ifdef _WIN32
#define EX extern "C" __declspec(dllexport)
#else
#define EX extern "C" __attribute__((visibility("default")))
#endif
typedef double db;
const db INF=1e200;
static inline db up(db v){
  return v+(fabs(v)*2.3e-16+1e-300);
}
static inline db dn(db v){
  return v-(fabs(v)*2.3e-16+1e-300);
}
static inline db mn(db a,db b){
  return a<b||a!=a?a:b;  // "not a number" in a or b is passed on
}
static inline db mx(db a,db b){
  return a>b||a!=a?a:b;
}
struct I{
  db l,h;
};
static inline I mk(db a){
  return {a,a};
}
static inline db au(db v){
  return v==0?0:up(v);
}
static inline db ad(db v){
  return v==0?0:dn(v);
}  // a floating point sum is 0 only if it is exact
static inline I operator+(I a,I b){
  return {ad(a.l+b.l),au(a.h+b.h)};
}
static inline I operator-(I a,I b){
  return {ad(a.l-b.h),au(a.h-b.l)};
}
static inline I operator-(I a){
  return {-a.h,-a.l};
}
static inline bool fin(I a){
  return a.l>-1e150&&a.h<1e150;
}
static inline I operator*(I a,I b){
  if((a.l==0&&a.h==0)||(b.l==0&&b.h==0)) return {0,0};
  if(!fin(a)||!fin(b)) return {-INF,INF};
  db p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
  return {dn(mn(mn(p,q),mn(r,s))),up(mx(mx(p,q),mx(r,s)))};
}
static inline I inv(I b){
  if(b.l>0||b.h<0) return {dn(1/b.h),up(1/b.l)};
  if(b.l>=-1e-250&&b.h>0) return {dn(1/b.h),INF};
  return {-INF,INF};
}
static inline I cap(I a,I b){
  I r={mx(a.l,b.l),mn(a.h,b.h)};
  if(r.l>r.h) return a;
  return r;
}
static inline I hull(I a,I b){
  return {mn(a.l,b.l),mx(a.h,b.h)};
}
static inline I sqr(I a){
  db l=fabs(a.l),h=fabs(a.h);
  if(l>h){
    db t=l;
    l=h;
    h=t;
  }
  if(a.l<=0&&a.h>=0) l=0;
  return {mx(0,dn(l*l)),up(h*h)};
}
static inline db mid(I a){
  return .5*(a.l+a.h);
}
static inline db rad(I a){
  db m=mid(a);
  return up(mx(a.h-m,m-a.l));
}
static inline db mag(I a){
  if(!(a.l<=a.h)) return INF;
  return mx(fabs(a.l),fabs(a.h));
}  // NaN gives INF
const I PI_={3.141592653589793,3.1415926535897936};
const db LE=4e-16;
// values of sin and cos are trusted to 4e-16 absolute (test_library_functions.py samples the errors)
static I Sin(I x){
  if(!fin(x)) return {-1,1};
  db p=PI_.l;
  db a=floor((x.l-1e-13)/p-.5),b=floor((x.h+1e-13)/p-.5);
  db s=sin(x.l),t=sin(x.h);
  I r={mn(s,t)-LE,mx(s,t)+LE};
  if(b-a>=2) return {-1,1};
  if(b>a){
    long k=(long)b;
    if(((k%2)+2)%2==0) r.h=1;
    else r.l=-1;
  }
  return {mx(r.l,-1),mn(r.h,1)};
}
static I Cos(I x){
  if(!fin(x)) return {-1,1};
  db p=PI_.l;
  db a=floor((x.l-1e-13)/p),b=floor((x.h+1e-13)/p);
  db s=cos(x.l),t=cos(x.h);
  I r={mn(s,t)-LE,mx(s,t)+LE};
  if(b-a>=2) return {-1,1};
  if(b>a){
    long k=(long)b;
    if(((k%2)+2)%2==0) r.h=1;
    else r.l=-1;
  }
  return {mx(r.l,-1),mn(r.h,1)};
}
static inline I Sqrt(I a){
  return {mx(0,dn(sqrt(mx(0,a.l)))),up(sqrt(mx(0,a.h)))};
}
struct F2{
  I v,d;
};  // value and derivative of a univariate function over an interval
static db snc0(db x){
  return x<1e-4?1-x*x/6:sin(x)/x;
}
static db snc1(db x){
  return x<.1?x*(-1./3+x*x*(1./30+x*x*(-1./840+x*x*(1./45360-x*x/3991680)))):(cos(x)-sin(x)/x)/x;
}
static F2 Fsinc(I x){
  if(x.l<0) x.l=0;
  if(x.h<0) x.h=0;
  if(!(x.h<3.1)) return {{-1,1},{-.5,.5}};
  I v={snc0(x.h)-2e-15,mn(1,snc0(x.l)+2e-15)};
  db m=mid(x),r=rad(x),c=snc1(m);
  return {v,cap(I{c-r/3-2e-14,c+r/3+2e-14},I{-.4363,0})};
}  // sinc=int cos(xt)dt, |f''|<=1/3
static db as0(db u){
  return u<1e-4?1+u*u/6:asin(u)/u;
}
static I as1(db u){
  if(u<.05){
    db s=u*(1./3+u*u*(3./10+u*u*(15./56+u*u*35./144)));
    db q=u*u*u;
    return {s*(1-1e-15),s*(1+1e-15)+q*q*q+1e-300};
  }
  db t=(1/sqrt((1-u)*(1+u))-asin(u)/u)/u;
  return {t-1e-13*(1+t),t+1e-13*(1+t)};
}
static F2 Fasinc(I u){
  if(u.l<0) u.l=0;
  if(u.h<0) u.h=0;
  if(!(u.h<.999)) return {{1,1.5707963267949},{0,INF}};
  I a=as1(u.l),b=as1(u.h);
  return {{mx(1,as0(u.l)-2e-15),as0(u.h)+2e-15},{mx(0,a.l),b.h}};
}  // increasing, derivative increasing
static db at0(db e){
  return e<1e-4?1-e*e/3:atan(e)/e;
}
static db at1(db e){
  return e<.05?e*(-2./3+e*e*(4./5-e*e*(6./7-e*e*(8./9-e*e*10./11)))):(1/(1+e*e)-atan(e)/e)/e;
}
static F2 Fatanc(I e){
  if(e.l<0) e.l=0;
  if(e.h<0) e.h=0;
  if(!(e.h<1e3)) return {{0,1},{-1,0}};
  db m=mid(e),r=rad(e),c=at1(m);
  return {{at0(e.h)-2e-15,mn(1,at0(e.l)+2e-15)},cap(I{c-r*(2./3)-1e-13,c+r*(2./3)+1e-13},I{-.41,0})};
}  // |f''|<=2/3
struct D{
  I v;
  I d[3];
};
static inline D cst(I a){
  return {a,{{0,0},{0,0},{0,0}}};
}
static inline D cst(db a){
  return cst(mk(a));
}
static inline D operator+(const D&a,const D&b){
  return {a.v+b.v,{a.d[0]+b.d[0],a.d[1]+b.d[1],a.d[2]+b.d[2]}};
}
static inline D operator-(const D&a,const D&b){
  return {a.v-b.v,{a.d[0]-b.d[0],a.d[1]-b.d[1],a.d[2]-b.d[2]}};
}
static inline D operator-(const D&a){
  return {-a.v,{-a.d[0],-a.d[1],-a.d[2]}};
}
static inline D operator*(const D&a,const D&b){
  return {a.v*b.v,{a.v*b.d[0]+b.v*a.d[0],a.v*b.d[1]+b.v*a.d[1],a.v*b.d[2]+b.v*a.d[2]}};
}
static inline D operator*(I a,const D&b){
  return {a*b.v,{a*b.d[0],a*b.d[1],a*b.d[2]}};
}
static inline D operator*(db a,const D&b){
  return mk(a)*b;
}
static inline D operator+(I a,const D&b){
  D r=b;
  r.v=a+b.v;
  return r;
}
static inline D operator+(db a,const D&b){
  return mk(a)+b;
}
static inline D operator-(I a,const D&b){
  D r=-b;
  r.v=a-b.v;
  return r;
}
static inline D operator-(db a,const D&b){
  D r=-b;
  r.v=mk(a)-b.v;
  return r;
}
static inline D operator-(const D&b,db a){
  D r=b;
  r.v=b.v-mk(a);
  return r;
}
static inline D ch(const D&a,F2 f){
  return {f.v,{f.d*a.d[0],f.d*a.d[1],f.d*a.d[2]}};
}
static inline D inv(const D&a){
  I i=inv(a.v);
  return ch(a,{i,-sqr(i)});
}
static inline D operator/(const D&a,const D&b){
  I i=inv(b.v);
  if(!fin(i)){
    I q=a.v*i;
    if(a.v.l>=0&&i.l>0) q={dn(a.v.l*i.l),INF};
    return {q,{{-INF,INF},{-INF,INF},{-INF,INF}}};
  }
  I q=a.v*i;
  return {q,{(a.d[0]-q*b.d[0])*i,(a.d[1]-q*b.d[1])*i,(a.d[2]-q*b.d[2])*i}};
}
static inline D sq(const D&a){
  return ch(a,{sqr(a.v),mk(2)*a.v});
}
static inline D Sq(const D&a){
  I r=Sqrt(a.v);
  return ch(a,{r,mk(.5)*inv(r)});
}
static inline D Sn(const D&a){
  return ch(a,{Sin(a.v),Cos(a.v)});
}
static inline D Cs(const D&a){
  return ch(a,{Cos(a.v),-Sin(a.v)});
}
static inline D sinc(const D&a){
  return ch(a,Fsinc(a.v));
}
static inline D asinc(const D&a){
  return ch(a,Fasinc(a.v));
}
static inline D atanc(const D&a){
  return ch(a,Fatanc(a.v));
}
static inline D hull(const D&a,const D&b){
  return {hull(a.v,b.v),{hull(a.d[0],b.d[0]),hull(a.d[1],b.d[1]),hull(a.d[2],b.d[2])}};
}
static inline D Min(const D&a,const D&b){
  if(a.v.h<=b.v.l) return a;
  if(b.v.h<=a.v.l) return b;
  D r=hull(a,b);
  r.v={mn(a.v.l,b.v.l),mn(a.v.h,b.v.h)};
  return r;
}
static inline D capv(D a,I v){
  a.v=cap(a.v,v);
  return a;
}
