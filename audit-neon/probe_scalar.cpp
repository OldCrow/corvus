// Scalar entry points (gamma_p/q, beta_p/q, *_inv) vs span-of-1, edge + random inputs.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>
#include "corvus/corvus.h"
using std::span;
static uint64_t B(double x){uint64_t b;std::memcpy(&b,&x,8);return b;}
static double D(uint64_t b){double x;std::memcpy(&x,&b,8);return x;}
int main(){
  std::mt19937_64 g(7);
  std::vector<double> sp={D(0x7ff8000000000000ull),D(0x7ff8000000000123ull),0.0,-0.0,HUGE_VAL,-HUGE_VAL,1.0,0.5,2.0,1e-300,1e300,5e-324,2.2250738585072014e-308,1.7976931348623157e308,-1.0,0.999999,1e-17,10.0,100.0};
  auto draw=[&](){ switch(g()%4){case 0:return sp[g()%sp.size()];case 1:return D(g());case 2:return std::pow(10.0,(double(g()%1000)/1000.0)*40-20);default:return double(g()%10000)/10000.0;} };
  size_t bad=0,n=0;
  for(int it=0;it<300000;++it){
    double a=draw(),b=draw(),c=draw(),o=0;
    auto cmp=[&](const char*nm,double s){ ++n; if(B(s)!=B(o)){ if(bad++<8) std::printf("MISMATCH %s %016llx %016llx %016llx scalar %016llx span %016llx\n",nm,(unsigned long long)B(a),(unsigned long long)B(b),(unsigned long long)B(c),(unsigned long long)B(s),(unsigned long long)B(o)); } };
    double A[1]={a},Bv[1]={b},C[1]={c};
    corvus::gamma_p(span<const double>(A),span<const double>(Bv),span<double>(&o,1)); cmp("gamma_p",corvus::gamma_p(a,b));
    corvus::gamma_q(span<const double>(A),span<const double>(Bv),span<double>(&o,1)); cmp("gamma_q",corvus::gamma_q(a,b));
    corvus::gamma_p_inv(span<const double>(A),span<const double>(Bv),span<double>(&o,1)); cmp("gamma_p_inv",corvus::gamma_p_inv(a,b));
    corvus::gamma_q_inv(span<const double>(A),span<const double>(Bv),span<double>(&o,1)); cmp("gamma_q_inv",corvus::gamma_q_inv(a,b));
    if(it%10==0){
    corvus::beta_p(span<const double>(A),span<const double>(Bv),span<const double>(C),span<double>(&o,1)); cmp("beta_p",corvus::beta_p(a,b,c));
    corvus::beta_q(span<const double>(A),span<const double>(Bv),span<const double>(C),span<double>(&o,1)); cmp("beta_q",corvus::beta_q(a,b,c));
    corvus::beta_p_inv(span<const double>(A),span<const double>(Bv),span<const double>(C),span<double>(&o,1)); cmp("beta_p_inv",corvus::beta_p_inv(a,b,c));
    corvus::beta_q_inv(span<const double>(A),span<const double>(Bv),span<const double>(C),span<double>(&o,1)); cmp("beta_q_inv",corvus::beta_q_inv(a,b,c));}
  }
  std::printf("scalar vs span-of-1: %zu comparisons, %zu mismatches\n",n,bad); return bad!=0;
}
