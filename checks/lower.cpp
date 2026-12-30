// Independent exact Z/(2^e) rank check of the integer perturbation costs.
// Compile: g++ -O3 -std=c++17 lower.cpp -o check && ./check
#include <array>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <vector>
#include <algorithm>
using namespace std;
using i64 = int64_t;
using Mat = vector<i64>;
// Count nonzero Smith entries modulo 2^e. Odd-pivot elimination;
// when all remaining entries are even, divide by 2 and halve modulus.
int rho(Mat A,int n,i64 mod) {
  int r=0;
  while(r<n && mod>1) {
    int u=-1,v=-1;
    for(int i=r;i<n && u<0;++i)
      for(int j=r;j<n;++j) if(A[i*n+j]&1){u=i;v=j;break;}
    if(u<0) {
      for(int i=r;i<n;++i) for(int j=r;j<n;++j) A[i*n+j]/=2;
      mod/=2;
      continue;
    }
    for(int j=r;j<n;++j) swap(A[u*n+j],A[r*n+j]);
    for(int i=r;i<n;++i) swap(A[i*n+v],A[i*n+r]);
    const i64 p=A[r*n+r];
    // For odd p, Newton iteration gives inverse modulo powers of 2.
    uint64_t inv=1, pp=p;
    for(int i=0;i<6;++i) inv*=2-pp*inv;
    for(int i=r+1;i<n;++i) {
      i64 t=(uint64_t(A[i*n+r])*inv)&(mod-1);
      for(int j=r+1;j<n;++j) A[i*n+j]=(A[i*n+j]-t*A[r*n+j])&(mod-1);
    }
    ++r;
  }
  return r;
}
void scan(int n,int b,int q) {
  i64 a=1LL<<b, mod=1LL<<(b+q);
  Mat A(n*n);
  for(int i=0;i<n;++i) A[i*n+i]=a;
  vector<i64> count(6),mindrop(6,0);
  // Enumerate all F with total squared cost <=5, including ±2.
  auto go=[&](auto &&self,int j,int w)->void {
    if(j==n*n){
      ++count[w]; int drop=n-rho(A,n,mod);
      mindrop[w]=max(mindrop[w],i64(drop));
      if(drop>0 && w<3*drop){cerr<<"COUNTEREXAMPLE"<<endl;exit(1);}
      return;
    }
    const i64 orig=A[j];
    for(int v=-2;v<=2;++v) if(w+v*v<=5){
      A[j]=(orig-v)&(mod-1);self(self,j+1,w+v*v);
    }
    A[j]=orig;
  };
  go(go,0,0);
  i64 total=0;for(auto x:count)total+=x;
  cout<<"n="<<n<<" b="<<b<<" q="<<q<<" all_candidates="<<total<<" max_coranks_by_cost_0_to_5=";
  for(auto x:mindrop)cout<<x<<",";
  cout<<" PASS\n";
}
void witness(int n,int b,int q,int k){
  i64 a=1LL<<b,mod=1LL<<(b+q); Mat A(n*n);
  for(int i=0;i<n;++i)A[i*n+i]=a;
  for(int i=0;i<k;++i)for(int j=0;j<3;++j)A[(4*i+j)*n+4*i+j+1]=mod-1;
  if(rho(A,n,mod)!=n-k){cerr<<"WITNESS FAILED\n";exit(1);}
  cout<<"witness n="<<n<<" b="<<b<<" q="<<q<<" k="<<k<<" cost="<<3*k<<" PASS\n";
}
int main(){
  for(int n=2;n<=5;++n)for(int b=1;b<=2;++b)scan(n,b,2*b+1);
  witness(4,1,3,1); witness(8,1,3,2); witness(12,1,3,3);
  witness(9,4,10,2); witness(9,4,9,2); witness(9,4,12,2);
  cout<<"ALL PASS\n";
}
