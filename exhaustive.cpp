#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include <cstdint>
using I = long long;
int main(){
 I s,d,h,k,z,n,x,y; if(scanf("%lld%lld%lld%lld",&s,&d,&h,&k)!=4) return 1;
 std::vector<int> X,Y,Z;
 for(int i=0;i<k;i++){
  if(scanf("%lld%lld",&z,&n)!=2) return 1;
  for(int j=0;j<n;j++){
   if(scanf("%lld%lld",&x,&y)!=2 || std::abs(x)>1000000 || std::abs(y)>1000000 || std::abs(z)>1000000)return 1;
   X.push_back(x); Y.push_back(y); Z.push_back(z);
  }
 }
 I maximum=0; const int len=X.size();
 for(int i=0;i<len;i++){
  const int x=X[i],y=Y[i],z=Z[i]; I best=0;
  #pragma omp simd reduction(max:best)
  for(int j=i+1;j<len;j++){
   I a=X[j]-x,b=Y[j]-y,c=Z[j]-z;
   best=std::max(best,a*a+3*b*b+6*c*c);
  }
  maximum=std::max(maximum,best);
 }
 printf("n=%d pairs=%lld max=%lld margin=%lld\n",len,I(len)*(len-1)/2,maximum,s*s-maximum);
 return maximum>s*s;
}
