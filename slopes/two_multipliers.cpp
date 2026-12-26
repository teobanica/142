/*
  Exact leading slope test for permutations with two multipliers, up to 4095.
  Run g++ -O3 -std=c++17 two_multipliers.cpp -o two_multipliers && ./two_multipliers
  The optional first argument is an upper bound from 5 to 4095.
  All elimination uses signed 64-bit integer arithmetic.
  All dot products and elimination entries are bounded by 4096^3. The numerator for normalization is bounded by 4096^4.
*/
#include <iostream>
#include <vector>
#include <algorithm>
#include <cassert>
#include <cstdlib>
using namespace std;
using vec=vector<int>;
using mat=vector<vec>;
int p,m;
int mod(long long a){int x=a%p;return x<0?x+p:x;}
int power(int a,int b){
 int y=1;while(b){if(b&1)y=y*a%p;a=a*a%p;b>>=1;}return y;
}
bool nonsing(const vec &a,const vec &h){
 int n=a.size();
 vector<vector<long long>> A(n,vector<long long>(n));
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)A[i][j]=h[a[i]+a[j]];
 for(int k=0;k<n;k++){
  int r=k;while(r<n && !mod(A[r][k]))r++;
  if(r==n)return false;
  swap(A[k],A[r]);
  int iv=power(mod(A[k][k]),p-2);
  auto row=A[k].data();
  for(int j=k+1;j<n;j++)row[j]=mod(row[j]*iv);
  for(int i=k+1;i<n;i++){
   auto v=A[i].data();int c=mod(v[k]);
   if(c)for(int j=k+1;j<n;j++)v[j]-=c*row[j];
  }
 }
 return true;
}
int check(int e, const vec &S,const vec &h){
 // Directly test the compressed leading matrix if the determinant test fails.
 int n=S.size();
 vec inv(p,1);
 for(int i=1;i<p;i++)inv[i]=inv[i-1]*power(i,p-2)%p;
 mat A(n,vec(n));
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  int x=m-S[i], y=S[j];
  A[i][j]=mod((y%2?-1:1)*h[x+y]*inv[x]%p*inv[y]);
 }
 int count=0;
 for(int z=2;z<p;z++){
  int ord=1;for(int v=z;v!=1;v=v*z%p)ord++;
  if(ord!=e)continue;
  // d_j=(1-z^j)/2, with u=zv. B_ij=A_ij*d_j*v^j.
  vec d(n),f1(p),f2(p);
  for(int i=0;i<n;i++)d[i]=mod((1-power(z,S[i]))*((p+1)/2));
  for(int i=0;i<n;i++){
   f1[S[i]]=mod(A[i][i]*d[i]);
   for(int j=0;j<n;j++){
    int &c=f2[S[i]+S[j]];
    c=mod(c+A[i][j]*d[j]%p*(A[j][i]*d[i]%p));
   }
  }
  auto eval=[](const vec &f,int x){int y=0;for(int j=p-1;j>=0;j--)y=(y*x+f[j])%p;return y;};
  // v and zv interchanged produce conjugate matrices after a dilation.
  for(int v=1;v<p;v++)if(v<z*v%p){
   count++;
   if(eval(f1,v)||eval(f2,v))continue;
   // Check powers at most n for nilpotence. Traces suffice since n<p.
   mat B=A, Bt=A;
   for(int j=0;j<n;j++){
    int w=d[j]*power(v,S[j])%p;
    for(int i=0;i<n;i++)Bt[j][i]=B[i][j]=B[i][j]*w%p;
   }
   mat C=B;
   bool pass=false;
   for(int k=2;k<=n;k++){
    mat D(n,vec(n));int tr=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
     long long s=0;for(int l=0;l<n;l++)s+=C[i][l]*Bt[j][l];
     D[i][j]=mod(s);if(i==j)tr+=D[i][i];
    }
    if(tr%p){pass=true;break;}
    C.swap(D);
   }
   if(!pass){cerr<<"unresolved "<<p<<" "<<e<<" "<<v<<" "<<z*v%p<<endl;exit(1);}
  }
 }
 return count;
}
int main(int argc,char**argv){
 int bound=argc>1?atoi(argv[1]):4095;if(bound<5||bound>4095)return 2;
 int primes=0,divisors=0,exceptions=0,pairs=0;
 for(p=5;p<=bound;p+=2){
  bool prime=true;for(int k=2;k*k<=p;k++)if(p%k==0)prime=false;
  if(!prime)continue;
  primes++;m=p/2;
  vec h(p);h[0]=1;
  for(int i=2;i<p;i+=2)h[i]=h[i-2]*(2*i-2)%p;
  for(int e=3;e<m;e+=2)if(m%e==0){
   divisors++;vec even,odd,S;
   for(int a=1;a<m;a++)if(a%e){(a%2?odd:even).push_back(a);S.push_back(a);}
   bool l=nonsing(even,h);
   if(m%2==0 && l)continue;
   bool r=nonsing(odd,h);
   if((m%2 && l&&r)||(!(m%2)&&r))continue;
   exceptions++;int c=check(e,S,h);pairs+=c;
   cout<<"p="<<p<<" e="<<e<<" checked "<<c<<" unordered pairs"<<endl;
  }
 }
 cout<<primes<<" primes, "<<divisors<<" odd proper divisor cases, "<<exceptions<<" exceptions to determinant test, "<<pairs<<" directly tested pairs."<<endl;
}
