// Nonvanishing witnesses for the two parity blocks of the resolvent.
#include <cassert>
#include <algorithm>
#include <array>
#include <iostream>
#include <cstdint>
using namespace std;
constexpr int N=26,P=103;
using Row=array<int,N>;using Mat=array<Row,N>;
int p,m,n,iv[P],fac[P],pw[P][P],mod[P*P*2];
Mat mats[24],stackM[N+1];int tries,par;uint64_t excluded;uint64_t tested,extra;
bool ok(int t,uint64_t subset){
 Mat A;int I[N],s=0;
 for(int i=0;i<n;i++)if(subset>>i&1)I[s++]=i;
 for(int i=0;i<s;i++)for(int j=0;j<s;j++)A[i][j]=mats[t][I[i]][I[j]];
 for(int i=0;i<s;i++){
   int a=i;while(a<s&&!A[a][i])a++;if(a==s)return false;
   if(a!=i)for(int j=i;j<s;j++)swap(A[i][j],A[a][j]);
   for(int j=i+1;j<s;j++){
    int x=mod[A[j][i]*(p-iv[A[i][i]])];
    for(int k=i+1;k<s;k++)A[j][k]=mod[A[j][k]+A[i][k]*x];
   }
 }
 return true;
}
void check(uint64_t subset){
 for(int i=0;i<n;i++)if(!(subset>>i&1)){
   int h=par+2*i;
   if(h<3){excluded++;return;}
   for(int j=i+1;j<n;j++)if((par+2*j)%h==0&&(subset>>j&1)){excluded++;return;}
 }
 extra++;
 for(int i=1;i<=tries;i++)if(ok(i,subset))return;
 cout<<"\n"<<"Unresolved at p="<<p<<" parity="<<par<<" mask="<<subset<<"\ncontinued p="<<p;return;
}
void walk(int a,int level,uint64_t subset){
 if(a==n){tested++;return;}
 walk(a+1,level,subset);
 auto &A=stackM[level];auto &B=stackM[level+1];
 subset|=1ULL<<a;
 if(!A[a][a]){
   check(subset);tested++;
   for(uint64_t j=1;j<(1ULL<<(n-1-a));j++){
    auto mask=subset|(j<<(a+1));tested++;if(!ok(0,mask))check(mask);
   }
   return;
 }
 for(int i=a+1;i<n;i++){
   int u=mod[A[a][i]*(p-iv[A[a][a]])];
   for(int j=i;j<n;j++)B[i][j]=mod[A[i][j]+u*A[a][j]];
 }
 walk(a+1,level+1,subset);
}
int main(int argc,char**argv){
 int bound=argc>1?atoi(argv[1]):101;assert(bound<=101);
 for(p=5;p<=bound;p+=2){
  bool prime=true;for(int d=3;d*d<=p;d++)if(p%d==0)prime=false;
  if(!prime)continue;
  m=p/2;
  for(int i=0;i<2*P*P;i++)mod[i]=i%p;
  fac[0]=1;
  for(int i=1;i<p;i++){
    fac[i]=fac[i-1]*i%p;pw[i][0]=1;
    for(int j=1;j<p;j++){pw[i][j]=pw[i][j-1]*i%p;if(i*j%p==1)iv[i]=j;}
  }
  cout<<p;
  for(int c=1;c<=2;c++){
   par=c; n=(m-c+1)/2;assert(n<N);
   tries=min(23,p-1);
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    int h=c+i+j;
    int f=mod[fac[2*h]*iv[fac[h]]];
    mats[0][i][j]=f;
    for(int t=1;t<=tries;t++){
      int s=0;for(int u=1;u<p;u++)s+=pw[t][u]*pw[u][m-h];
      mats[t][i][j]=(s%p)*f%p;
    }
   }
   stackM[0]=mats[0];tested=extra=excluded=0;walk(0,0,0);
   assert(tested==(1ULL<<n));cout<<" "<<tested<<" "<<extra<<" "<<excluded;
  }
  cout<<endl;
 }
}
