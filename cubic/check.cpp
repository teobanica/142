// Resolve cubic invariants below the character-sum threshold.
#include <vector>
#include <iostream>
#include <algorithm>
#include <cassert>
using namespace std;
int power(int a,int n,int p){
 int v=1;
 while(n){if(n&1)v=v*a%p; a=a*a%p;n>>=1;}
 return v;
}
int det(int p,int parity,int z){
 int m=p/2;
 vector<int> I;
 for(int i=parity;i<m;i+=2)if(i%3)I.push_back(i);
 int n=I.size();
 vector<int> F(m,1);
 if(z){
  fill(F.begin(), F.end(),0);
  for(int u=1;u<p;u++){
    int v=power(z,u,p);
    for(int h=m-1;h>=0;h--){v=v*u%p;F[h]=(F[h]+v)%p;}
  }
 }
 int f=1;
 for(int h=1;h<m;h++){f=f*(4*h-2)%p;F[h]=F[h]*f%p;}
 vector<vector<int>> A(n,vector<int>(n));
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)A[i][j]=F[(I[i]+I[j])/2];
 int d=1;
 for(int i=0;i<n;i++){
  int k=i;while(k<n&&!A[k][i])k++;if(k==n)return 0;
  if(k!=i){swap(A[k],A[i]);d=p-d;}
  d=d*A[i][i]%p;
  int r=power(A[i][i],p-2,p);
  for(int j=i+1;j<n;j++){
   int t=(p-A[j][i])*r%p;
   for(int u=i+1;u<n;u++)A[j][u]=(A[j][u]+t*A[i][u])%p;
  }
 }
 return d;
}
int main(){
 int n=0,k=0;
 for(int p=7;p<1024;p+=6){
  bool prime=true;for(int i=2;i*i<=p;i++)if(p%i==0)prime=false;
  if(!prime) continue;
  n++;
  for(int c:{1,2}){
    int d=det(p,c,0),z=0;
    if(!d){
     for(z=2;z<p&&!d;){d=det(p,c,z);if(!d)z++;}
     k++;
    }
    if(!d){cerr<<"unresolved "<<p<<" "<<c<<"\n";return 1;}
    if(z)cout<<p<<" "<<c<<" "<<z<<" "<<d<<"\n";
  }
 }
 cout<<n<<" primes, "<<k<<" evaluation tests\n";
}
