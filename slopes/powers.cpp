#include <iostream>
#include <cstdlib>
#include <vector>
#include <numeric>
#include <cassert>
using namespace std;
int p;
int power(int x,int n){int s=1;while(n){if(n&1)s=s*x%p;x=x*x%p;n>>=1;}return s;}
using V=vector<int>;
using T=vector<V>;
bool regular(const T &b){
 vector<vector<long long>> A;
 for(auto &v:b)A.emplace_back(v.begin(),v.end());
 int n=A.size();
 for(int i=0;i<n;i++){
  int r=i;while(r<n&&!(A[r][i]%p))r++;
  if(r==n)return false;
  swap(A[r],A[i]);int inv=power(A[i][i]%p,p-2);
  for(int k=i+1;k<n;k++)A[i][k]=A[i][k]*inv%p;
  for(int j=i+1;j<n;j++)if(A[j][i]){
    int x=p-A[j][i]%p;
    for(int k=i+1;k<n;k++)A[j][k]+=x*A[i][k];
  }
 }
 return true;
}
void check(const V &S,int delta,T B){
 int n=S.size();V I(p,1),f1(p),f2(2*p);
 for(int i=1;i<p;i++)I[i]=I[i-1]*power(i,p-2)%p;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)
   B[i][j]=B[i][j]*I[delta-S[i]]%p*I[S[j]]%p*((S[j]&1)?1:p-1)%p;
 for(int i=0;i<n;i++){
   f1[S[i]]=B[i][i];
   for(int j=0;j<n;j++){int &t=f2[S[i]+S[j]];t=(t+B[i][j]*B[j][i])%p;}
 }
 auto eval=[](const V& f,int u){int x=0;for(int j=int(f.size())-1;j>=0;j--)x=(x*u+f[j])%p;return x;};
 int count=0;
 for(int u=1;u<p;u++)if(!eval(f1,u)&&!eval(f2,u)){
   count++;
   T A=B;
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)A[i][j]=B[i][j]*power(u,S[j])%p;
   T C=A;
   bool pass=false;
   for(int k=2;k<=n;k++){
    T D(n,V(n));int tr=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
      long long s=0;for(int l=0;l<n;l++)s+=C[i][l]*A[l][j];D[i][j]=s%p;
      if(i==j)tr+=D[i][j];
    }
    if(tr%p){pass=true;break;}C.swap(D);
   }
   if(!pass){cout<<" UNRESOLVED u="<<u<<endl;exit(1);}
 }
 cout<<" explicit "<<count<<endl;
}
int main(int argc,char**argv){
 int limit=argc>1?atoi(argv[1]):8191;
 assert(limit<=8191);
 int total=0,bad=0,one=0;
 for(p=5;p<=limit;p+=2){
  bool prime=true;for(int a=3;a*a<=p;a+=2)if(p%a==0)prime=false;
  if(!prime)continue;
  int n=p-1;
  V h(2*p);h[0]=1;for(int i=2;i<2*p;i+=2)h[i]=h[i-2]*(2*i-2)%p;
  for(int d=3;d<n;d+=2)if(gcd(d,n)==1){
    total++;
    int delta=n;V S;
    for(int a=1;a<delta;a++){
     int w=a+n-a*d%n;
     if(w<delta){delta=w;S.clear();}
     if(w==delta)S.push_back(a);
    }
    assert(!S.empty()&&delta<n&&!(delta&1));int s=S.size();
    if(s==1){one++;continue;}
    if(S[1]-S[0]==2)continue;
    T B(s,V(s));for(int i=0;i<s;i++)for(int j=0;j<s;j++)B[i][j]=h[delta-S[i]+S[j]];
    if(!regular(B)){
     bad++;cout<<p<<" "<<d<<" "<<delta<<" "<<s;check(S,delta,B);
    }
  }
 }
 cout<<"graphs "<<total<<" single "<<one<<" bad "<<bad<<endl;
}
