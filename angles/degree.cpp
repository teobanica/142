#include <cstdint>
#include <iostream>
using namespace std;
using U=uint64_t;
int p=23,d,c[24],sq[23],f[23],iv[23],pw[23][23],sh[23];
long long num,good,odd,lefts, lifts;U mask[23];
void test(){
 num++;
 U m=mask[0];int t[23]={};t[0]=1;
 for(int x=1;x<23;x++){
    int y=0;
    for(int i=1;i<=d;i++)y+=pw[x][i]*c[i];
    y%=23;
    m&=mask[y];
    if(!m||++t[y]>2)return;
    f[x]=y;
 }
 good++;
 for(int i=0;i<23;i++){
    int j=1;while(j<12&&f[(i+j)%23]==f[(i+23-j)%23])j++;
    if(j==12){odd++;return;}
 }
 for(int a=3;a<=4;a++)for(int b=1;2*a+b<10;b++){
    int v=0;
    for(int i=0;i<23;i++)v+=pw[f[i]][a]*pw[i][b];
    if(v%23)return;
 }
 lefts++;
 int z=0;while(t[z]!=1)z++;
 for(int sg:{1,-1}){
  int b[11][11],h=0;
  for(int i=0;i<23;i++)for(int j=0;j<i;j++)if(f[i]==f[j]){
   int v=1;while(v<12&&(v*v+23-sg*(f[i]-z))%23)v++;
   if(v==12)goto skip;
   int a=0;for(int u=1;u<9;u+=2)for(int w=1;w+u<10;w+=2)b[h][a++]=pw[v][u]*(pw[i][w]-pw[j][w]);b[h][10]=v*(pw[i][2]-pw[j][2]);
   h++;
  }
  for(int i=0;i<1024;i++){
   for(int a=0;a<11;a++){
     int v=b[10][a];
     for(int k=0;k<10;k++)v+=((i>>k&1)?1:-1)*b[k][a];
     if((a==10)==(v%23==0))goto next;
   }
   lifts++;
   next:;
  }
  skip:;
 }
}
void rec(int j,bool fixed){
 if(!j)return test();
 if(j==1&&d>=12){
    // The coefficient of X^22 in the cube is zero.
    int z=0, u=0;
    for(int a=2;a<=d;a++)for(int b=2;b<=d;b++){
        int e=22-a-b;if(e>1&&e<=d)z+=c[a]*c[b]*c[e];
        if(e==1)u+=3*c[a]*c[b];
    }
    for(int v=0;v<23;v++)if(!( (u*v+z)%23)){c[1]=v;test();}
    return;
 }
 if(d==8&&j+16>=19&&j+16<=22){
   int z=0;for(int a=j+1;a<=d;a++)for(int b=j+1;b<=d;b++){
      int e=16+j-a-b;if(e>j&&e<=d)z+=c[a]*c[b]*c[e];
   }
   c[j]=(15*z)%23;return rec(j-1,fixed||c[j]);
 }
 if(j+d>=17&&j+d<=22){
   int z=0;for(int i=j+1;i<d;i++)z+=c[i]*c[d+j-i];
   c[j]=(11*z)%23;return rec(j-1,fixed||c[j]);
 }
 for(int i=0;i<23;i++){
   if(d-j<11&&!fixed&&i&&i!=1&&(!( (d-j)%2 )?i!=5:true))continue;
   c[j]=i;rec(j-1,fixed||i);
 }
}
int main(){
 for(int i=0;i<23;i++){sq[i*i%23]=1;pw[i][0]=1;for(int j=1;j<23;j++)pw[i][j]=pw[i][j-1]*i%23;}
 for(int i=0;i<23;i++)for(int j=0;j<46;j++)
 if(sq[(j<23?i-j+23:j-i)%23])mask[i]|=1ULL<<j;
 for(d=4;d<=14;d++){
   if(22%d==0||22-22/d*(d-2)<10)continue;
   c[d]=1;num=good=odd=lefts=lifts=0;
   rec(d-1,false);
   cout<<d<<' '<<num<<' '<<good<<' '<<odd<<' '<<lefts<<' '<<lifts<<endl;
 }
}
