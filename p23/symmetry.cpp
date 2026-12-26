// Symmetry reductions for bistochastic chirps in degree 23.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
using namespace std;
using Count=uint64_t;
constexpr int p=23,m=11,all=(1<<p)-1;
struct Search{
    int r[p]{},sq[p][p]{},bit[p][p]{};
    Count supports=0,first=0,second=0,third=0,extra=0;
    Search(){
        iota(r,r+p,0);
        for(int i=0;i<p;i++)for(int j=0;j<p;j++){
            int d=abs(i-j);
            sq[i][j]=d*d%p;
            if(d)bit[i][j]=1<<(min(d,p-d)-1);
        }
    }
    void merge(const Search &a){
        supports+=a.supports;first+=a.first;second+=a.second;third+=a.third;extra+=a.extra;
    }
    bool trace2()const{
        int c[p]{};
        for(int i=0;i<p;i++){
            ++c[2*sq[i][r[i]]%p];
            for(int j=0;j<i;j++)c[(sq[i][r[j]]+sq[j][r[i]])%p]+=2;
        }
        for(int i=1;i<p;i++)if((c[i]-c[0])%p)return false;
        return true;
    }
    bool trace3()const{
        int c[p]{};
        for(int i=0;i<p;i++)for(int j=0;j<p;j++)for(int k=0;k<p;k++)
            c[(sq[i][r[j]]+sq[j][r[k]]+sq[k][r[i]])%p]++;
        int choose[p][p]{};
        for(int i=0;i<p;i++){
            choose[i][0]=1;
            for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
        }
        for(int j=0;j<p-1;j++){
            int64_t x=0;
            for(int t=j;t<p-1;t++)x+=int64_t(c[t]-c[p-1])*choose[t][j];
            if(x%(j<m?p*p:p))return false;
        }
        return true;
    }
    void test(){
        first++;
        int A=0,B=0;
        for(int i=1;i<p;i++){
            A+=i*i*r[i];
            B+=i*r[i]*r[i];
        }
        if(A%p&&B%p)return;
        if(!trace2())return;
        second++;
        if(!trace3())return;
        third++;
        for(int i=0;i<p;i++)if((r[i]-r[0]-i*(r[1]-r[0]))%p){
            ++extra;
            #pragma omp critical
            {
                cout<<"Nonaffine three-trace survivor:";
                for(int x:r)cout<<" "<<x;
                cout<<endl;
            }
            break;
        }
    }
    // Search permutations odd under x -> -x.
    void odd(int i,int mask,int used){
        if(i==m+1){test();return;}
        for(int a=mask;a;a&=a-1){
            int j=__builtin_ctz((unsigned)a);
            int u=bit[i][j];
            if(!u||(u&used))continue;
            r[i]=j;r[p-i]=p-j;
            odd(i+1,mask^(1<<j)^(1<<(p-j)),used|u);
        }
    }
    // Search r where eps*r is a fixed-point-free involution on mask.
    template<int eps> void pairup(int mask,int used){
        if(!mask){test();return;}
        int i=__builtin_ctz((unsigned)mask);
        mask^=1<<i;
        for(int a=mask;a;a&=a-1){
            int j=__builtin_ctz((unsigned)a);
            int v=eps==1?j:p-j;
            int u=bit[i][v];
            if(!u||(u&used))continue;
            r[i]=v;r[j]=eps==1?i:p-i;
            pairup<eps>(mask^(1<<j),used|u);
        }
    }
    void negative(){
        for(int S=0;S<(1<<m);S++){
            int mask=all-1,used=0;
            for(int a=S;a;a&=a-1){
                int i=__builtin_ctz((unsigned)a)+1;
                mask^=(1<<i)|(1<<(p-i));
                r[i]=p-i;r[p-i]=i;
                used|=bit[i][p-i];
            }
            pairup<-1>(mask,used);
        }
    }
    void quadratic(){
        bool Q[p]{};
        for(int i=1;i<=m;i++)Q[i*i%p]=true;
        for(int u=2;u<p;u++)for(int v=2;v<p;v++)if(Q[u]==Q[v]){
            for(int i=1;i<p;i++)r[i]=(Q[i]?u:v)*i%p;
            test();
        }
    }
    void sparse(int dom,int img,int used){
        if(!dom){test();return;}
        int i=__builtin_ctz((unsigned)dom);
        for(int bits=img&~(1<<i);bits;bits&=bits-1){
            int j=__builtin_ctz((unsigned)bits),t=bit[i][j];
            if(used&t)continue;
            r[i]=j;
            sparse(dom^(1<<i),img^(1<<j),used|t);
        }
        r[i]=i;
    }
    void reduce(int S){
        int sum=0;
        for(int a=S;a;a&=a-1)sum+=__builtin_ctz((unsigned)a);
        if(sum%p)return;
        for(int h=2;h<p;h++){
            int v=0;
            for(int a=S;a;a&=a-1)v|=1<<(h*__builtin_ctz((unsigned)a)%p);
            if(v<S)return;
        }
        supports++;
        sparse(S,S,0);
    }
    void moved(){
        #pragma omp parallel
        {
            Search local;
            #pragma omp for schedule(dynamic,1024)
            for(int S=0;S<=all;S++)if(__builtin_popcount((unsigned)S)==m)local.reduce(S);
            #pragma omp critical
            merge(local);
        }
    }
    void run(int i){
        if(i==0)quadratic();
        if(i==1)odd(1,all-1,0);
        if(i==2)pairup<1>(all-1,0);
        if(i==3)negative();
        if(i==4)moved();
        cout<<"case="<<i<<" supports="<<supports<<" first="<<first<<" second="<<second<<" third="<<third<<" extra="<<extra<<endl;
    }
};
int main(){
    for(int i=0;i<5;i++) Search().run(i);
}
