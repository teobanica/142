// Prime bistochastic chirps, p = 7, 11, 19. C++17 with optional OpenMP.
// The moment filter and the trace tests use integer arithmetic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Count=uint64_t;
constexpr int power(int b,int e){return e?b*power(b,e-1):1;}
template<int p> struct Search {
    static_assert(p%4==3);
    static constexpr int m=(p-1)/2, full=(1<<(p-1))-1, base=power(3,m);
    using Perm=array<int,p>;
    using Part=array<uint8_t,m>;
    struct Node {Part images; int next;};
    vector<Node> nodes;
    vector<int> first;
    int sq[p][p]{},digit[p][p]{},bit[p][p]{},weight[p][p]{},X[m]{};
    Count sets=0, paired=0,sparse=0,passes[2][5]{},extra=0;
    Search():first(p*base,-1){
        nodes.reserve(120000);
        for(int i=1;i<=m;i++)X[i-1]=i*i%p;
        for(int i=0;i<p;i++)for(int j=0;j<p;j++){
            int d=abs(i-j);
            sq[i][j]=(d*d)%p;
            if(d){digit[i][j]=power(3,min(d,p-d)-1);bit[i][j]=1<<(min(d,p-d)-1);}
            weight[i][j]=(i*i*j)%p;
        }
    }
    void merge(const Search &r){
        sets+=r.sets;paired+=r.paired;sparse+=r.sparse;extra+=r.extra;
        for(int k=0;k<2;k++)for(int j=0;j<5;j++)passes[k][j]+=r.passes[k][j];
    }
    bool trace2(const Perm &r)const{
        int c[p]{};
        for(int i=0;i<p;i++){
            ++c[2*sq[i][r[i]]%p];
            for(int j=0;j<i;j++)c[(sq[i][r[j]]+sq[j][r[i]])%p]+=2;
        }
        for(int i=1;i<p;i++)if((c[i]-c[0])%p)return false;
        return true;
    }
    // Count closed walks, expanding in (w-1)^j after removing the last
    // cyclotomic coefficient. An infinite valuation uses the sentinel 999.
    template<int k> int value(const Perm &r)const{
        static_assert(k>=1 && k<=4);
        int c[p]{};
        for(int i=0;i<p;i++){
            if constexpr(k==1){c[sq[i][r[i]]]++;continue;}
            for(int j=0;j<p;j++){
                int x=sq[i][r[j]];
                if constexpr(k==2){c[(x+sq[j][r[i]])%p]++;continue;}
                for(int h=0;h<p;h++){
                    int y=x+sq[j][r[h]];
                    if constexpr(k==3){c[(y+sq[h][r[i]])%p]++;continue;}
                    for(int l=0;l<p;l++)c[(y+sq[h][r[l]]+sq[l][r[i]])%p]++;
                }
            }
        }
        assert(accumulate(c,c+p,0)==power(p,k));
        int choose[p][p]{};
        for(int i=0;i<p;i++){
            choose[i][0]=1;
            for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
        }
        int val=999;
        for(int j=0;j<p-1;j++){
            int64_t x=0;
            for(int t=j;t<p-1;t++)x+=int64_t(c[t]-c[p-1])*choose[t][j];
            if(x){
                int v=j;
                while(x%p==0){x/=p;v+=p-1;}
                val=min(val,v);
            }
        }
        return val;
    }
    void test(const Perm &r,int kind){
        if(!trace2(r))return;
        passes[kind][2]++;
        int w1=value<1>(r),w2=value<2>(r),w3=value<3>(r);
        assert(w1>=m && w2>=2*m);
        if(w3<3*m)return;
        passes[kind][3]++;
        int w4=value<4>(r);
        bool affine=true;
        for(int i=0;i<p;i++)if((r[i]-r[0]-i*(r[1]-r[0]))%p)affine=false;
        if(!affine){
            #pragma omp critical
            {
                cout<<"Nonaffine three-trace survivor at p="<<p<<"   r=";
                for(int x:r)cout<<" "<<x;
                cout<<"   valuations="<<w1<<","<<w2<<","<<w3<<","<<w4<<endl;
            }
        }
        if(w4<4*m)return;
        passes[kind][4]++;
        if(!affine)extra++;
    }
    void join(int index,const Part &part){
        for(int z=first[index];z!=-1;z=nodes[z].next){
            ++paired;
            auto &a=nodes[z].images;
            Perm r{};
            for(int h=0;h<m;h++){r[X[h]]=a[h];r[p-X[h]]=p-part[h];}
            test(r,0);
        }
    }
    // On the second half use y=-r(-i). Multiplicity unchanged, A has opposite sign.
    template<bool store,int i> inline void half(int mask,int code,int A,int seen,int twice,Part &part){
        int x=X[i];
        for(int bits=mask&~(1<<(x-1));bits;bits&=bits-1){
            int j=__builtin_ctz((unsigned)bits)+1;
            int u=bit[x][j];
            if(u&twice)continue;
            int c=code+digit[x][j],a=A+weight[x][j];
            part[i]=(uint8_t)j;
            if constexpr(i+1==m){
                int index=(store?c:base-1-c)*p+a%p;
                if constexpr(store){
                    int pos=(int)nodes.size();
                    nodes.push_back({part,first[index]});
                    first[index]=pos;
                }else if(first[index]!=-1)join(index,part);
            }else{
                half<store,i+1>(mask^(1<<(j-1)),c,a,seen|u,twice|(seen&u),part);
            }
        }
    }
    // Find the least image set under multiplication by squares and
    // multiplication of its complement by nonsquares.
    void pairs(int S){
        int T=0;
        for(int j=1;j<p;j++)if(!(S&(1<<(j-1))))T|=1<<(p-j-1);
        for(int x:X){
            int a=0,b=0;
            for(int j=1;j<p;j++){
                int u=1<<(x*j%p-1);
                if(S&(1<<(j-1)))a|=u;
                if(T&(1<<(j-1)))b|=u;
            }
            if(a<S||b<S)return;
        }
        sets++;
        nodes.clear();
        fill(first.begin(),first.end(),-1);
        Part part{};
        half<true,0>(S,0,0,0,0,part);
        half<false,0>(T,0,0,0,0,part);
    }
    template<int i> inline void support_half(int mask,const int*x,int used,Perm &r){
        for(int bits=mask&~(1<<x[i]);bits;bits&=bits-1){
            int j=__builtin_ctz((unsigned)bits),t=bit[x[i]][j];
            if(used&t)continue;
            r[x[i]]=j;
            if constexpr(i+1<m)support_half<i+1>(mask^(1<<j),x,used|t,r);
            else{sparse++;test(r,1);}
        }
    }
    void support(int S){
        int x[m],n=0,sum=0;
        for(int j=0;j<p;j++)if(S&(1<<j)){x[n++]=j;sum+=j;}
        if(sum%p)return;
        assert(n==m);
        Perm r;
        iota(r.begin(),r.end(),0);
        support_half<0>(S,x,0,r);
    }
    bool run(){
        #pragma omp parallel
        {
            Search local;
            #pragma omp for schedule(dynamic,8)
            for(int S=0;S<(1<<p);S++){
                if(__builtin_popcount((unsigned)S)!=m)continue;
                if(S<=full)local.pairs(S);
                local.support(S);
            }
            #pragma omp critical
            merge(local);
        }
        cout<<"p="<<p<<" sets="<<sets<<" paired="<<paired
            <<" k2="<<passes[0][2]<<" k3="<<passes[0][3]<<" k4="<<passes[0][4]
            <<" support="<<sparse<<" k2="<<passes[1][2]<<" k3="<<passes[1][3]
            <<" k4="<<passes[1][4]<<" nonaffine_k4="<<extra<<endl;
        return !extra && passes[0][4]==p-2 && !passes[1][4];
    }
};
int main(){
    if(!Search<7>().run()||!Search<11>().run()||!Search<19>().run())return 1;
}
