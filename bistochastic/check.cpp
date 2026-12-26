// Exact search for finite-order, bistochastic prime Butson matrices.
// C++17. Optional OpenMP over image sets. See README.md for the proof.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Count = int64_t;
constexpr int power(int b, int e) {return e ? b*power(b,e-1) : 1;}
// By default we use only dilation symmetry. Compile with -DMOMENT to use
// the independent cubic filter instead of the least-ratio condition.
#ifdef MOMENT
constexpr bool moment=true;
#else
constexpr bool moment=false;
#endif
template<int p> struct Search {
    static constexpr int m=(p-1)/2, full=(1<<(p-1))-1, base=power(3,m);
    using Perm=array<int,p>;
    using Part=array<uint8_t,m>;
    struct Node {Part images; int next;};
    vector<Node> nodes;
    vector<int> first;
    int sq[p][p]{}, digit[p][p]{}, ratio[p][p]{}, weight[p][p]{};
    Count paired=0, selected=0, sparse=0, passes[2][m+1]{}, extra=0;
    Search(): first(moment?p*base:base,-1) {
        for(int i=0;i<p;i++)for(int j=0;j<p;j++){
            int d=abs(i-j);
            sq[i][j]=(d*d)%p;
            if(d) digit[i][j]=power(3,min(d,p-d)-1);
            weight[i][j]=(i*i*j)%p;
            if(i)for(int u=0;u<p;u++)if(u*i%p==j)ratio[i][j]=u;
        }
    }
    void merge(const Search &r){
        paired+=r.paired; selected+=r.selected; sparse+=r.sparse; extra+=r.extra;
        for(int k=0;k<2;k++)for(int j=0;j<=m;j++)passes[k][j]+=r.passes[k][j];
    }
    bool trace2(const Perm &r) const {
        int c[p]{};
        for(int i=0;i<p;i++){
            ++c[2*sq[i][r[i]]%p];
            for(int j=0;j<i;j++)
                c[(sq[i][r[j]]+sq[j][r[i]])%p]+=2;
        }
        for(int i=1;i<p;i++) if((c[i]-c[0])%p) return false;
        return true;
    }
    // Count walks in Z[X]/(X^p-1), then convert the trace to the basis (zeta-1)^j.
    int depth(const Perm &r) const {
        Count a[p][p][p]{},b[p][p][p],choose[p][p]{};
        for(int i=0;i<p;i++){
            choose[i][0]=1;
            for(int j=1;j<=i;j++) choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
            for(int j=0;j<p;j++)a[i][j][sq[i][r[j]]]=1;
        }
        for(int k=1;k<=m;k++){
            Count c[p]{};
            for(int i=0;i<p;i++)for(int t=0;t<p;t++)c[t]+=a[i][i][t];
            for(int j=0;j<p-1;j++){
                Count x=0;
                for(int t=j;t<p-1;t++)x+=(c[t]-c[p-1])*choose[t][j];
                for(int v=j;v<k*m;v+=p-1){if(x%p)return k-1; x/=p;}
            }
            if(k==m)break;
            for(auto &row:b) for(auto &entry:row) fill_n(entry,p,0);
            for(int i=0;i<p;i++)for(int j=0;j<p;j++)for(int u=0;u<p;u++)
                for(int t=0;t<p;t++)b[i][u][(t+sq[j][r[u]])%p]+=a[i][j][t];
            for(int i=0;i<p;i++)for(int j=0;j<p;j++)copy_n(b[i][j],p,a[i][j]);
        }
        return m;
    }
    void test(const Perm &r,int kind){
        if(!trace2(r))return;
        int d=depth(r);
        assert(d>=2);
        for(int i=2;i<=d;i++)passes[kind][i]++;
        if(d<m)return;
        for(int i=0;i<p;i++)if((r[i]-r[0]-i*(r[1]-r[0]))%p){
            ++extra;
            #pragma omp critical
            {
                cout<<"Nonaffine survivor at p="<<p;
                for(int x:r)cout<<" "<<x;
                cout<<endl;
            }
            break;
        }
    }
    // One fixed point, translated to zero. Assign rows 1,...,m and -1,...,-m.
    // On the second half enumerate negatives of images.
    template<bool store> void half(int mask,int level,int code,int A,Part &part){
        if(level==m){
            int index=store?code:base-1-code;
            // The second half negates both the input and the output, hence A.
            if constexpr(moment) index=index*p+A%p;
            if constexpr(store){
                int pos=(int)nodes.size();
                nodes.push_back({part,first[index]});
                first[index]=pos;
            }else{
                for(int z=first[index];z!=-1;z=nodes[z].next){
                    ++paired;
                    // Conjugating by a dilation sends any chosen nonzero point to 1.
                    // Keep all permutations with least ratio r[i]/i at i=1, including ties.
                    if constexpr(!moment){
                        int least=nodes[z].images[0];
                        int u=1;
                        for(;u<=m;u++){
                            if(ratio[u][part[u-1]]<least || ratio[u][nodes[z].images[u-1]]<least)break;
                        }
                        if(u<=m)continue;
                    }
                    Perm r{};
                    for(int t=1;t<=m;t++){
                        r[t]=nodes[z].images[t-1];
                        r[p-t]=p-part[t-1];
                    }
                    ++selected;
                    test(r,0);
                }
            }
            return;
        }
        int i=level+1;
        for(int bits=mask&~(1<<level);bits;bits&=bits-1){
            int j=__builtin_ctz((unsigned)bits)+1;
            int u=digit[i][j];
            if(code/u%3==2)continue;
            part[level]=(uint8_t)j;
            half<store>(mask^(1<<(j-1)),level+1,code+u,moment?A+weight[i][j]:0,part);
        }
    }
    void pairs(int S){
        int T=0;
        for(int j=1;j<p;j++)if(!(S&(1<<(j-1))))T|=1<<(p-j-1);
        nodes.clear();
        fill(first.begin(),first.end(),-1);
        Part part{};
        half<true>(S,0,0,0,part);
        half<false>(T,0,0,0,part);
    }
    // m moving points. Translate their barycenter to zero.
    void support(int S){
        int x[m],y[m],n=0,sum=0;
        for(int j=0;j<p;j++)if(S&(1<<j)){x[n]=y[n]=j;n++;sum+=j;}
        if(sum%p)return;
        assert(n==m);
        Perm r;
        iota(r.begin(),r.end(),0);
        do{
            int used=0,k=0;
            for(;k<m;k++){
                int t=sq[x[k]][y[k]];
                if(!t||(used&(1<<t)))break;
                used|=1<<t;
                r[x[k]]=y[k];
            }
            if(k==m){sparse++;test(r,1);}
        }while(next_permutation(y,y+m));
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
        cout<<"p="<<p<<"   k=";
        for(int k=2;k<=m;k++)cout<<" "<<k;
        if constexpr(moment) cout<<"\n  one fixed, A=0: "<<paired<<"   passes:";
        else cout<<"\n  one fixed: "<<paired<<"   least ratio: "<<selected<<"   passes:";
        for(int k=2;k<=m;k++)cout<<" "<<passes[0][k];
        cout<<"\n  m moving:       "<<sparse<<"   passes:";
        for(int k=2;k<=m;k++)cout<<" "<<passes[1][k];
        cout<<"\n  nonaffine at k=m: "<<extra<<endl;
        const int k=min(3,m);
        return !extra && passes[0][k]==p-2 && !passes[1][k]
                      && passes[0][m]==p-2 && !passes[1][m];
    }
};
int main(){
    bool ok=Search<5>().run();
    ok&=Search<7>().run();
    ok&=Search<11>().run();
    ok&=Search<13>().run();
    #ifndef QUICK
    ok&=Search<17>().run();
    #endif
    return ok?0:1;
}
