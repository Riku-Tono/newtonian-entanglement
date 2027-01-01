// Adaptive Clifford lower certificate, q=8. Based on HP-Rank/fixed/cert.cpp.
 // C++20. Binary word x | (z << Q).
#include <array>
#include <bit>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <string>
#include <cstdint>
#include <ctime>
#include <stdexcept>
using namespace std;
constexpr int Q=8, M=(1<<Q)-1;
using Rows=array<unsigned,Q>;
using I=long long;
using U=unsigned long long;
void check(bool ok){if(!ok)throw runtime_error("failed certificate check");}
int pc(unsigned u){return popcount(u);}
int yy(unsigned u){return pc((u>>Q)&u);}
int sym(unsigned a,unsigned b){return pc(((a>>Q)&b)^((b>>Q)&a))&1;}
int phase(unsigned a,unsigned b){
    int k=yy(a)+yy(b)-yy(a^b)+2*pc((a>>Q)&b);
    check((k&1)==0); return (k&2)?-1:1;
}
struct Basis{
    Rows rows{};
    int n=0;
    unsigned span[1<<Q];
    unsigned piv[2*Q]{};
    int sg[1<<Q];
    Basis(int q,const Rows& g):rows(g),n(q){
        span[0]=0;sg[0]=1;
        for(int i=0;i<q;i++){
            unsigned a=g[i],b=a;
            check(yy(a)%2==0);
            while(b){
                int l=countr_zero(b);
                if(!piv[l]){piv[l]=b;break;}
                b^=piv[l];
            }
            check(b!=0);
            for(int j=0;j<(1<<i);j++){
                span[j+(1<<i)]=span[j]^a;
                sg[j+(1<<i)]=sg[j]*phase(span[j],a);
            }
        }
    }
    bool contains(unsigned a) const{
        while(a){
            unsigned p=piv[countr_zero(a)];
            if(!p)return false;
            a^=p;
        }return true;
    }
};
struct Colors{
    U h[Q]{};
    // Equal colors are never used as proof of equivalence.
    Colors(const Basis& b){
        for(int i=1;i<(1<<b.n);i++){
            unsigned a=b.span[i],x=a&M,z=a>>Q;
            U code=pc(x)+17*pc(z)+289*pc(x&z);
            U mix=code*0x9e3779b97f4a7c15ull;
            mix=(mix^(mix>>30))*0xbf58476d1ce4e5b9ull;
            for(unsigned bits=x|z;bits;bits&=bits-1){
                int j=countr_zero(bits);
                h[j]+=mix*(1+((x>>j)&1)+2*((z>>j)&1));
            }
        }
    }
    U key(int n)const{U k=0; for(int i=0;i<n;i++)k+=h[i]*h[i]+(h[i]>>4);return k;}
};
struct Entry{Rows g; Colors c;};
bool equivalent(const Basis& a,const Colors& c,const Entry& b){
    const Basis t(a.n,b.g);
    Rows p{};
    auto test=[&](auto&& self,int i,unsigned used)->bool{
        if(i==a.n){
            for(int j=0;j<a.n;j++){
                unsigned v=a.rows[j],w=0;
                for(int k=0;k<a.n;k++) w|=((v>>k)&((1<<Q)|1))<<p[k];
                if(!t.contains(w))return false;
            }
            return true;
        }
        for(int k=0;k<a.n;k++)if(c.h[i]==b.c.h[k]&&!(used>>k&1)){
            p[i]=k;
            if(self(self,i+1,used|(1<<k)))return true;
        }
        return false;
    };
    return test(test,0,0);
}
using Reps=vector<Rows>;
Reps extend(int n,const Reps& prev){
    unordered_map<U,vector<Entry>> seen;
    Reps rep;
    auto add=[&](const Rows& g){
        Basis a(n,g); Colors c(a);
        auto& bucket=seen[c.key(n)];
        for(auto& b:bucket)if(equivalent(a,c,b))return;
        bucket.push_back(Entry{g,c});rep.push_back(g);
    };
    unsigned x=1<<(n-1),z=x<<Q;
    for(auto g:prev){
        g[n-1]=z;add(g);
        Basis base(n-1,g);
        vector<unsigned> reps={0};
        for(int i=0;i<2*Q;i++) if(i%Q<n-1&&!base.piv[i]){
            int len=int(reps.size());
            for(int j=0;j<len;j++)reps.push_back(reps[j]|(1<<i));
        }
        check(reps.size()==x);
        for(auto w:reps){
            Rows r{};
            for(int j=0;j<n-1;j++)r[j]=g[j]^(sym(w,g[j])?z:0);
            r[n-1]=w|x|(yy(w)%2?z:0);
            add(r);
        }
    }
    return rep;
}


#include <algorithm>
#include <immintrin.h>
constexpr int N=256;
void run(int count,const unsigned *G,const unsigned *T,const int *A,int first,int size,int *out){
  alignas(32) __m256i W[N],coeff[3200];
  for(int j=0;j<1600;j++){
      coeff[j]=_mm256_loadu_si256((const __m256i*)(A+8*j));
      coeff[1600+j]=_mm256_sub_epi32(_mm256_setzero_si256(),coeff[j]);
  }
  for(int a=first;a<first+size;a++){
    const unsigned *g=G+N*(a/count);
    const unsigned *t=T+65536*(a%count);
    for(int j=0;j<N;j++){
       unsigned u=g[j];
       W[j]=coeff[t[u&65535]+1600*(u>>16)];
    }
    for(int h=1;h<N;h*=2)for(int b=0;b<N;b+=2*h)for(int j=b;j<b+h;j++){
        auto x=W[j],y=W[j+h];
        W[j]=_mm256_add_epi32(x,y);
        W[j+h]=_mm256_sub_epi32(x,y);
    }
    auto acc=W[0];
    for(int j=1;j<N;j++)acc=_mm256_min_epi32(acc,W[j]);
    acc=_mm256_min_epi32(acc,_mm256_permute2x128_si256(acc,acc,1));
    acc=_mm256_min_epi32(acc,_mm256_shuffle_epi32(acc,0x4e));
    acc=_mm256_min_epi32(acc,_mm256_shuffle_epi32(acc,0xb1));
    out[a-first]=_mm256_extract_epi32(acc,0);
  }
}

int main() try{
   Reps rep(1);
   for(int q=1;q<=Q;q++)rep=extend(q,rep);
   check(rep.size()==73124);
   vector<unsigned> G;
   G.reserve(rep.size()*N);
   for(auto row:rep){
      Basis b(Q,row);
      for(int j=0;j<N;j++)G.push_back(b.span[j]|((b.sg[j]<0)<<16));
   }
   ifstream f("tables8.bin",ios::binary);
   for(int count:{1,8,28,56,70}){
       vector<unsigned> T(65536*count);
       vector<int> A(1600*8);
       f.read((char*)T.data(),T.size()*4);
       f.read((char*)A.data(),A.size()*4);
       check(f.good());
       for(auto v:T)check(v<1600);
       for(auto x:A)check(abs((long long)x)*N<(1ll<<31));
       int cases=int(rep.size())*count;
       vector<int> out(cases);
       run(count,G.data(),T.data(),A.data(),0,cases,out.data());
       cout<<*min_element(out.begin(),out.end())<<endl;
   }
   check(f.peek()==EOF);
}
catch(exception const& e){cerr<<e.what()<<endl;return 2;}
